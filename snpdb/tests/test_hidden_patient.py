""" A sample takes its VCF's permissions and a patient has its own, so a user can be able to open a sample but
    not its patient. They are told there is a patient, without anything that says who """
from django.contrib.auth.models import User
from django.test import RequestFactory, TestCase
from django.urls import resolve, reverse
from django.utils import timezone
from guardian.shortcuts import assign_perm

from analysis.enums import TrioSample
from analysis.models import Analysis
from analysis.models.nodes.filters.moi_node import MOINode
from analysis.models.nodes.filters.phenotype_node import PhenotypeNode
from analysis.models.nodes.sources.cohort_node import CohortNode
from analysis.models.nodes.sources.sample_node import SampleNode
from annotation.fake_data import get_fake_annotation_version
from library.guardian_utils import DjangoPermission, assign_permission_to_user_and_groups
from ontology.enums import OntologyService
from ontology.models import OntologyImport, OntologyTerm
from patients.enums import SampleSourceLevel, Sex
from patients.models import Extraction, Patient, Specimen
from patients.models.models_phenotype import (
    PhenotypeDescription,
    TextPhenotype,
    TextPhenotypeMatch,
    TextPhenotypeSentence,
)
from snpdb.fake_data import create_fake_trio
from snpdb.forms import SampleForm
from snpdb.grids import SamplesListColumns
from snpdb.models import GenomeBuild, UserSettingsOverride

NO_ACCESS = "Patient (no access)"
PRIVATE = "PRIVATEPATIENT"  # In every name and identifier of the patient, their specimen and extraction, and too long to turn up in a random token


class HiddenPatientTest(TestCase):
    """ viewer can write the trio's samples and analysis, and can't open the proband's patient """

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.owner = User.objects.create_user(username="hidden_patient_owner")
        cls.viewer = User.objects.create_user(username="hidden_patient_viewer")
        cls.grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        get_fake_annotation_version(cls.grch37)
        cls.trio = create_fake_trio(cls.owner, cls.grch37)

        cls.patient = Patient.objects.create(first_name="PRIVATEPATIENTFIRST", last_name="PRIVATEPATIENTLAST",
                                             patient_code="PRIVATEPATIENTCODE", sex=Sex.FEMALE)
        assign_permission_to_user_and_groups(cls.owner, cls.patient)
        specimen = Specimen.objects.create(reference_id="PRIVATEPATIENTSPECIMEN", patient=cls.patient)
        cls.extraction = Extraction.objects.create(specimen=specimen, reference_id="PRIVATEPATIENTEXTRACTION")
        cls.sample = cls.trio.proband.sample
        cls.sample.extraction = cls.extraction
        cls.sample.patient = cls.patient
        cls.sample.vcf_sample_name = "proband"
        cls.sample.save()

        cls.analysis = Analysis.objects.create(name="shared", genome_build=cls.grch37, user=cls.owner)
        cls.analysis.set_defaults_and_save(cls.owner)
        for obj in (cls.sample.vcf, cls.trio.cohort, cls.trio, cls.analysis):
            for permission in (DjangoPermission.READ, DjangoPermission.WRITE):
                assign_perm(DjangoPermission.perm(obj, permission), cls.viewer, obj)

    def _get(self, user, url_name, **kwargs):
        self.client.force_login(user)
        response = self.client.get(reverse(url_name, kwargs=kwargs))
        self.assertEqual(response.status_code, 200)
        return response

    def _assert_only_owner_sees_patient(self, url_name, **kwargs):
        self.assertContains(self._get(self.owner, url_name, **kwargs), PRIVATE, msg_prefix="owner")
        response = self._get(self.viewer, url_name, **kwargs)
        self.assertNotIn(PRIVATE, response.content.decode().upper())
        self.assertContains(response, NO_ACCESS)

    def _grid_config(self, user, **params) -> SamplesListColumns:
        url = reverse("samples_list_datatable")
        request = RequestFactory().get(url, params)
        request.resolver_match = resolve(url)
        request.user = user
        return SamplesListColumns(request)

    def _grid_rows(self, user, search="") -> list[dict]:
        config = self._grid_config(user, **{"search[value]": search})
        return list(config.iter_export_rows(config.apply_filters(config.get_initial_queryset())))

    def test_samples_grid(self):
        labels = ("PRIVATEPATIENTLAST", "PRIVATEPATIENTCODE", "PRIVATEPATIENTSPECIMEN", "PRIVATEPATIENTEXTRACTION")
        owner_values = {str(v) for row in self._grid_rows(self.owner) for v in row.values()}
        for label in labels:
            with self.subTest(label):
                self.assertTrue(any(label in v for v in owner_values))
                self.assertEqual(1, len(self._grid_rows(self.owner, search=label)))
                self.assertEqual([], self._grid_rows(self.viewer, search=label))
        viewer_rows = self._grid_rows(self.viewer)
        self.assertEqual(3, len(viewer_rows))
        self.assertNotIn(PRIVATE, str(viewer_rows).upper())

    def test_samples_grid_sorts_by_patient(self):
        """ The patient columns are annotations rather than fields, which sorting has to cope with """
        mother = self.trio.mother.sample
        mother.patient = Patient.objects.create(last_name="Aardvark")
        mother.save()
        assign_permission_to_user_and_groups(self.owner, mother.patient)
        labels = [rc.label for rc in self._grid_config(self.owner).enabled_columns]
        order = {"order[0][column]": labels.index("Last Name"), "order[0][dir]": "asc"}
        config = self._grid_config(self.owner, **order)
        names = config.ordering(config.get_initial_queryset()).values_list("name", flat=True)
        self.assertEqual(["mother", "proband"], [name for name in names if name != "father"])

    def test_candidate_search_samples_grid(self):
        """ The grid shows, and is filtered by, the phenotype terms of each sample's patient """
        term = OntologyTerm.objects.get_or_create(
            id="HP:0009999", index=9999, ontology_service=OntologyService.HPO, defaults={
                "name": "private phenotype", "from_import": OntologyImport.objects.create(
                    import_source="fake", processed_date=timezone.now())})[0]
        text_phenotype = TextPhenotype.objects.create(text="private phenotype")
        description = PhenotypeDescription.objects.create(patient=self.patient, original_text=text_phenotype.text)
        TextPhenotypeSentence.objects.create(phenotype_description=description, text_phenotype=text_phenotype,
                                             sentence_offset=0)
        TextPhenotypeMatch.objects.create(text_phenotype=text_phenotype, ontology_term=term,
                                          offset_start=0, offset_end=len(text_phenotype.text))
        for user, shown in [(self.owner, True), (self.viewer, False)]:
            with self.subTest(user.username):
                self.client.force_login(user)
                url = reverse("samples_datatable")
                rows = self.client.get(url).json()["data"]
                self.assertEqual(3, len(rows))
                self.assertEqual(shown, term.name in str(rows))
                matching = self.client.get(url, {"ontology_term_id": term.pk}).json()["data"]
                self.assertEqual(1 if shown else 0, len(matching))

    def test_sample_page(self):
        self._assert_only_owner_sees_patient("view_sample", sample_id=self.sample.pk)

    def test_vcf_page(self):
        self._assert_only_owner_sees_patient("view_vcf", vcf_id=self.sample.vcf_id)

    def test_trio_page(self):
        self._assert_only_owner_sees_patient("view_trio", pk=self.trio.pk)

    def test_saving_a_sample_keeps_its_hidden_patient(self):
        form = SampleForm(user=self.viewer, instance=self.sample)
        data = {name: value for name in form.fields if (value := form[name].value()) is not None}
        form = SampleForm({**data, "name": "renamed"}, user=self.viewer, instance=self.sample)
        self.assertTrue(form.is_valid(), form.errors)
        sample = form.save()
        self.assertEqual(("renamed", self.patient, self.extraction),
                         (sample.name, sample.patient, sample.extraction))

    def test_own_label_template_does_not_name_the_patient(self):
        """ Each user writes their own template, so it can ask for the patient """
        for user, expected in [(self.owner, "PRIVATEPATIENTCODE"), (self.viewer, self.sample.name)]:
            UserSettingsOverride.objects.update_or_create(
                user=user, defaults={"grid_sample_label_template": "%(patient_code)s||%(sample)s"})
            self.assertEqual(expected, SampleForm._get_sample_label(user, self.sample))

    def test_wizard_uses_detected_sex_only(self):
        """ A female patient record rules out Father, so the roles on offer would give the recorded sex away """
        kwargs = {"cohort_id": self.trio.cohort_id, "sample1_id": self.sample.pk,
                  "sample2_id": self.trio.mother.sample_id, "sample3_id": self.trio.father.sample_id}
        self._assert_only_owner_sees_patient("trio_wizard", **kwargs)
        for user, offered in [(self.owner, False), (self.viewer, True)]:
            form = self._get(user, "trio_wizard", **kwargs).context["form"]
            roles = [value for value, _ in form.fields["sample_1"].choices]
            self.assertEqual(offered, TrioSample.FATHER in roles)

    def _node_editor(self, user, node):
        analysis = node.analysis
        return self._get(user, "node_view", analysis_id=analysis.pk, analysis_version=analysis.version,
                         node_id=node.pk, node_version=node.version, extra_filters="default")

    def _child_node(self, analysis, node_class, **kwargs):
        parent = CohortNode.objects.create(analysis=analysis, cohort=self.trio.cohort)
        node = node_class.objects.create(analysis=analysis, **kwargs)
        node.add_parent(parent)
        node._cached_parents = None
        node.save()
        return node_class.objects.get(pk=node.pk)

    def _source_tree(self, user, node, level, source) -> dict:
        return self._get(user, "node_sample_source_tree", analysis_id=node.analysis_id, node_id=node.pk,
                         level=level, pk=source.pk).json()

    def test_shared_analysis_shows_what_its_owner_can_view(self):
        """ Everything in an analysis is checked as its owner, so everyone it is shared with sees the same """
        sample_node = SampleNode.objects.create(analysis=self.analysis, sample=self.sample)
        nodes = [sample_node,
                 self._child_node(self.analysis, PhenotypeNode, patient=self.patient),
                 self._child_node(self.analysis, MOINode)]
        for user in (self.owner, self.viewer):
            for node in nodes:
                with self.subTest(user=user.username, node=type(node).__name__):
                    page = self._node_editor(user, node)
                    self.assertContains(page, PRIVATE)
                    self.assertNotContains(page, f"{NO_ACCESS} (all")
            tree = self._source_tree(user, sample_node, SampleSourceLevel.SAMPLE, self.sample)
            self.assertEqual(self.patient.pk, tree["patient"]["id"])

    def test_analysis_owner_who_cannot_view_the_patient(self):
        analysis = Analysis.objects.create(name="viewers own", genome_build=self.grch37, user=self.viewer)
        analysis.set_defaults_and_save(self.viewer)
        sample_node = SampleNode.objects.create(analysis=analysis, sample=self.sample)
        for node in (sample_node, self._child_node(analysis, MOINode)):
            with self.subTest(type(node).__name__):
                self.assertNotContains(self._node_editor(self.viewer, node), PRIVATE)
        tree = self._source_tree(self.viewer, sample_node, SampleSourceLevel.SAMPLE, self.sample)
        self.assertTrue(tree["patient_hidden"])
        self.assertEqual([self.sample.name], [s["sample"] for s in tree["samples"]])

    def test_unsaved_source_is_checked_as_the_editor(self):
        """ Otherwise anyone who can see one of an owner's analyses could look up all of the owner's patients """
        node = SampleNode.objects.create(analysis=self.analysis, sample=self.trio.mother.sample)
        tree = self._source_tree(self.viewer, node, SampleSourceLevel.SAMPLE, self.sample)
        self.assertTrue(tree["patient_hidden"])
        url = reverse("node_sample_source_tree", kwargs={"analysis_id": self.analysis.pk, "node_id": node.pk,
                                                         "level": SampleSourceLevel.PATIENT, "pk": self.patient.pk})
        self.assertIn(self.client.get(url).status_code, (403, 404))
        self.assertEqual(404, self.client.get(url.replace(f"/{SampleSourceLevel.PATIENT}/", "/Z/")).status_code)
