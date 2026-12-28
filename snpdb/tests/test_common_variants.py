"""
Common variants that are classified or P/LP in ClinVar (#2814) are kept out of the common genotype partition: genotypes
already there are moved when a classification, ClinVar or the annotation changes, and later imports don't put them back.
"""
from io import StringIO
from types import SimpleNamespace

from django.contrib.auth.models import User
from django.core.management import call_command
from django.test import TestCase, override_settings

from analysis.tests.utils import create_annotated_variants
from annotation.enums import Pathogenicity
from annotation.fake_data import get_fake_annotation_version
from annotation.models import ClinVar, ClinVarVersion, VariantAnnotationVersion
from annotation.models.models_version import variant_annotation_version_promoted_signal
from annotation.tasks.import_clinvar_vcf_task import ImportClinVarSuccessTask
from classification.models import Classification, variants_classification_changed_signal
from classification.tests.models.test_utils import ClassificationTestUtils
from library.django_utils.django_partition import bulk_create_in_partition, temporary_db_table
from snpdb.common_variants import get_common_filter, get_uncommon_variant_ids
from snpdb.enums import CohortGenotypeCollectionType
from snpdb.fake_data import create_fake_cohort
from snpdb.models import (
    CohortGenotype,
    CohortGenotypeCollection,
    CohortGenotypeCommonFilterVersion,
    GenomeBuild,
)
from snpdb.tests.utils.vcf_testing_utils import create_mock_allele
from upload.tasks.vcf.genotype_vcf_tasks import ImportGenotypeVCFSuccessTask

COMMON_AF = 0.2
RARE_AF = 0.001
COMMON_FILTER_SETTINGS = {"gnomad_version": "2.1.1", "gnomad_af_min": 0.05, "clinical_significance_max": "3"}


@override_settings(CELERY_TASK_ALWAYS_EAGER=True, VCF_IMPORT_COMMON_FILTERS={"GRCh37": COMMON_FILTER_SETTINGS})
class ClinVarCommonVariantsTest(TestCase):
    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.genome_build = GenomeBuild.grch37()
        cls.vav = get_fake_annotation_version(cls.genome_build).variant_annotation_version
        cls.variants = create_annotated_variants(cls.vav, {
            "pathogenic": {"gnomad_af": COMMON_AF},
            "likely_pathogenic": {"gnomad_af": COMMON_AF},
            "vus": {"gnomad_af": COMMON_AF},
            "not_in_clinvar": {"gnomad_af": COMMON_AF},
            "rare_pathogenic": {"gnomad_af": RARE_AF},
        })

        cls.common_filter = CohortGenotypeCommonFilterVersion.objects.create(genome_build=cls.genome_build,
                                                                            **COMMON_FILTER_SETTINGS)
        cls.common_cgc = cls._create_common_cgc("imported")
        cls.uncommon_cgc = cls.common_cgc.uncommon
        cls.importing_common_cgc = cls._create_common_cgc("importing")
        for name, variant in cls.variants.items():
            cgc = cls.uncommon_cgc if name == "rare_pathogenic" else cls.common_cgc
            bulk_create_in_partition(cgc, CohortGenotype, "snpdb_cohortgenotype",
                                     [CohortGenotype(collection=cgc, variant=variant, samples_zygosity="OOO")])

    @classmethod
    def _create_common_cgc(cls, name: str) -> CohortGenotypeCollection:
        user = User.objects.get_or_create(username="testuser")[0]
        cohort = create_fake_cohort(user, cls.genome_build, name=name)
        uncommon_cgc = cohort.cohort_genotype_collection
        common_cgc = CohortGenotypeCollection.objects.create(
            cohort=cohort, cohort_version=cohort.version, num_samples=uncommon_cgc.num_samples,
            collection_type=CohortGenotypeCollectionType.COMMON, common_filter=cls.common_filter)
        uncommon_cgc.common_collection = common_cgc
        uncommon_cgc.save()
        return common_cgc

    def _create_clinvar_version(self, sha256_hash: str, pathogenicity: dict[str, Pathogenicity]) -> ClinVarVersion:
        clinvar_version = ClinVarVersion.objects.create(filename=f"{sha256_hash}.vcf", sha256_hash=sha256_hash,
                                                        genome_build=self.genome_build)
        bulk_create_in_partition(clinvar_version, ClinVar, "annotation_clinvar", [
            ClinVar(version=clinvar_version, variant=self.variants[name], clinvar_variation_id=i, clinvar_allele_id=i,
                    highest_pathogenicity=value)
            for i, (name, value) in enumerate(pathogenicity.items())])
        return clinvar_version

    def _finish_clinvar_import(self, clinvar_version: ClinVarVersion):
        upload_step = SimpleNamespace(file_upload=SimpleNamespace(sha256_hash=clinvar_version.sha256_hash))
        with self.captureOnCommitCallbacks(execute=True):
            ImportClinVarSuccessTask.process_items(upload_step)

    def _write_to_importing_common(self, names: list[str]):
        bulk_create_in_partition(self.importing_common_cgc, CohortGenotype, "snpdb_cohortgenotype", [
            CohortGenotype(collection=self.importing_common_cgc, variant=self.variants[name], samples_zygosity="EEE")
            for name in names])

    def _names_in(self, cgc) -> set[str]:
        with temporary_db_table(CohortGenotype, cgc.get_partition_table()):
            variant_ids = set(CohortGenotype.objects.values_list("variant_id", flat=True))
        return {name for name, variant in self.variants.items() if variant.pk in variant_ids}

    def _names_kept_out_of_common_by_import(self) -> set[str]:
        variant_ids = get_uncommon_variant_ids(self.common_filter)
        return {name for name, variant in self.variants.items() if variant.pk in variant_ids}

    def test_clinvar_import_moves_pathogenic(self):
        clinvar_version = self._create_clinvar_version("v1", {
            "pathogenic": Pathogenicity.PATHOGENIC,
            "likely_pathogenic": Pathogenicity.LIKELY_PATHOGENIC,
            "vus": Pathogenicity.UNCERTAIN,
            "rare_pathogenic": Pathogenicity.PATHOGENIC,
        })
        self._finish_clinvar_import(clinvar_version)
        self.assertEqual(self._names_in(self.common_cgc), {"vus", "not_in_clinvar"})
        self.assertEqual(self._names_in(self.uncommon_cgc), {"pathogenic", "likely_pathogenic", "rare_pathogenic"})
        self.assertEqual(self._names_kept_out_of_common_by_import(), {"pathogenic", "likely_pathogenic"})

    def test_stays_exempt_once_clinvar_downgrades_it(self):
        """ An import that put it back in common would leave it there if ClinVar upgraded it again, as it's already
            recorded as handled """
        self._finish_clinvar_import(self._create_clinvar_version("v1", {"pathogenic": Pathogenicity.PATHOGENIC}))
        self._finish_clinvar_import(self._create_clinvar_version("v2", {"pathogenic": Pathogenicity.UNCERTAIN}))
        self.assertEqual(self._names_kept_out_of_common_by_import(), {"pathogenic"})

    def test_import_running_during_the_move_ends_up_uncommon(self):
        """ Its steps wrote to common after the move, as they'd read what to keep out of it beforehand (#3083) """
        self._finish_clinvar_import(self._create_clinvar_version("v1", {"pathogenic": Pathogenicity.PATHOGENIC}))
        self._write_to_importing_common(["pathogenic", "vus"])

        vcf = self.importing_common_cgc.cohort.vcf
        upload_step = SimpleNamespace(get_uploaded_vcf=lambda: SimpleNamespace(vcf=vcf))
        ImportGenotypeVCFSuccessTask.process_items(upload_step)
        self.assertEqual(self._names_in(self.importing_common_cgc), {"vus"})
        self.assertEqual(self._names_in(self.importing_common_cgc.uncommon), {"pathogenic"})

    def test_one_off_moves_what_past_imports_left_in_common(self):
        self._finish_clinvar_import(self._create_clinvar_version("v1", {"pathogenic": Pathogenicity.PATHOGENIC}))
        self._write_to_importing_common(["pathogenic", "vus"])

        command = "one_off_move_variants_classified_during_import"
        call_command(command, "--dry-run", stdout=StringIO())
        self.assertEqual(self._names_in(self.importing_common_cgc), {"pathogenic", "vus"})
        call_command(command, stdout=StringIO())
        self.assertEqual(self._names_in(self.importing_common_cgc), {"vus"})
        self.assertEqual(self._names_in(self.importing_common_cgc.uncommon), {"pathogenic"})

    def test_classified_variant_leaves_common_and_is_kept_out_by_imports(self):
        ClassificationTestUtils.setUp()
        lab, user = ClassificationTestUtils.lab_and_user()
        for name, clinical_significance in [("not_in_clinvar", "5"), ("vus", "3")]:
            allele = create_mock_allele(self.variants[name], self.genome_build)
            Classification.objects.create(lab=lab, user=user, allele=allele, clinical_significance=clinical_significance)
        self.assertEqual(self._names_kept_out_of_common_by_import(), {"not_in_clinvar"})

        variants_classification_changed_signal.send(sender=Classification, genome_build=self.genome_build,
                                                    variants=[self.variants["not_in_clinvar"], self.variants["vus"]])
        self.assertNotIn("not_in_clinvar", self._names_in(self.common_cgc))
        self.assertIn("vus", self._names_in(self.common_cgc))
        self.assertIn("not_in_clinvar", self._names_in(self.uncommon_cgc))

    def test_new_filter_starts_with_clinvar_pathogenic(self):
        self._finish_clinvar_import(self._create_clinvar_version("v1", {"pathogenic": Pathogenicity.PATHOGENIC}))
        with override_settings(VCF_IMPORT_COMMON_FILTERS={"GRCh37": COMMON_FILTER_SETTINGS | {"gnomad_af_min": 0.1}}):
            new_filter = get_common_filter(self.genome_build)
        self.assertNotEqual(new_filter, self.common_filter)
        self.assertEqual(get_uncommon_variant_ids(new_filter), {self.variants["pathogenic"].pk})

    def test_moved_when_the_filters_gnomad_version_is_promoted(self):
        """ A version still being annotated doesn't say which variants are common """
        VariantAnnotationVersion.objects.filter(pk=self.vav.pk).update(status=VariantAnnotationVersion.Status.NEW)
        self._finish_clinvar_import(self._create_clinvar_version("v1", {"pathogenic": Pathogenicity.PATHOGENIC}))
        self.assertIn("pathogenic", self._names_in(self.common_cgc))

        VariantAnnotationVersion.objects.filter(pk=self.vav.pk).update(status=VariantAnnotationVersion.Status.ACTIVE)
        with self.captureOnCommitCallbacks(execute=True):
            variant_annotation_version_promoted_signal.send(sender=VariantAnnotationVersion,
                                                            variant_annotation_version=self.vav)
        self.assertIn("pathogenic", self._names_in(self.uncommon_cgc))

    def test_one_off_moves_every_imported_clinvar_version(self):
        for sha256_hash, name in [("v1", "pathogenic"), ("v2", "likely_pathogenic")]:
            clinvar_version = self._create_clinvar_version(sha256_hash, {name: Pathogenicity.PATHOGENIC})
            clinvar_version.import_finished = clinvar_version.created
            clinvar_version.save()

        command = "one_off_move_clinvar_pathogenic_to_uncommon"
        call_command(command, "--dry-run", stdout=StringIO())
        self.assertEqual(self._names_in(self.uncommon_cgc), {"rare_pathogenic"})
        call_command(command, stdout=StringIO())
        self.assertEqual(self._names_in(self.uncommon_cgc), {"pathogenic", "likely_pathogenic", "rare_pathogenic"})
        self.assertEqual(self._names_in(self.common_cgc), {"vus", "not_in_clinvar"})
