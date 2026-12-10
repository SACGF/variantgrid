from io import StringIO

from django.core.management import call_command
from django.test import TestCase, override_settings

from classification.enums import SpecialEKeys
from classification.models.classification import Classification
from classification.tests.models.test_utils import ClassificationTestUtils

PUBMED_SEARCH_TERMS = "pubmed_search_terms"


@override_settings(CLASSIFICATION_MATCH_VARIANTS=False)
class OneOffRemovePubmedSearchTermsTest(TestCase):
    """ #2570 - the retired key is stripped where blank, kept and reported where it holds anything """

    def setUp(self):
        ClassificationTestUtils.setUp()
        self.lab, self.user = ClassificationTestUtils.lab_and_user()

    def _record(self, lab_record_id: str, pubmed_search_terms: dict) -> Classification:
        classification = Classification.create(user=self.user, lab=self.lab, lab_record_id=lab_record_id, data={
            SpecialEKeys.C_HGVS: {"value": "NM_000059.3(BRCA2):c.3G>C"},
        })
        # as stored by Shariant uploads while the key existed - patch_value can no longer write it
        evidence = {**classification.evidence, PUBMED_SEARCH_TERMS: pubmed_search_terms}
        Classification.objects.filter(pk=classification.pk).update(evidence=evidence)
        return classification

    def test_removes_blank_keeps_content(self):
        blank = self._record("blank", {"immutable": "api"})
        blank_attributes = self._record("blank_attributes", {"value": None, "note": "", "immutable": "api"})
        with_value = self._record("with_value", {"value": "(BRCA2) AND ((Met1Thr) OR (M1T))"})
        with_note = self._record("with_note", {"value": None, "note": "keep me"})

        out = StringIO()
        call_command("one_off_remove_pubmed_search_terms", stdout=out)

        for classification in (blank, blank_attributes):
            classification.refresh_from_db()
            self.assertNotIn(PUBMED_SEARCH_TERMS, classification.evidence)
            self.assertEqual(classification.get(SpecialEKeys.C_HGVS), "NM_000059.3(BRCA2):c.3G>C")
        for classification in (with_value, with_note):
            classification.refresh_from_db()
            self.assertIn(PUBMED_SEARCH_TERMS, classification.evidence)
            self.assertIn(f"{classification.pk} (", out.getvalue())

    def test_dry_run_changes_nothing(self):
        blank = self._record("blank", {"immutable": "api"})
        call_command("one_off_remove_pubmed_search_terms", "--dry-run", stdout=StringIO())
        blank.refresh_from_db()
        self.assertIn(PUBMED_SEARCH_TERMS, blank.evidence)
