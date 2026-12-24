from django.test import Client, TestCase, override_settings

from annotation.column_sources import anonymous_display_columns, unreviewed_columns


class ColumnSourcesTest(TestCase):
    """ Which annotation columns a page for visitors without a login may draw (#3038) """

    def test_every_column_has_a_recorded_source(self):
        """ A new column, VEP plugin, custom file or AnnotSV field must get a licence decision before a public page
            can show it """
        self.assertEqual([], unreviewed_columns())

    def test_composite_follows_its_members(self):
        anonymous = anonymous_display_columns()
        self.assertIn("gnomad", anonymous, "Every member is gnomAD")
        self.assertNotIn("cadd", anonymous, "Members come from dbNSFP")
        self.assertIn("classifications", anonymous, "Its ClinVar members are public")
        self.assertNotIn("max_internal_classification", anonymous, "Lab data inside the same cell")

    def test_annotsv_fields_follow_their_own_sources(self):
        anonymous = anonymous_display_columns()
        self.assertIn("annotsv_exons_spanned", anonymous, "Computed from transcripts")
        self.assertNotIn("annotsv_omim_phenotype", anonymous, "OMIM")
        self.assertNotIn("annotsv_omim", anonymous, "A composite of OMIM fields")

    def test_a_plugin_writing_two_sources_follows_each_columns_own(self):
        anonymous = anonymous_display_columns()
        self.assertIn("eve_score", anonymous, "EVE's data is MIT licensed")
        self.assertNotIn("popeve_score", anonymous, "Same plugin, but popEVE states no licence")

    def test_internal_data_is_never_a_public_column(self):
        anonymous = anonymous_display_columns()
        for column in ("total_db_het", "tags", "internally_classified", "Sample"):
            with self.subTest(column=column):
                self.assertNotIn(column, anonymous)


class AnnotationDescriptionsAnonymousTest(TestCase):

    @override_settings(PUBLIC_PAGES={"annotation": True, "gene": False, "variant": False, "ontology": False, "search": False})
    def test_visitor_without_login_sees_only_public_columns_first(self):
        """ The page picks a genome build without a user's settings, and starts on what it may show them """
        response = Client().get("/annotation/view_annotation_descriptions")
        self.assertEqual(200, response.status_code)
        self.assertTrue(response.context["anonymous_only"])
