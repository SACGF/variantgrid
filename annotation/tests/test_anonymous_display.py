from django.test import TestCase

from annotation.anonymous_display import anonymous_display_columns, unreviewed_columns


class AnonymousDisplayTest(TestCase):
    """ Which annotation columns a page for visitors without a login may draw (#3038) """

    def test_every_column_has_a_recorded_source(self):
        """ A new column, VEP plugin or custom file must get a licence decision before a public page can show it """
        self.assertEqual([], unreviewed_columns())

    def test_composite_follows_its_members(self):
        anonymous = anonymous_display_columns()
        self.assertIn("gnomad", anonymous, "Every member is gnomAD")
        self.assertNotIn("cadd", anonymous, "Members come from dbNSFP")

    def test_internal_data_is_never_a_public_column(self):
        anonymous = anonymous_display_columns()
        for column in ("total_db_het", "tags", "internally_classified", "Sample"):
            with self.subTest(column=column):
                self.assertNotIn(column, anonymous)
