from io import StringIO

from django.contrib.auth.models import AnonymousUser, User
from django.core.management import CommandError, call_command
from django.test import TestCase, override_settings

from genes.models import GeneList, GeneListCategory
from library.guardian_utils import add_public_group_read_permission, all_users_group, public_group
from snpdb.enums import ImportStatus
from snpdb.fake_data import create_fake_cohort
from snpdb.models import GenomeBuild, Sample, SettingsInitialGroupPermission, UserSettingsOverride
from snpdb.public_shares import public_shares_unsafe_to_serve

PUBLIC_GENE_PAGE = {"gene": True, "variant": False, "search": False}


class MovePublicSharesTest(TestCase):
    """ 'public' becomes what visitors without a login see, so what owners shared there moves to every logged-in
        user (#3038) """

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.owner = User.objects.get_or_create(username="move_public_owner")[0]
        cls.other_user = User.objects.get_or_create(username="move_public_other")[0]
        all_users_group().user_set.add(cls.other_user)

        cohort = create_fake_cohort(cls.owner, GenomeBuild.grch37(), name="move_public")
        cls.sample = Sample.objects.filter(vcf=cohort.vcf).first()
        add_public_group_read_permission(cls.sample)

        panel_app = GeneListCategory.get_or_create_category(GeneListCategory.PANEL_APP_CACHE, hidden=True)
        cls.panel_app_gene_list = GeneList.objects.create(name="panel", category=panel_app, user=cls.owner,
                                                         import_status=ImportStatus.SUCCESS)
        add_public_group_read_permission(cls.panel_app_gene_list)

        owner_settings = UserSettingsOverride.objects.get_or_create(user=cls.owner)[0]
        cls.initial_permission = SettingsInitialGroupPermission.objects.create(settings=owner_settings,
                                                                               group=public_group(), read=True)

    def _move(self):
        call_command("move_public_shares", apply=True, stdout=StringIO())

    def test_refuses_without_public_pages(self):
        with override_settings(PUBLIC_PAGES=dict.fromkeys(PUBLIC_GENE_PAGE, False)), self.assertRaises(CommandError):
            self._move()
        self.assertTrue(Sample.filter_for_user(AnonymousUser()).filter(pk=self.sample.pk).exists())

    @override_settings(PUBLIC_PAGES=PUBLIC_GENE_PAGE)
    def test_owner_shares_move_to_logged_in_users(self):
        self._move()

        self.assertFalse(Sample.filter_for_user(AnonymousUser()).filter(pk=self.sample.pk).exists())
        self.assertTrue(Sample.filter_for_user(self.other_user).filter(pk=self.sample.pk).exists())
        self.assertTrue(GeneList.filter_for_user(AnonymousUser()).filter(pk=self.panel_app_gene_list.pk).exists())

        self.initial_permission.refresh_from_db()
        self.assertFalse(self.initial_permission.read)
        logged_in_initial = SettingsInitialGroupPermission.objects.get(settings=self.initial_permission.settings,
                                                                       group=all_users_group())
        self.assertTrue(logged_in_initial.read)

    @override_settings(PUBLIC_PAGES=PUBLIC_GENE_PAGE)
    def test_public_pages_refuse_to_serve_until_moved(self):
        self.assertTrue(public_shares_unsafe_to_serve())
        self._move()
        self.assertFalse(public_shares_unsafe_to_serve())
