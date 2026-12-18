"""
The IGV Integration settings page (#3036): saving a user's path prefixes, the example files its preview is shown
on, and which prefix igv.js applies to a path.
"""
import json
import shutil
import subprocess
from unittest import skipUnless

from django.contrib.auth.models import User
from django.contrib.staticfiles import finders
from django.test import SimpleTestCase, TestCase
from django.urls import reverse

from snpdb.enums import SampleFileType
from snpdb.fake_data import create_fake_cohort
from snpdb.models.models_genome import GenomeBuild
from snpdb.models.models_user_settings import UserDataPrefix
from snpdb.models.models_vcf import SampleFilePath
from snpdb.sample_file_path import get_example_alignment_file_paths


class TestIgvIntegrationPage(TestCase):

    @classmethod
    def setUpTestData(cls):
        cls.user = User.objects.create(username="igv_integration_user")
        cls.url = reverse("igv_integration")

    def setUp(self):
        self.client.force_login(self.user)

    def _post(self, rows: list[dict]):
        """ rows hold prefix and replacement, plus id for a stored row and DELETE to tick its box """
        data = {"userdataprefix_set-TOTAL_FORMS": len(rows),
                "userdataprefix_set-INITIAL_FORMS": sum("id" in row for row in rows)}
        for i, row in enumerate(rows):
            for field, value in row.items():
                data[f"userdataprefix_set-{i}-{field}"] = value
        return self.client.post(self.url, data)

    def _stored(self) -> dict:
        return dict(UserDataPrefix.objects.filter(user=self.user).values_list("prefix", "replacement"))

    def test_prefix_listed_twice_is_rejected(self):
        # A separator on the end is not part of what a prefix matches, so these two are the same prefix
        response = self._post([{"prefix": "/data", "replacement": "Z:"}, {"prefix": "/data/", "replacement": "Y:"}])
        self.assertIn("prefix", response.context["formset"].forms[1].errors)
        self.assertEqual(self._stored(), {})

        self._post([{"prefix": "/data", "replacement": "Z:"}, {"prefix": "/data/bams", "replacement": "Y:"}])
        self.assertEqual(self._stored(), {"/data": "Z:", "/data/bams": "Y:"})

    def test_failed_save_shows_errors_and_keeps_what_was_typed(self):
        stored = UserDataPrefix.objects.create(user=self.user, prefix="/data", replacement="Z:")
        cleared_row = {"id": stored.pk, "prefix": "", "replacement": ""}
        new_row = {"prefix": "/scratch", "replacement": "S:"}

        response = self._post([cleared_row, new_row])
        cleared_form, new_form = response.context["formset"].forms
        self.assertEqual(set(cleared_form.errors), {"prefix", "replacement"})
        self.assertEqual(new_form["prefix"].value(), "/scratch")
        self.assertEqual(self._stored(), {"/data": "Z:"})

        # Ticking Delete is how a row goes, whatever is left in its boxes
        response = self._post([{**cleared_row, "DELETE": "on"}, new_row])
        self.assertRedirects(response, self.url)
        self.assertEqual(self._stored(), {"/scratch": "S:"})

    def test_examples_are_one_alignment_file_per_directory_the_user_can_see(self):
        grch37 = GenomeBuild.get_name_or_alias("GRCh37")
        proband = create_fake_cohort(self.user, grch37, name="igv_integration").vcf.sample_set.get(name="proband")
        other_user = User.objects.create(username="igv_integration_other_user")
        other_sample = create_fake_cohort(other_user, grch37, name="igv_integration_other").vcf.sample_set.get(name="proband")

        for sample, file_type, file_path in [
            (proband, SampleFileType.BAM, "/data/run1/a.bam"),
            (proband, SampleFileType.BAM, "/data/run1/b.bam"),
            (proband, SampleFileType.CRAM, "/data/run2/c.cram"),
            (proband, SampleFileType.BED, "/data/beds/d.bed"),
            (other_sample, SampleFileType.BAM, "/data/other_lab/e.bam"),
        ]:
            SampleFilePath.objects.create(sample=sample, file_type=file_type, file_path=file_path)

        self.assertEqual(get_example_alignment_file_paths(self.user), ["/data/run2/c.cram", "/data/run1/b.bam"])


@skipUnless(shutil.which("node"), "igv.js is run with node")
class TestIgvUserDataPath(SimpleTestCase):
    """ userDataPath in igv.js is the one place a prefix is applied - the IGV links and the settings page preview """

    def _user_data_paths(self, replace_dict_and_server_paths: list[tuple[dict, str]]) -> list[str]:
        with open(finders.find("js/igv.js"), encoding="utf-8") as f:
            igv_js = f.read()
        cases = json.dumps(replace_dict_and_server_paths)
        script = f"{igv_js}\nconsole.log(JSON.stringify({cases}.map(([d, p]) => userDataPath(d, p))));"
        completed = subprocess.run(["node", "-"], input=script, capture_output=True, text=True, check=True)
        return json.loads(completed.stdout)

    def test_user_data_path(self):
        bam = "/data/bams/a.bam"
        nested = {"/data": "/mnt/data", "/data/bams": "/mnt/bams"}
        cases = {
            "no prefix": ({}, bam, bam),
            "no prefix matches": ({"/scratch": "S:"}, bam, bam),
            "whole directory names only": ({"/data": "/mnt"}, "/database/a.bam", "/database/a.bam"),
            "the directory itself": ({"/data/bams": "/mnt/bams"}, "/data/bams", "/mnt/bams"),
            "no separator ending either side": ({"/data": "Z:"}, bam, "Z:/bams/a.bam"),
            "separator ending the prefix": ({"/data/": "Z:"}, bam, "Z:/bams/a.bam"),
            "separator ending the replacement": ({"/data": "Z:\\"}, bam, "Z:\\bams/a.bam"),
            "separator ending both": ({"/data/": "Z:\\"}, bam, "Z:\\bams/a.bam"),
            "longest prefix wins": (nested, bam, "/mnt/bams/a.bam"),
            "longest prefix wins, listed first": (dict(reversed(nested.items())), bam, "/mnt/bams/a.bam"),
            "shorter prefix still covers its other directories": (nested, "/data/crams/a.cram", "/mnt/data/crams/a.cram"),
            "replaced by a URL": ({"/data/bams": "http://igv-server:8080/bams"}, bam, "http://igv-server:8080/bams/a.bam"),
            "windows share": ({"/data": "\\\\server\\data"}, bam, "\\\\server\\data/bams/a.bam"),
            "only the start of the path is replaced": ({"/data": "/mnt"}, "/data/old/data/a.bam", "/mnt/old/data/a.bam"),
            "replacement is taken literally": ({"/data": "/mnt/$&"}, bam, "/mnt/$&/bams/a.bam"),
        }
        user_paths = self._user_data_paths([(replace_dict, server_path) for replace_dict, server_path, _ in cases.values()])
        for (description, (_, _, expected)), user_path in zip(cases.items(), user_paths):
            with self.subTest(description):
                self.assertEqual(user_path, expected)
