from django.conf import settings
from django.contrib.auth.models import User
from django.core.management import call_command
from django.test import TestCase

from analysis.enums import AnalysisTemplateType
from analysis.models import Analysis, AnalysisTemplate, AnalysisVariable
from analysis.models.nodes.sources.sample_node import SampleNode
from snpdb.models import GenomeBuild

NAME_TEMPLATE = "%(template)s for %(input)s"


class OneOffSampleTabHideRefCallsTest(TestCase):
    @classmethod
    def setUpTestData(cls):
        user = User.objects.get_or_create(username="test_one_off_sample_tab_user")[0]
        analysis = Analysis(genome_build=GenomeBuild.get_name_or_alias("GRCh37"),
                            template_type=AnalysisTemplateType.TEMPLATE)
        analysis.set_defaults_and_save(user)
        node = SampleNode.objects.create(analysis=analysis, zygosity_ref=True)
        AnalysisVariable.objects.create(node=node, field="sample", class_name="snpdb.Sample")
        cls.template = AnalysisTemplate.objects.create(name=settings.ANALYSIS_TEMPLATES_AUTO_SAMPLE, user=user,
                                                       analysis=analysis)
        version = cls.template.new_version(NAME_TEMPLATE)
        version.appears_in_autocomplete = False
        version.save()
        version.activate()

    def test_publishes_a_version_without_reference_calls_once(self):
        call_command("one_off_sample_tab_hide_ref_calls")
        call_command("one_off_sample_tab_hide_ref_calls")

        template = AnalysisTemplate.objects.get(pk=self.template.pk)
        active = template.active
        self.assertEqual(active.version, 2)
        self.assertEqual(template.analysistemplateversion_set.count(), 2)
        self.assertEqual(active.analysis_name_template, NAME_TEMPLATE)
        self.assertFalse(active.appears_in_autocomplete)
        self.assertFalse(SampleNode.objects.get(analysis=active.analysis_snapshot).zygosity_ref)
