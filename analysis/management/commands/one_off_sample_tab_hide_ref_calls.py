#!/usr/bin/env python3
"""
Publishes a version of the sample tab template (settings.ANALYSIS_TEMPLATES_AUTO_SAMPLE) whose SampleNode leaves out
reference calls, as analysis/data/analysis_templates/sample_tab_auto_analysis.json now does for new installs (#2908).
A ploidy VCF stores each normal chromosome as a reference call, so the tab listed every chromosome rather than the gain
or loss. Each sample tab builds a new analysis from the new version the next time it is opened.
"""
from django.core.management.base import BaseCommand

from analysis.models import AnalysisTemplate, SampleNode


class Command(BaseCommand):
    category = "one-off"

    def handle(self, *args, **options):
        template = AnalysisTemplate.get_template_from_setting("ANALYSIS_TEMPLATES_AUTO_SAMPLE")
        active = template.active
        if not SampleNode.objects.filter(analysis=active.analysis_snapshot, zygosity_ref=True).exists():
            print(f"{template} v{active.version} already leaves out reference calls")
            return

        for node in SampleNode.objects.filter(analysis=template.analysis, zygosity_ref=True):
            node.zygosity_ref = False
            node.save()

        version = template.new_version(analysis_name_template=active.analysis_name_template)
        version.appears_in_autocomplete = active.appears_in_autocomplete
        version.save()
        version.activate()
        print(f"{template}: v{version.version} leaves out reference calls")
