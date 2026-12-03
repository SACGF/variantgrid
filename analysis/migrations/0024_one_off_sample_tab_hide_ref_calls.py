from django.db import migrations

from manual.operations.manual_operations import ManualOperation


def _test_has_sample_tab_template(apps):
    return apps.get_model("analysis", "AnalysisTemplate").objects.exists()


class Migration(migrations.Migration):

    dependencies = [
        ('analysis', '0023_family_inheritance_shared_by_all_affected'),
    ]

    operations = [
        ManualOperation.operation_manage(["one_off_sample_tab_hide_ref_calls"],
                                         note="Sample page Variants tab leaves out reference calls, so a ploidy VCF "
                                              "lists its gains and losses rather than every chromosome (#2908)",
                                         test=_test_has_sample_tab_template),
    ]
