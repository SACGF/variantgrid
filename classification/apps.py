from django.apps import AppConfig


# noinspection PyUnresolvedReferences
class ClassificationConfig(AppConfig):
    name = 'classification'

    # noinspection PyUnresolvedReferences
    def ready(self):
        # pylint: disable=import-outside-toplevel
        # Registers receivers on import - noqa: F401 keeps the unused-import autofix from
        # silently unregistering them
        import classification.signals  # noqa: F401  # pylint: disable=unused-import
        import classification.user_awards  # noqa: F401  # pylint: disable=unused-import  # registers award definitions
        from classification.common_variants import CLASSIFIED_SOURCE
        from classification.signals.classification_search import classification_search
        from classification.signals.clinvar_export_search import (
            clinvar_export_batch_search,
            clinvar_id_search,
        )
        from classification.signals.discordance_report_search import discordance_report_search
        from classification.signals.scv_search import scv_search
        from snpdb.common_variants import register_uncommon_variant_source
        from snpdb.search import search_registry
        # pylint: enable=import-outside-toplevel

        search_registry.register(
            classification_search, discordance_report_search,
            clinvar_id_search, clinvar_export_batch_search, scv_search,
        )
        register_uncommon_variant_source(CLASSIFIED_SOURCE)
