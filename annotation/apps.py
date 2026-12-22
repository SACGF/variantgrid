from django.apps.config import AppConfig
from django.db.models.signals import post_delete, post_save, pre_delete


class AnnotationConfig(AppConfig):
    name = 'annotation'

    # noinspection PyUnresolvedReferences
    def ready(self):
        # pylint: disable=import-outside-toplevel,unused-import
        # imported to activate receivers

        from Bio import Entrez
        from django.conf import settings

        from annotation.clinvar_gene_counts import (
            clinvar_gene_counts_annotation_run_complete_handler,
        )
        from annotation.models import AnnotationRun

        # Registers receivers on import - noqa: F401 keeps the unused-import autofix from
        # silently unregistering them
        from annotation.signals import (  # noqa: F401
            citation_preview,
            clinvar_annotation_health_check,
            shared_page_cache_bump,
        )
        from annotation.signals.annotation_run_cleanup import (
            annotation_run_complete_cleanup_handler,
            annotation_run_discarded_cleanup_handler,
            annotation_run_post_delete_handler,
            annotation_run_pre_delete_handler,
            annotation_run_reset_cleanup_handler,
        )
        from annotation.signals.citation_search import search_citations
        from annotation.signals.gene_symbol_wiki_citations import gene_symbol_wiki_post_save_handler
        from annotation.signals.manual_signals import (
            annotation_run_complete_signal,
            annotation_run_discarded_signal,
            annotation_run_reset_signal,
            clinvar_citations_post_save_handler,
            gene_counts_classification_publish_handler,
            gene_counts_classification_withdraw_handler,
        )
        from classification.models import (
            Classification,
            classification_post_publish_signal,
            classification_withdraw_signal,
        )
        from genes.models import GeneSymbolWiki
        from snpdb.models.models_cached_web_resource import CachedWebResource
        from snpdb.search import search_registry
        # pylint: enable=import-outside-toplevel,unused-import

        search_registry.register(search_citations)

        # Entrez wants both email and API key
        if entrez_api_key := getattr(settings, "ANNOTATION_ENTREZ_API_KEY", None):
            Entrez.api_key = entrez_api_key
        if entrez_email := getattr(settings, "ANNOTATION_ENTREZ_EMAIL", None):
            Entrez.email = entrez_email

        post_save.connect(clinvar_citations_post_save_handler, sender=CachedWebResource)
        post_save.connect(gene_symbol_wiki_post_save_handler, sender=GeneSymbolWiki)

        # #1670: every route by which an AnnotationRun's on-disk output is reclaimed
        annotation_run_complete_signal.connect(annotation_run_complete_cleanup_handler)
        annotation_run_complete_signal.connect(clinvar_gene_counts_annotation_run_complete_handler)
        annotation_run_discarded_signal.connect(annotation_run_discarded_cleanup_handler)
        annotation_run_reset_signal.connect(annotation_run_reset_cleanup_handler)
        pre_delete.connect(annotation_run_pre_delete_handler, sender=AnnotationRun)
        post_delete.connect(annotation_run_post_delete_handler, sender=AnnotationRun)

        classification_withdraw_signal.connect(gene_counts_classification_withdraw_handler,
                                               sender=Classification)
        classification_post_publish_signal.connect(gene_counts_classification_publish_handler,
                                                   sender=Classification)
