from django.apps import AppConfig


class VariantopediaConfig(AppConfig):
    name = 'variantopedia'

    # noinspection PyUnresolvedReferences
    def ready(self):
        # pylint: disable=import-outside-toplevel,unused-import
        from annotation.clinvar_gene_counts import clinvar_gene_counts_complete_signal
        from snpdb.search import search_registry

        # Registers receivers on import - noqa: F401 keeps the unused-import autofix from
        # silently unregistering them
        from variantopedia.signals import (  # noqa: F401
            integration_health_check,
            variant_zygosity_preview_extra,
        )
        from variantopedia.signals.hgvs_search import search_hgvs
        from variantopedia.signals.variant_search import (
            allele_search,
            search_allele_id,
            search_variant_db_snp,
            search_variant_gene_copy_number,
            search_variant_gene_fusion,
            search_variant_gnomad,
            search_variant_id,
            search_variant_label_abbreviated,
            search_variant_label_span,
            search_variant_locus_no_ref,
            search_variant_locus_with_ref,
            search_variant_splice_event,
            search_variant_symbolic,
            search_variant_variant,
            search_variant_whole_chromosome,
            variant_cosmic_search,
            variant_search_vcf,
        )
        from variantopedia.tasks.public_hot_set_tasks import clinvar_gene_counts_complete_handler
        # pylint: enable=import-outside-toplevel,unused-import

        search_registry.register(
            variant_cosmic_search, search_variant_locus_no_ref, search_variant_locus_with_ref, allele_search,
            variant_search_vcf, search_variant_gnomad, search_variant_variant, search_variant_symbolic,
            search_variant_db_snp, search_hgvs, search_variant_id, search_allele_id, search_variant_gene_fusion,
            search_variant_gene_copy_number, search_variant_splice_event, search_variant_label_abbreviated,
            search_variant_label_span, search_variant_whole_chromosome,
        )
        clinvar_gene_counts_complete_signal.connect(clinvar_gene_counts_complete_handler)
