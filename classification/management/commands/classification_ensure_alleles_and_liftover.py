from django.core.management.base import BaseCommand
from django.db.models import Q

from classification.autopopulate_evidence_keys.evidence_from_variant import (
    get_clingen_allele_and_evidence_value_for_variant,
)
from classification.enums import ImportedAlleleInfoStatus, SpecialEKeys, SubmissionSource
from classification.models.classification import Classification
from classification.models.classification_import_run import ClassificationImportRun
from classification.models.classification_variant_info_models import ImportedAlleleInfo
from library.guardian_utils import admin_bot
from snpdb.clingen_allele import populate_clingen_alleles_for_variants
from snpdb.enums import ImportSource
from snpdb.liftover import create_liftover_pipelines
from snpdb.models import Allele, Variant
from snpdb.models.models_genome import GenomeBuild


class Command(BaseCommand):
    category = "maintenance"

    def add_arguments(self, parser):
        parser.add_argument('--add-clingen-allele', action='store_true',
                            help="Add 'clingen_allele_id' to Classifications missing it")

    def handle(self, *args, **options):
        add_clingen_allele = options["add_clingen_allele"]
        for genome_build in GenomeBuild.builds_with_annotation():
            # Note: This deliberately only gets classifications where the submitting variant was against this genome build
            # ie we don't use ClassificationQuerySet.variant_q() to get liftovers
            contigs_q = Variant.get_contigs_q(genome_build)
            variants_qs = Variant.objects.filter(contigs_q, importedalleleinfo__isnull=False)
            if variants_qs.exists():
                print(f"{genome_build} has variants - creating Allele/ClinGen + liftover")
                populate_clingen_alleles_for_variants(genome_build, variants_qs)
                # Before liftover: the relink when a liftover completes finds records by their allele
                self._relink_allele_infos_missing_allele_or_build(variants_qs)

                allele_qs = Allele.objects.filter(variantallele__variant__in=variants_qs)
                create_liftover_pipelines(admin_bot(), allele_qs, ImportSource.COMMAND_LINE, genome_build)

                if add_clingen_allele:
                    # Patch those ClinGen alleles into the variant classifications
                    clingen_allele_key_null = "evidence__%s__isnull" % SpecialEKeys.CLINGEN_ALLELE_ID
                    with ClassificationImportRun.running(f"add-clingen-allele-{genome_build}", notify=False) as import_run:
                        for vc in Classification.objects.filter(variant__in=variants_qs,
                                                                **{clingen_allele_key_null: True}):
                            _, evidence_value, _ = get_clingen_allele_and_evidence_value_for_variant(genome_build,
                                                                                                     vc.variant)
                            vc.patch_value({SpecialEKeys.CLINGEN_ALLELE_ID: evidence_value},
                                           source=SubmissionSource.VARIANT_GRID)
                            vc.save()
                            import_run.heartbeat()

                    print(f"Added {SpecialEKeys.CLINGEN_ALLELE_ID} to {import_run.row_count} classifications")

    @staticmethod
    def _relink_allele_infos_missing_allele_or_build(variants_qs):
        """ An import or liftover that failed after matching (e.g. ClinGen down #2995) leaves records with no allele,
            or without the other build's variant, that nothing relinks later """
        missing_allele_or_build_q = Q(allele__isnull=True) | Q(status=ImportedAlleleInfoStatus.MATCHED_IMPORTED_BUILD)
        allele_info_qs = ImportedAlleleInfo.objects.filter(missing_allele_or_build_q, matched_variant__in=variants_qs)
        with ClassificationImportRun.running("ensure-alleles-relink", notify=False) as import_run:
            for allele_info in allele_info_qs.iterator():
                allele_info.refresh_and_save()
                import_run.heartbeat()
        print(f"Relinked {import_run.row_count} imported allele infos")
