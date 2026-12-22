"""
The menu registry for VariantGrid deployments (#2007): the top bar and every sub-menu, declared once and picked by
url name - see uicore/menus.py for how a url name maps to a menu and uicore/page_frame.py for rendering.
`settings.MENUS` names this tuple; a deployment repo can point it at its own module built from these
(`BASE + (Menu(...),)`, or `dataclasses.replace(menu, items=...)` to add items to one). Per-deployment hiding stays
in URLS_NAME_REGISTER; `condition` is only for the few items that depend on a setting.
"""
from django.conf import settings

from library.django_utils import public_pages_enabled
from uicore.menus import Menu, MenuItem, is_url_visible

HELP_ICON = "fas fa-question-circle"  # reference pages that explain rules or data rather than holding records


def _seqauto_disabled() -> bool:
    return not settings.SEQAUTO_ENABLED


def _variants_menu_hidden() -> bool:
    """ Shariant has no Variants menu, so Liftover moves to Settings """
    return not is_url_visible('variants')


LIFTOVER = MenuItem('liftover_runs', title="Liftover", admin_only=True, pages=('view_liftover_run',))
SEQUENCING_SOFTWARE_VERSIONS_PAGES = ('view_aligner', 'view_assay', 'view_library', 'view_sequencer',
                                      'view_variant_caller', 'view_variant_calling_pipeline')

MENUS: tuple[Menu, ...] = (
    Menu('sequencing', 'Sequencing', 'sequencing_data', items=(
        MenuItem('qc_coverage', title="Coverage", pages=('genome_build_qc_coverage',)),
        MenuItem('enrichment_kits_list', title="Enrichment Kits",
                 pages=('view_enrichment_kit', 'view_enrichment_kit_gene_coverage', 'view_gold_coverage_summary')),
        MenuItem('qc_data', title="QC Data", pages=('view_qc',)),
        MenuItem('qc_graphs', title="QC Graphs"),
        MenuItem('sequencing_data', title="Seq Runs",
                 pages=('view_sequencing_run', 'view_sequencing_run_tab', 'view_experiment', 'view_alignment_file',
                        'view_unaligned_reads', 'view_single_sample_vcf', 'view_joint_called_vcf',
                        'view_tso500_pair')),
        MenuItem('sequencing_stats', title="Seq Stats", pages=('sequencing_stats_data',)),
        MenuItem('sequencing_software_versions', title="Seq / Software Versions", admin_only=True,
                 pages=SEQUENCING_SOFTWARE_VERSIONS_PAGES),
    )),
    Menu('data', 'Data', 'data', items=(
        MenuItem('data'),
        MenuItem('upload', pages=('view_uploaded_file', 'view_upload_pipeline',
                                  'view_upload_pipeline_warnings_and_errors')),
    ), pages=('index', 'dashboard', 'search', 'staff_only', 'view_vcf', 'view_sample', 'bulk_group_permissions',
              'view_genome_build', 'view_contig', 'view_genomic_intervals', 'ontology_term',
              'mme_classification_panel', 'mme_view_submission', 'mme_view_inbound_match',
              'start_review', 'edit_review')),
    Menu('patients', 'Patients', 'patients', items=(
        MenuItem('cases', pages=('view_case',)),
        MenuItem('cohorts', pages=('view_cohort', 'cohort_gene_counts', 'cohort_hotspot')),
        MenuItem('patients', pages=('view_patient', 'patient_term_approvals', 'patient_term_approvals_offset',
                                    'patient_term_matches')),
        MenuItem('specimens', pages=('view_specimen',)),
        MenuItem('extractions', pages=('view_extraction', 'unmatched_extractions')),
        MenuItem('pedigrees', pages=('view_pedigree', 'view_ped_file')),
        MenuItem('duos', pages=('view_duo',)),
        MenuItem('trios', pages=('view_trio', 'trio_karyomapping')),
        MenuItem('quads', pages=('view_quad',)),
        MenuItem('patient_imports', pages=('view_patient_import', 'view_patient_record',
                                           'import_patient_records_details')),
    )),
    Menu('tests', 'Tests', 'pathology_tests', top_bar_condition=lambda: settings.PATHOLOGY_TESTS_ENABLED, items=(
        MenuItem('pathology_tests', title="Test Requests", pages=('view_pathology_test_order',)),
        MenuItem('manage_pathology_tests', title="Manage Tests",
                 pages=('view_pathology_test', 'view_pathology_test_version')),
    )),
    Menu('analysis', 'Analysis', 'analyses', items=(
        MenuItem('analysis_status', title="Analysis Status", admin_only=True),
        MenuItem('analyses'),
        MenuItem('analysis_templates', title="Templates",
                 pages=('analysis_templates_auto_launch', 'analysis_template_settings')),
        MenuItem('reanalysis_candidate_search', title="Candidate Search", pages=('new_reanalysis_candidate_search',)),
    ), pages=('analysis', 'analysis_node', 'trio_wizard', 'quad_wizard', 'duo_wizard', 'view_mutational_signature')),
    Menu('classifications', 'Classifications', 'classifications', items=(
        MenuItem('activity', admin_only=True, pages=('activity_lab', 'activity_user', 'activity_discordance')),
        MenuItem('view_imported_allele_info', title="Imported Alleles", admin_only=True,
                 pages=('view_imported_allele_info_detail',)),
        MenuItem('clinvar_match', title="ClinVar Match", admin_only=True),
        MenuItem('classification_import_tool', title="Import Test", admin_only=True),
        MenuItem('hgvs_resolution_tool', title="HGVS Test", admin_only=True),
        MenuItem('condition_match_test', title="Condition Test", admin_only=True, pages=('condition_obsoletes',)),
        MenuItem('classification_view_metrics', title="View Metrics", admin_only=True),
        MenuItem('classification_reclassification_analytics', title="Reclassification", admin_only=True),
        MenuItem('classification_dashboard', title="Dashboard", icon="fas fa-home"),
        MenuItem('overlaps', title="Overlaps & Discordances",
                 pages=('overlap', 'overlap_history', 'action_overlap_review', 'discordance_report',
                        'discordance_report_deprecated', 'discordance_report_review_action')),
        MenuItem('classifications', pages=('view_classification', 'classification_history', 'classification_diff')),
        MenuItem('classification_candidate_search', title="Candidate Search",
                 pages=('new_classification_evidence_update_candidate_search',
                        'new_cross_sample_classification_candidate_search', 'view_candidate_search_run',
                        'classify_candidate')),
        MenuItem('clinvar_key_summary', title="ClinVar", pages=('clinvar_export',)),
        MenuItem('condition_matchings', title="Condition Matching",
                 pages=('condition_matching', 'condition_matchings_lab')),
        MenuItem('vus', title="VUS Resolution"),
        MenuItem('labs'),
        MenuItem('classification_graphs', title="Graphs / Stats"),
        MenuItem('classification_export', title="Export", pages=('classification_export_redirect',)),
        MenuItem('classification_grouping_export_config', title="Export NEW",
                 pages=('classification_grouping_export_redirect',)),
        MenuItem('classification_upload_unmapped', title="Upload",
                 pages=('classification_upload_unmapped_lab', 'classification_upload_unmapped_status')),
        MenuItem('evidence_keys', title="Evidence Keys", icon=HELP_ICON, condition=lambda: settings.CLASSIFICATION_MENU_LINK_TO_EVIDENCE_KEYS),
    ), pages=('create_classification_for_variant', 'create_classification_for_variant_tag',
              'create_classification_from_hgvs', 'internal_lab_download', 'lab_gene_classification_counts')),
    Menu('genes', 'Genes', 'gene_lists', items=(
        MenuItem('genes', pages=('genome_build_genes',)),
        MenuItem('canonical_transcripts', pages=('view_canonical_transcript_collection',)),
        MenuItem('gene_grid', pages=('passed_gene_grid',)),
        MenuItem('gene_lists', pages=('view_gene_list',)),
        MenuItem('gene_wiki'),
        MenuItem('gene_symbol_matching', title="Symbol Matching", icon=HELP_ICON),
    ), pages=('view_gene', 'view_gene_symbol', 'view_gene_symbol_genome_build', 'citable_gene',
              'view_transcript', 'view_transcript_version')),
    Menu('variants', 'Variants', 'variant_tags', items=(
        LIFTOVER,
        MenuItem('variant_tags', title="Tagged Variants", pages=('genome_build_variant_tags', 'tag_stats')),
        MenuItem('manual_variant_entry', title="Enter Variants", pages=('watch_manual_variant_entry',)),
        MenuItem('variants', pages=('genome_build_variants',)),
        MenuItem('variant_wiki', title="Variant Wiki", pages=('genome_build_variant_wiki',)),
        MenuItem('variant_types', title="Variant Types", icon=HELP_ICON),
    ), pages=('view_allele', 'view_allele_compact', 'view_variant', 'view_variant_genome_build', 'citable_variant',
              'view_variant_annotation_history', 'nearby_variants_annotation_version')),
    Menu('annotation', 'Annotation', 'view_annotation_descriptions', items=(
        MenuItem('variant_annotation_runs', title="Pipeline Runs", admin_only=True, pages=('view_annotation_run',)),
        MenuItem('annotation', title="Status"),
        MenuItem('annotation_versions', title="Versions"),
        MenuItem('view_annotation_descriptions', title="Descriptions", icon=HELP_ICON,
                 pages=('view_annotation_descriptions_genome_build',)),
        MenuItem('pathogenicity_thresholds', title="Pathogenicity Thresholds", icon=HELP_ICON),
    ), pages=('view_citation',)),
    # Reached from the username in the navbar rather than the top bar
    Menu('settings', 'Settings', None, footer_template="uicore/menus/logout.html", items=(
        MenuItem('admin', href="/admin/", admin_only=True, external=True),
        MenuItem('eventlog', title="Event Log", admin_only=True),
        MenuItem('api_request_log', title="API Log", admin_only=True,
                 condition=lambda: bool(settings.INTEGRATION_API_TRACKING)),
        MenuItem('email_log', title="Email Log", admin_only=True, pages=('email_detail',)),
        MenuItem('api_tokens_admin', title="All API Tokens", admin_only=True),
        MenuItem('keycloak_admin', title="Keycloak", admin_only=True),
        MenuItem('server_status', admin_only=True),
        MenuItem('anonymous_usage', title="Anonymous Use", admin_only=True, condition=public_pages_enabled),
        MenuItem(LIFTOVER.url_name, title=LIFTOVER.title, admin_only=True, pages=LIFTOVER.pages,
                 condition=_variants_menu_hidden),
        MenuItem('change_password', pages=('password_change_done',)),
        MenuItem('custom_columns', pages=('view_custom_columns',)),
        MenuItem('tag_settings', pages=('view_tag_config_collection', 'tag_merge')),
        MenuItem('igv_integration', title="IGV Integration"),
        MenuItem('sequencing_software_versions', title="Sequencing / Software Versions", admin_only=True,
                 pages=SEQUENCING_SOFTWARE_VERSIONS_PAGES, condition=_seqauto_disabled),
        MenuItem('view_user_settings', title="User Settings"),
        MenuItem('api_tokens', title="API Tokens", pages=('api_token_detail',)),
        MenuItem('changelog'),
        MenuItem('version'),
    ), pages=('view_user', 'view_group', 'view_lab', 'view_organization', 'manual_migrations')),
    # Reached from the inbox icon in the navbar
    Menu('messages', 'Messages', None, items=(
        MenuItem('messages_inbox', title="Inbox", pages=('messages_detail',)),
        MenuItem('messages_trash', title="Trash"),
    ), pages=('messages_outbox', 'messages_compose', 'messages_compose_to')),
)
