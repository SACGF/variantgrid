from django.urls.conf import path as path_standard
from django.views.generic import RedirectView

from analysis.grids import (
    AnalysesColumns,
    AnalysesListColumns,
    AnalysisLogEntryColumns,
    AnalysisNodeIssuesColumns,
    AnalysisTemplatesColumns,
    CandidateColumns,
    CandidateSearchRunColumns,
    NodeColumnSummaryConfig,
    NodeGeneDiseaseClassificationGenesConfig,
    NodeGeneListGenesColumns,
    NodeOntologyGenesConfig,
    NodeTissueExpressionGenesColumns,
    NodeTissueUniProtGenesColumns,
)
from analysis.views import (
    views,
    views_analysis_settings,
    views_autocomplete,
    views_candidate_search,
    views_classify_report,
    views_grid,
    views_json,
    views_karyomapping,
    views_node,
    views_wizard,
)
from library.django_utils import require_superuser
from snpdb.views.datatable_dataframe import DataFrameTableView
from snpdb.views.datatable_view import DatabaseTableView
from variantgrid.perm_path import path

urlpatterns = [
    path('analyses/list/', views.analysis_list, name='analyses'),
    path('analyses/datatable',
         DatabaseTableView.as_view(column_class=AnalysesColumns),
         name='analyses_datatables'),

    path('analysis_templates/', views.analysis_templates, name='analysis_templates'),
    path('analysis_templates/auto_launch/', views.analysis_templates_auto_launch,
         name='analysis_templates_auto_launch'),
    path('<int:analysis_id>/', views.view_analysis, name='analysis'),
    path('<int:analysis_id>/<int:active_node_id>/', views.view_analysis, name='analysis_node'),
    path('clone_analysis/<int:analysis_id>/', views_json.clone_analysis, name='clone_analysis'),
    path('create_analysis_from_template/<genome_build_name>', views.create_analysis_from_template, name='create_analysis_from_template'),
    path('trio_wizard/<int:cohort_id>/<int:sample1_id>/<int:sample2_id>/<int:sample3_id>/', views_wizard.TrioWizardView.as_view(), name='trio_wizard'),
    path('quad_wizard/<int:cohort_id>/<int:sample1_id>/<int:sample2_id>/<int:sample3_id>/<int:sample4_id>/', views_wizard.QuadWizardView.as_view(), name='quad_wizard'),
    path('duo_wizard/<int:cohort_id>/<int:sample1_id>/<int:sample2_id>/', views_wizard.DuoWizardView.as_view(), name='duo_wizard'),

    # Templates
    path('analysis_template/<pk>/save/', views_json.analysis_template_save, name='analysis_template_save'),
    path('analysis_template/<pk>/settings/', views.analysis_template_settings, name='analysis_template_settings'),
    path('analysis_template/<pk>/clone/', views_json.analysis_template_clone, name='analysis_template_clone'),
    path('analysis_template_version/<int:pk>/activate/', views.analysis_template_version_activate,
         name='analysis_template_version_activate'),


    # For node views below - a Node contains the analysis ID - so we don't need to pass analysis_id, but do so
    # to make it easier to debug errors if nodes were deleted

    # Node editors
    path('<int:analysis_id>/<int:analysis_version>/node/view/<int:node_id>/<int:node_version>/<str:extra_filters>/', views_node.node_view, name='node_view'),
    path('<int:analysis_id>/node_update/<int:node_id>/', views_json.NodeUpdate.as_view(), name='node_update'),
    path('<int:analysis_id>/<int:analysis_version>/node_debug/<int:node_id>/<int:node_version>/<str:extra_filters>/', views_node.node_debug, name='node_debug'),
    path(
        '<int:analysis_id>/<int:analysis_version>/node_audit_log/<int:node_id>/<int:node_version>/<str:extra_filters>/',
        views_node.node_audit_log, name='node_audit_log'),
    path('<int:analysis_id>/node_doc/<int:node_id>/', views_node.node_doc, name='node_doc'),
    path('<int:analysis_id>/node_load/<int:node_id>/', views_node.node_load, name='node_load'),
    path('<int:analysis_id>/node_cancel_load/<int:node_id>/', views_node.node_cancel_load, name='node_cancel_load'),
    path('<int:analysis_id>/<int:analysis_version>/node/column_summary/<int:node_id>/<int:node_version>/<str:extra_filters>/<slug:grid_column_name>/<int:significant_figures>/', views_node.node_column_summary, name='node_column_summary'),
    path('<int:analysis_id>/node/node_snp_matrix/<int:node_id>/<int:node_version>/<slug:conversion>/<int:significant_figures>/', views_node.node_snp_matrix, name='node_snp_matrix'),
    path('<int:analysis_id>/<int:analysis_version>/node/graph/<int:node_id>/<int:node_version>/<slug:graph_type_id>/<slug:cmap>/', views_node.node_data_graph, name='node_data_graph'),
    path('<int:analysis_id>/node/cohort_zygosity_filters/<int:node_id>/<int:cohort_id>/', views_node.cohort_zygosity_filters, name='cohort_zygosity_filters'),
    path('<int:analysis_id>/node/sample_source_tree/<int:node_id>/<str:level>/<int:pk>/', views_node.node_sample_source_tree, name='node_sample_source_tree'),
    path('<int:analysis_id>/node/vcf_locus_filters/<int:node_id>/<int:vcf_id>/', views_node.vcf_locus_filters, name='vcf_locus_filters'),
    path('<int:analysis_id>/node/cohort_vcf_locus_filters/<int:node_id>/<int:cohort_id>/', views_node.cohort_vcf_locus_filters, name='cohort_vcf_locus_filters'),
    path('<int:analysis_id>/node/pedigree_vcf_locus_filters/<int:node_id>/<int:pedigree_id>/', views_node.pedigree_vcf_locus_filters, name='pedigree_vcf_locus_filters'),

    # Node JSON
    path('<int:analysis_id>/node/<int:node_id>/data/', views_json.node_data, name='node_data'),
    path('node_presets/<str:node_type>/<int:annotation_version_id>/', views_node.node_presets, name='node_presets'),
    path('<int:analysis_id>/node/create/<node_type>/', views_json.node_create, name='node_create'),
    path('<int:analysis_id>/nodes/copy/', views_json.nodes_copy, name='nodes_copy'),
    path('<int:analysis_id>/nodes/delete/', views_json.nodes_delete, name='nodes_delete'),
    path('<int:analysis_id>/nodes/status/', views_json.nodes_status, name='nodes_status'),
    path('<int:analysis_id>/node/tasks/', views_json.nodes_tasks, name='nodes_tasks'),

    path('<int:analysis_id>/create_filter_child/<int:node_id>/', views_json.create_filter_child, name='create_filter_child'),
    path('<int:analysis_id>/create_extra_filter_child/<int:node_id>/<str:extra_filters>/', views_json.create_extra_filter_child, name='create_extra_filter_child'),
    path('<int:analysis_id>/create_selected_child/<int:node_id>/', views_json.create_selected_child, name='create_selected_child'),

    path('<int:analysis_id>/node_versions/', views_json.analysis_node_versions, name='analysis_node_versions'),
    path('<int:analysis_id>/edit_and_grid/', views.analysis_editor_and_grid, name='analysis_editor_and_grid'),
    path('<int:analysis_id>/edit_and_grid/stand_alone/', views.stand_alone_analysis_editor_and_grid, name='standalone_analysis_editor_and_grid'),

    path('<int:analysis_id>/set_panel_size/', views_json.analysis_set_panel_size, name='analysis_set_panel_size'),
    path('<int:analysis_id>/node_populate_clingen_alleles/<int:node_id>/', views_json.node_populate_clingen_alleles,
         name='node_populate_clingen_alleles'),
    path('<int:analysis_id>/settings/lock', views_analysis_settings.analysis_settings_lock, name='analysis_settings_lock'),
    path('<int:analysis_id>/settings/take_ownership', views_analysis_settings.analysis_take_ownership,
         name='analysis_take_ownership'),
    path('<int:analysis_id>/export/', views.analysis_export, name='analysis_export'),
    path('<int:analysis_id>/settings/', views_analysis_settings.view_analysis_settings, name='analysis_settings'),
    path('<int:analysis_id>/settings_details_tab/', views_analysis_settings.analysis_settings_details_tab, name='analysis_settings_details_tab'),
    path('<int:analysis_id>/settings_node_counts_tab/', views_analysis_settings.analysis_settings_node_counts_tab, name='analysis_settings_node_counts_tab'),
    path('<int:analysis_id>/settings_template_tab/', views_analysis_settings.analysis_settings_template_tab,
         name='analysis_settings_template_tab'),
    path('<int:analysis_id>/settings_audit_log_tab/', views_analysis_settings.analysis_settings_audit_log_tab,
         name='analysis_settings_audit_log_tab'),
    path('<int:analysis_id>/settings_benchmark_tab/', views_analysis_settings.analysis_settings_benchmark_tab,
         name='analysis_settings_benchmark_tab'),
    path('<int:analysis_id>/node_reveal_hidden/<int:node_id>/', views_json.node_reveal_hidden, name='node_reveal_hidden'),
    path('<int:analysis_id>/reload/', views_json.analysis_reload, name='analysis_reload'),
    path('<int:analysis_id>/input_samples/', views_analysis_settings.analysis_input_samples, name='analysis_input_samples'),

    path('<int:analysis_id>/node_graph/<int:node_id>/<int:graph_type_id>/<slug:cmap>/', views_node.node_graph, name='node_graph'),
    path('<int:analysis_id>/column_summary_boxplot/<int:node_id>/<label>/<slug:variant_column>/', views_node.column_summary_boxplot, name='column_summary_boxplot'),
    path('<int:analysis_id>/set_variant_selected/<int:node_id>/', views_json.set_variant_selected, name='set_variant_selected'),

    path('set_variant_tag/<slug:location>/', views_json.set_variant_tag, name='set_variant_tag'),

    path('classification/create_for_variant_tag/<int:variant_tag_id>', views.CreateClassificationForVariantTagView.as_view(),
         name='create_classification_for_variant_tag'),
    path('classification/create_from_variant_tag/<int:variant_tag_id>',
         views.create_classification_from_variant_tag, name='create_classification_from_variant_tag'),

    # Classify & Report tab (sample / patient / specimen / extraction pages)
    path('classify_report/sample/<int:sample_id>', views_classify_report.sample_classify_report_tab,
         name='sample_classify_report_tab'),
    path('classify_report/patient/<int:patient_id>', views_classify_report.patient_classify_report_tab,
         name='patient_classify_report_tab'),
    path('classify_report/specimen/<int:specimen_id>', views_classify_report.specimen_classify_report_tab,
         name='specimen_classify_report_tab'),
    path('classify_report/extraction/<int:extraction_id>', views_classify_report.extraction_classify_report_tab,
         name='extraction_classify_report_tab'),
    path('classify_report/<slug:case_type>/<int:case_id>/summary',
         views_classify_report.classify_report_summary, name='classify_report_summary'),
    path('classify_report/<slug:case_type>/<int:case_id>/variant_tag/<int:variant_tag_id>',
         views_classify_report.classify_report_tag_dialog, name='classify_report_tag_dialog'),
    path('classify_report/<slug:case_type>/<int:case_id>/variant_tag/<int:variant_tag_id>/classify',
         views_classify_report.create_classification_for_case, name='create_classification_for_case'),
    path('classify_report/<slug:case_type>/<int:case_id>/variant_tag/<int:variant_tag_id>/resolve',
         views_classify_report.resolve_variant_tag_for_case, name='resolve_variant_tag_for_case'),
    path('classify_report/<slug:case_type>/<int:case_id>/case_report/dialog',
         views_classify_report.case_report_build_dialog, name='case_report_build_dialog'),
    path('classify_report/<slug:case_type>/<int:case_id>/case_report/build',
         views_classify_report.create_case_report, name='create_case_report'),
    path('classify_report/<slug:case_type>/<int:case_id>/case_report/preview',
         views_classify_report.preview_case_report, name='preview_case_report'),

    # Node Data (bottom right window)
    path('<int:analysis_id>/<int:analysis_version>/node_data_grid/cfg/<int:node_id>/<int:node_version>/<str:extra_filters>/', views_node.node_data_grid, name='node_data_grid'),
    path('<int:analysis_id>/<int:analysis_version>/node_async_wait/<int:node_id>/<int:node_version>/<str:extra_filters>/', views_node.node_async_wait, name='node_async_wait'),
    path('<int:analysis_id>/<int:analysis_version>/node_errors/<int:node_id>/<int:node_version>/<str:extra_filters>/', views_node.node_errors, name='node_errors'),
    path('<int:analysis_id>/node_method_description/<int:node_id>/<int:node_version>', views_node.node_method_description, name='node_method_description'),

    # Analysis templates
    path('<int:analysis_id>/templates/variable/<int:node_id>/', views_json.analysis_template_variable, name='analysis_template_variable'),

    path('cohort_grid_export/<int:cohort_id>/<export_type>/', views_grid.cohort_grid_export,
         name='cohort_grid_export'),
    path('sample_grid_export/<int:sample_id>/<export_type>/', views_grid.sample_grid_export,
         name='sample_grid_export'),

    # Grids
    path('<int:analysis_id>/node_grid/export/', views_grid.node_grid_export, name='node_grid_export'),
    path('<int:analysis_id>/<int:analysis_version>/node_grid/cfg/<int:node_id>/<int:node_version>/<str:extra_filters>/', views_grid.NodeGridConfig.as_view(), name='node_grid_config'),
    path('<int:analysis_id>/node_grid/handler/', views_grid.NodeGridHandler.as_view(), name='node_grid_handler'),

    path('<int:analysis_id>/node_column_summary/datatable/<int:node_id>/<int:node_version>/<str:extra_filters>/<slug:variant_column>/<int:significant_figures>/',
         DataFrameTableView.as_view(column_class=NodeColumnSummaryConfig), name='node_column_summary_datatable'),
    path('analyses/datatable/', DatabaseTableView.as_view(column_class=AnalysesListColumns), name='analyses_list_datatable'),
    path('analyses/tag_counts/', views.analysis_list_tag_counts, name='analysis_list_tag_counts'),
    path('analysis_templates/datatable/', DatabaseTableView.as_view(column_class=AnalysisTemplatesColumns),
         name='analysis_templates_datatable'),
    path('analysis_issues/datatables/',
         require_superuser(DatabaseTableView.as_view(column_class=AnalysisNodeIssuesColumns)), name='analysis_node_issues_datatable'),

    path('<int:analysis_id>/node/ontology/genes/datatable/<int:node_id>/<int:version>/',
         DataFrameTableView.as_view(column_class=NodeOntologyGenesConfig), name='node_ontology_genes_datatable'),
    path('<int:analysis_id>/node/gene_disease_classification/datatable/<int:node_id>/<int:version>/',
         DataFrameTableView.as_view(column_class=NodeGeneDiseaseClassificationGenesConfig),
         name='node_gene_disease_classification_genes_datatable'),

    path('<int:analysis_id>/node/tissue/genes/datatables/<int:node_id>/<int:version>/',
         DatabaseTableView.as_view(column_class=NodeTissueExpressionGenesColumns), name='node_tissue_expression_genes_datatable'),
    path('<int:analysis_id>/node/tissue_uniprot/genes/datatables/<int:node_id>/<int:version>/',
         DatabaseTableView.as_view(column_class=NodeTissueUniProtGenesColumns), name='node_tissue_uniprot_genes_datatable'),

    path('<int:analysis_id>/node/<int:node_id>/<int:version>/gene_list_genes/<int:gene_list_id>',
         DatabaseTableView.as_view(column_class=NodeGeneListGenesColumns),
         name='analysis_node_gene_list_genes_datatable'),

    path('analysis_status', views.view_analysis_status, name='analysis_status'),
    path_standard('analysis_issues', RedirectView.as_view(pattern_name='analysis_status', permanent=True, query_string=True)),
    path('analysis_log_entry/datatable',
         DatabaseTableView.as_view(column_class=AnalysisLogEntryColumns),
         name='analysis_log_entry_datatable'),

    # Mutational Signature
    path('view_mutational_signature/<int:pk>/', views.view_mutational_signature, name='view_mutational_signature'),

    # karyomapping
    path('trio/karyomapping/<int:trio_id>/', views_karyomapping.trio_karyomapping, name='trio_karyomapping'),
    path('trio/karyomapping/<int:trio_id>/csv/', views_karyomapping.trio_karyomapping_gene_csv, name='trio_karyomapping_gene_csv'),
    path('trio/karyomapping/<int:trio_id>/qc/', views_karyomapping.trio_karyomapping_qc_tab, name='trio_karyomapping_qc_tab'),

    # Candidates / Reanalysis
    path('candidate_search/<int:pk>', views_candidate_search.view_candidate_search_run, name='view_candidate_search_run'),
    path('candidate_search/reanalysis/new', views_candidate_search.NewReanalysisCandidateSearchView.as_view(), name='new_reanalysis_candidate_search'),
    path('candidate_search/reanalysis', views_candidate_search.ReanalyisCandidateSearchView.as_view(), name='reanalysis_candidate_search'),
    path('candidate_search/candidate/classify/<int:candidate_id>/create/',
         views_candidate_search.create_classification_for_candidate, name='create_classification_for_candidate'),
    path('candidate_search/candidate/classify/<int:candidate_id>',
         views_candidate_search.CreateClassificationForCandidateView.as_view(),
         name='classify_candidate'),
    path('candidate_search/json/<int:candidate_id>/', views_json.set_candidate_status,
         name='set_candidate_status'),
    path('candidate_search/json/<int:pk>', views_json.get_candidate_search_run_json,
         name='get_candidate_search_run_json'),
    path('candidate_search/runs/datatable',
         DatabaseTableView.as_view(column_class=CandidateSearchRunColumns),
         name='candidate_search_runs_datatable'),

    path('candidate_search/run/<int:candidate_search_run_id>/datatable',
         DatabaseTableView.as_view(column_class=CandidateColumns),
         name='candidate_datatable'),

    # Autocompletes
    path('autocomplete/Analysis/', views_autocomplete.AnalysisAutocompleteView.as_view(), name='analysis_autocomplete'),
    path('autocomplete/AnalysisTemplate/', views_autocomplete.AnalysisTemplateAutocompleteView.as_view(),
         name='analysis_template_autocomplete'),
]
