# analysis — agent notes
Owns: Analysis (a DAG of AnalysisNode subclasses filtering Variants), AnalysisEdge, NodeVersion/NodeCache/NodeTask,
the lease-based node scheduler, templates (AnalysisTemplate/Version/Run, AnalysisVariable), VariantTag, node editors, node grid + export.
Start with:
- models/nodes/analysis_node.py — AnalysisNode base (fields, versioning, load/counts, save cascade) + AnalysisEdge/Dag;
  node_samples_mixin / node_query_mixin (Q composition) / node_display_mixin / node_errors_mixin hold the rest,
  each docstring listing the hooks a node overrides
- models/nodes/node_version.py — NodeVersion and what cascades from it (NodeTask, NodeCache, column summaries);
  node_vcf_filter.py / node_allele_frequency.py — the VCF and allele frequency filters several nodes share
- models/nodes/sources/*.py, models/nodes/filters/*.py — one module per concrete node
- models/models_analysis.py — Analysis (locking, can_write), AnalysisTemplate/Version/Run; auto_launch.py — auto-launched template runs
- tasks/analysis_update_tasks.py + tasks/node_update_tasks.py — dispatcher and the per-node celery tasks
- models/nodes/node_utils.py — update_analysis (entry point after any edit), reload_analysis_nodes, tag recounts
- views/nodes/node_view.py + forms/forms_nodes.py — node editors; grids.py + grid_export.py — node grid/export
Patterns here:
- A node is a filter, not a result set. Override `_get_node_q` (or `_get_node_arg_q_dict` when the Q needs an annotation
  alias such as a cohort genotype join); leave `get_queryset` alone. `analysis/models/nodes/node_query_mixin.py:NodeQueryMixin.get_arg_q_dict`
  merges parent dicts with the node's own via `AnalysisNode.merge_arg_q_dicts`, and
  `analysis/models/nodes/node_query_mixin.py:annotate_and_filter_queryset` annotates once per alias then filters — a chain
  of nodes is one SQL query.
- Declare `min_inputs`/`max_inputs` on the subclass (0/0 = source, `AnalysisNode.PARENT_CAP_NOT_SET` = unbounded,
  `analysis/models/nodes/filters/merge_node.py:MergeNode`). Set `uses_parent_queryset = False` and override
  `_get_arg_q_dict_from_parents_and_node` only when the node combines parents itself
  (`analysis/models/nodes/filters/venn_node.py:VennNode`). A pass-through node returns False from `modifies_parents` to
  reuse the parent's counts and cache (`analysis/models/nodes/filters/gene_list_node.py:GeneListNode.modifies_parents`).
- A node setting kept in a child table is copied by `save_clone` but only exported if its serializer nests it, by natural
  key (contig name, tag id, lab group name) since an import may be on another system or build
  (`analysis/serializers.py:AllVariantsNodeSerializer`). One keyed by the server's own samples, cohorts or VCFs goes in
  `analysis/analysis_import_export.py:NON_PORTABLE_NODE_CONFIG` instead, so the import warns. `TestNodeSerializerCoverage`
  fails on a child table that is in neither.
- A count badge (a `BuiltInFilters` label) is a node configuration, declared in that node class's
  `COUNT_LABEL_FIELDS`: `analysis/models/nodes/analysis_node.py:AnalysisNode.count_label_node` builds it - the badge's
  count is its Q, the badge click drops it - and `AnalysisNode.matches_count_label` lets a node configured that way
  reuse its parent's count. `BuiltInFilterNode` is `disabled`, kept only for existing rows.
- Editing a node: set `queryset_dirty = True`, `save()`, then `analysis/models/nodes/node_utils.py:update_analysis`.
  `analysis/models/nodes/analysis_node.py:AnalysisNode._save` bumps `version`, sets DIRTY, cascades the bump to every
  descendant and creates the NodeVersion row. Everything version-scoped (Redis Q cache keyed on NodeVersion pk, NodeCache,
  NodeTask) cascades from NodeVersion; `analysis/tasks/node_update_tasks.py:delete_analysis_old_node_versions`
  drops the old ones. The stored `valid` is only recomputed when a save changes its inputs
  (`AnalysisNode._validity_inputs_changed`) - code that joins a node up without `add_parent` (`add_child`,
  copying edges in a clone) sets `node.valid = node.is_valid` itself. Move/connect edits go through `analysis/views/views_json.py:NodeUpdate`.
- Scheduling is state-driven, not a prebuilt chain: `analysis/tasks/analysis_update_tasks.py:create_and_launch_analysis_tasks`
  (on `scheduling_single_worker`) calls `analysis/tasks/analysis_update_tasks.py:lease_ready_nodes`, which claims DIRTY
  nodes whose parents are all in `analysis/enums/analysis_enums.py:NodeStatus.READY_STATUSES` (error parents count — the child
  fails fast with ERROR_WITH_PARENT); each `analysis/tasks/node_update_tasks.py:update_node_task` re-triggers the
  dispatcher when it finishes. `analysis/tasks/analysis_update_tasks.py:dispatch_analysis_backlog` is the periodic sweep.
- `analysis/scheduler_status.py` is the operator's view of the lease state (the superuser Analysis Status page):
  waiting / backing off / dispatched / running / lapsed. Its buckets are defined with `_live_lease_q` and the
  `run_after` gate of `lease_ready_nodes`, so the page and the dispatcher cannot disagree - change them together.
- Node-specific load work goes in `_load`, returning a dict of fields to persist;
  `analysis/models/nodes/analysis_node.py:AnalysisNode.load` then runs `node_counts` (one aggregate per configured count
  label, plus the exact pk list for nodes under `ANALYSIS_NODE_STORE_ID_SIZE_MAX`) and writes via `AnalysisNode.update`.
  The load's products live on the NodeVersion row: `variant_ids` (the pk list) and `load_data` — `{"counts": {label: count}}`
  plus `{"timings": {phase: seconds}}` and whatever `_get_load_data()` contributes. Every write of those goes through
  `.update()`/raw SQL, so it sets `modified` explicitly.
- Expensive set operations materialise instead of composing: override `use_cache`/`write_cache` to fill a VariantCollection
  (`analysis/models/nodes/filters/intersection_node.py:IntersectionNode.use_cache`); VennNode keeps its own
  `analysis/models/nodes/filters/venn_node.py:VennNodeCache` keyed on the two parent NodeVersions.
- The Duo/Trio/Quad wizards are one view and one template: `analysis/views/views_wizard.py:FamilyWizardView` +
  `analysis/templates/analysis/family_wizard.html`, driven by the subclass's `family_*`/`role_*` attributes. A sample's
  role says which family member it is (Mother/Father/Proband/Sibling), and a parent role is withheld from a sample
  whose patient record's sex contradicts it (fix the patient), while a sex only guessed from chrX is just a warning in
  the row (`analysis/forms/forms.py:FamilyWizardForm`) - a Duo stores its relative's role as the Duo's relationship.
- Duo/Trio/Quad differ only in their family: each node's `FAMILY_SHAPE`
  (`analysis/models/nodes/family_inheritance.py:FamilyShape` - the FK to the family and its members in order, each with
  its affected and require-zygosity fields). The modes, the node methods, the editor's zygosity table and the editor
  form/view (`analysis/views/nodes/node_views.py:FamilyNodeView`) are written once against it; a family's own module
  holds only its zygosity tuples where they differ (a recessive sibling, a Duo's relationship) and its inheritance errors.
- A Duo's second member is a *relative*, not necessarily a parent: `relationship` is Mother, Father or Sibling (#1861).
  A sibling pair carries no transmission, so the parent-only modes ('Absent in parent', 'Dominant (mosaic parent)') raise
  an inheritance error; the recessive modes ask the sibling for the proband's own genotype when they're affected and
  anything short of homozygous when they're not (`analysis/models/nodes/family_inheritance.py:AbstractFamilyInheritance.sibling_zygosities`),
  and comp het collapses to one unphased branch. A Quad's sibling is held to their affected status the same way
  in every mode (#2920): affected shares the proband's genotype - Denovo included, a de novo both children carry -
  and comp het filters only an affected sibling, HET for each hit. 'Any Affected' and 'Shared by all affected'
  (#2921) are the union and intersection of the affected members' variants with no inheritance model: neither asks
  anything of an unaffected member, and a member a mode doesn't filter has an empty zygosity set, which the Q, the
  method summary and the zygosity table ('--') all leave out. The node editor's zygosity table is keyed on the plainest name that
  still tells its rows apart - `relative`, plus a `_<relationship>` and/or `_affected`/`_unaffected` suffix only where
  the mode reads differently - and `duonode_editor.html`'s `lookup()` tries those in the same order.
- `analysis/models/nodes/filters/phenotype_node.py:PhenotypeNode.get_phenotype_source` is the one place the node's
  patient-or-cohort choice is resolved - every term and gene lookup goes through it, and both models carry
  `patients/models/has_phenotype_description_mixin.py:HasPhenotypeDescriptionMixin` so the calls are identical.
- A node card says what the node is in its name (`get_node_name`, up to 3 lines), badge (`get_node_icon`) and chips
  (`get_node_chips`, `analysis/models/nodes/node_display.py:NodeChip`, full text in `title`). Line 1 is the thing the
  node reads - the sample, cohort, family, gene list, tag - never a count ("1 x panels") or a mode; line 2 the mode
  or headline filter; every other setting that differs between two nodes of the class is a chip, left out at its
  default. A line is cut to 30 characters by `analysis/models/nodes/node_display.py:truncate_name_line`; several
  things sharing line 1 are the first plus "+N more" (`first_and_more_name_line`), with a chip each. The 64px card
  fits about 9 characters a row, so `analysis_nodes.js` draws each line as its own span clamped to 2 rows (lines 3+
  to 1) - a long line 1 can't hide line 2. The full name, each chip with its `title` and the class help are on the
  node's hover card (`setupNodeHoverCard`, a Bootstrap popover built from the node's data each time it shows). `name` is
  stored at save (`auto_node_name`), so a changed `get_node_name` shows on existing nodes once they are next saved.
- Node editor = ModelForm subclass of `analysis/forms/forms_nodes.py:BaseNodeForm` + a `NodeView` subclass in views/nodes/
  with `model` set + template `analysis/node_editors/<classname>_editor.html`.
  `analysis/views/views_node.py:get_node_view_classes_by_class` finds the view by `model`, so defining the class registers it;
  `analysis/views/nodes/node_view.py:NodeView.form_valid` does the dirty/save/update_analysis dance for you.
  The All Variants and Effect editors' variant type checkboxes are one `snpdb/forms.py:VariantTypesField` over
  a `variant_types` ArrayField of `snpdb/variant_filters.py:VariantType` tokens, rendered inside
  `.editor-choices`; the tokens, labels, name text and Q all come from `snpdb/variant_filters.py`.
- The Effect editor is laid out as its query (#2836): "Any of" (filters with `_required` off) and "All of" (`_required`
  on, plus variant type and the repeat / SV artefact regions, which always narrow). Each row is one
  `analysis/models/nodes/filters/damage_node_filters.py:EffectFilter` - its fields, group and words. The editor draws
  only the rows with a value and moves one by writing its `_required`, so the form posts what it always has; the
  sentence under the groups, the node's summary, hover card and chip titles all read those words, and the node's
  chips sit inside an "Any of" / "All of" group chip (`NodeChip.children`). A new filter is an `EffectFilter` there,
  not template markup.
- A required splicing filter with allow null keeps a variant with none of the splicing scores it reads. Nodes saved
  before that (#2836) kept any variant missing one score - nearly all, as dbscSNV only scores splice-consensus SNVs -
  and keep that rule while `DamageNode.splice_allow_null_any_missing` is set (migration 0021, exports without the key
  via `analysis/analysis_import_export.py:upgrade_legacy_node_fields`), so their Q and cached results don't change.
  The editor only offers that rule on such nodes, with a switch off it.
- A Population node at ≤ 5% never reads the common genotype partition, so a `keep_...` option there only works for
  variants `snpdb/common_variants.py:UNCOMMON_VARIANT_SOURCES` keeps out of it: a new one needs a source there too.
- ACMG presets on the Effect, Population and ClinVar editors (`analysis/node_presets.py`, #2605) fill the form
  client side; the only thing saved is the node's name - the hidden `preset` field carries the picked key, and
  `BaseNodeForm._post_clean` names the node `NodePreset.name` with auto name off. `BaseNodeForm.get_preset_data`
  hands `node_presets.js` a complete form state per preset (every field back to the model default, then the criterion's cutoffs), so a filter the node already had
  can't quietly AND itself in. A form-only field names its reset value in `PRESET_FIELD_DEFAULTS`, a field a
  preset must leave alone goes in `PRESET_KEEP_FIELDS`, and an editor control the generic fill can't drive (the
  Effect node's sliders) registers `nodeEditorHooks.applyPresetField`. The Population presets are lab policy,
  `PopulationNodePreset` rows (one per mode of inheritance, seeded in `analysis/migrations/0011_population_node_presets.py`)
  edited in Django admin; every other cutoff is the Pathogenicity Thresholds page's.
- The sample / patient / specimen / extraction page's Classify & Report tab is `analysis/classify_report.py` +
  `analysis/views/views_classify_report.py` (it lives here because it is built on VariantTag - analysis may import
  classification, never the other way round). Above sample level a case is whatever
  `patients/sample_grouping.py:get_sample_group` resolves, so a TSO 500 case's DNA and RNA arms are one case reported
  from the specimen its measures hang off (`analysis/classify_report.py:ClassifyReportCase._for_source`).
  A tagging is in a case's queue when `Tag.requires_classification` and it belongs to one of the case's samples: its own `VariantTag.sample` (the study's proband, from
  `analysis/models/nodes/node_samples_mixin.py:NodeSamplesMixin.get_proband_sample` at tag time), else its `VariantTag.patient`
  (`AnalysisNode.get_proband_patient` - a node above sample level names the person while leaving which of their VCFs
  open, so the tagging is on the patient's tab and on each of that patient's sample tabs), else the analysis it was made
  in contains the sample. Carrying the variant is only a display filter for a tagging with no sample - a relative who is
  HET for the proband's variant does not need their own classification, so it never assigns ownership.
  `analysis/variant_tag_operations.py:sample_carries_variant` treats a genotype row as the call when the sample's VCF
  has no GT field (`Sample.has_genotype`) - a fusion caller reports read support, so every zygosity is unknown.
- The queue row's button only opens the dialog when the allele has been curated before - there is something to choose
  between. With nothing previous it links straight to the full create page in a new tab
  (`analysis/classify_report.py:ClassifyQueueRow.full_form_url`), which offers transcript, bucket and sample properly.
  The dialog's own "full form" button goes to the same URL, so starting from scratch is always the full page and the
  dialog is only ever the copy-from-previous shortcut.
- Every route into the full create page goes through the tagging, analysis or not
  (`create_classification_for_variant_tag`, posting to `analysis/views/views.py:create_classification_from_variant_tag`) -
  the analysis alone cannot say which of its taggings a record is for. The page starts on the tagging's own sample, since
  a record without it never reaches the case's queue row or its report. Its sample dropdown is a `ModelSelect2` fed by
  `snpdb/views/views_autocomplete.py:SampleAutocompleteView`, so narrowing `fields['sample'].queryset` only validates the
  POST - what the user sees is narrowed by forwarding the tagging's patient to the autocomplete
  (`analysis/views/views.py:CreateClassificationForVariantTagView`, the same `forward.Const` the specimen autocomplete
  takes).
- The tab's case report half is server rendered throughout: the ticked classifications are posted to
  `case_report_build_dialog`, changing the template re-posts it (a different template asks for different
  `case_fields`), and `create_case_report` replaces the modal body with the preview and the downloads. Finalise,
  Rebuild documents, New version and the LIS fields act on one CaseReport (`classification/views/views_case_report.py`)
  and then reload the tab, so the Reports card is always redrawn from the database rather than patched in place.
- A classification can only be ticked for a report once it is ready (`analysis/classify_report.py:ReportCandidate`):
  no validation errors and no unsubmitted edits. Share level cannot say this - creating a record publishes it to the
  lab with its mandatory keys still empty - so the tab shows the share level beside an error count that links to the
  form, and `_selected_modifications` drops a record that isn't ready if it is posted anyway. A test fixture that is
  meant to reach a report needs `analysis/tests/test_classify_report.py:READY_EVIDENCE`.
- The Classify & Report tab's label carries the counts (`analysis/views/views_classify_report.py:classify_report_summary`,
  drawn by `analysis/templates/analysis/classify_report_tab_counts.html`), so a page says whether there is anything to do
  before the tab is opened. It is fetched after render - deciding which taggings are the case's walks every analysis its
  samples are in, which is too much for page load.
- "Classify all" walks `analysis/classify_report.py:ClassifyQueueRow.needs_classification` rows, not unresolved ones -
  a row whose allele has been classified is waiting on "Clear tag", and offering it again would make a second record every
  time the wizard runs.
- The queue dialog's previous classifications are filtered to the tag's allele origin bucket
  (`analysis/classify_report.py:tag_allele_origin_bucket`; "Both" means no filter), and an external lab's record is listed
  without "Apply to this sample". Where a tagged allele has nothing of the lab's own, the dialog offers the gene level
  candidates instead - the same `ClassificationConsensus.gene_consensus_groups` rows the create page shows.
- A to-do tagging is resolved against a classification rather than deleted
  (`analysis/variant_tag_operations.py:resolve_variant_tag`), so it stays as the record of what was flagged. That happens
  by itself when the classification is of the tagging's own sample, when the create form was launched from the tagging
  (`analysis/variant_tag_operations.py:resolve_launching_variant_tag` - clicking its "New classification" is the scientist
  saying whose it is), and via the queue row's "Clear tag" button otherwise. A tagging is done only while its
  `resolved_classification` is live - withdrawing or deleting that record puts the to-do back (`VariantTag.is_resolved`;
  the FK is SET_NULL and `resolved` keeps its date, so never test `resolved` alone).
- Every "New Classification" button scopes with `snpdb/models/models.py:Tag.classify_queue_qs` rather than naming a tag,
  so a lab's own queue tag is offered and resolved the same way: the tag node editor's Classifications tab
  (`analysis/views/nodes/node_views.py:TagNodeView`), the variant tags grid (`variantopedia/grids.py:VariantTagsColumns`)
  and the Classify & Report tab. Retiring a tag takes it out of the vocabulary, so its taggings stop being to-dos.
- A tagging's identity in an analysis is (variant, tag, analysis, user, sample, patient) - both being the tagged
  node's proband (`AnalysisNode.get_proband`, one walk for the two), worked out before the `get_or_create` in
  `analysis/views/views_json.py:set_variant_tag` and enforced by `varianttag_one_per_person_in_analysis`
  (`nulls_distinct=False`, so an analysis has at most one tagging that names nobody). Sample and patient resolve
  independently, so an extraction level node whose DNA arm has two callers still tags for the person. A tagging never
  changes who it is about: tagging for this proband adds a row rather than taking the tag off a sibling, and the X on a
  pill deletes that one tagging by pk.
- The analysis grid draws one pill per tagging, marked with whose it is: a tagging that names someone - a sample, or
  just the patient - gets a solid person marker naming them, boxed as well where that isn't the proband of the node the
  grid is showing (`nodeProbandSampleId` / `nodeProbandPatientId`), and one that names nobody gets a hollow person.
  `variantTags` is `{variant_id: [{id, tag, sample, patient, patient_name, resolved}]}` - one entry per tagging,
  resolution included. The patient's name rides on the tagging (a de-identified patient shows as their code), while a
  sample's comes from `render_analysis_samples_dict` (@see `render_variant_tags_dict`, `VariantGridFormat.tags`,
  `variantTaggingPillOptions` in `grid.js`).
- Beside the tags column's (+) the grid draws one coloured (+) per quick tag - the tags ticked "1-click" on the tag
  config collection (`snpdb/models/models_user_settings.py:TagConfig`), reaching the page as `variantQuickTags` via
  `analysis/templatetags/tag_config_tags.py:render_variant_quick_tags`. They are always drawn, whether or not the
  row already has the tag: whose a tagging is makes "already tagged" a per-proband question, and a second click is a
  no-op (#1888).
- A resolved tagging is hidden from the work lists: the tags node (`TagNode.include_resolved`, off by default), the
  variant page's tag list and the variant tags page. `TagConfigCollection.show_resolved_variant_tags` shows them - read
  from the user's tag config like tag colours (`variantopedia/grids.py:show_resolved_variant_tags`), which a page's
  "Show resolved" checkbox flips for a look via the `show_resolved` param (never stored); a tag node copies it only
  when created, so existing nodes keep their setting (#1901). They all filter with
  `analysis/models/models_variant_tag.py:VariantTag.unresolved_q` - the SQL twin of `is_resolved` - never a bare
  `resolved__isnull=True`. The analysis grid keeps the pill, since clicking it is how a tag is removed, and draws it
  as done. Tag stats and the analyses list pills are history and count everything.
- A sample-bound filter node (Zygosity, Allele Frequency, MOI, Gene List) applies to one sample **or** one patient
  (`analysis/models/nodes/cohort_mixin.py:AncestorSampleMixin` - exactly one of `sample`/`patient` is set, both null is
  unset, and the editors pick either through the one `sample_source` control,
  `analysis/forms/forms_nodes.py:AncestorSampleSourceMixin`). `handle_ancestor_input_samples_changed` sets
  the proband sample where there is one, else the proband patient - which is what a group level SampleNode gives it
  (#1855). In patient mode `get_filter_samples()` is every ancestor sample of that patient, so the source node decides
  the reach, and `AncestorSampleMixin._get_filter_samples_arg_q_dict` UNIONs one subquery per sample
  (`analysis/models/nodes/cohort_mixin.py:get_samples_pk_q`, the same helper SampleNode's group levels use) - a Q keyed
  on an alias runs as soon as that alias is annotated, so an OR across two samples' aliases has nowhere to hang. A sample
  with nothing to filter on (no GT, no AF) contributes its rows unfiltered rather than emptying the node.
- Load nodes with `AnalysisNode.objects.get_subclass(pk=...)` / `.select_subclasses()` (`analysis/models/nodes/analysis_node.py:NodeInheritanceManager`).
  `AnalysisNode.node_type` is the concrete class name, so `select_subclasses()` first reads the node types the queryset
  returns and joins only those subclass tables (`analysis/models/nodes/analysis_node.py:NodeInheritanceQuerySet`):
  the full ~24-way join costs far more to plan than to run (#2586). With the type in hand, `node.get_subclass()` or
  `select_node_types("SampleNode")` is one query, and filtering by type is `node_type=`, never a `<subclass>__isnull` join.
  In views use `analysis/views/analysis_permissions.py:get_node_subclass_or_404`, which enforces
  `analysis/models/models_analysis.py:Analysis.can_write` (locked analyses and template snapshots are read-only).
- The request user decides who may open an analysis; everything inside it is permission-checked as the analysis owner
  (`analysis.user`): the grid (`analysis/grids.py:VariantGrid._get_permission_user`), the source pickers
  (`analysis/forms/forms_nodes.py:SampleNodeForm.clean_source`), tag / classification / phenotype nodes, template runs.
  So every viewer sees the same analysis. That covers what is displayed as well as what is queried: node names, grid
  sample labels and the patient details in the node editors check `analysis.user`, never `request.user`, so don't hide
  or relabel something per viewer. Adding a sample or VCF (and its patient) to it shares it with everyone who can see the
  analysis. Someone else with write access can only add sources they can view as well
  (`analysis/forms/forms_nodes.py:BaseNodeForm.restrict_choices_to_editor`), keeping what the node already has. For a deactivated owner, object checks (`has_perm`, `get_for_user`) always fail while guardian's queryset
  filters still pass, so the analysis keeps showing but can't take new inputs: someone with write access takes it over
  (`analysis/models/models_analysis.py:Analysis.change_owner`, from Analysis Settings or the user admin's lab head
  action), then the nodes reload as the new owner (#2325).
Gotchas:
- A filter over an annotation column the version doesn't populate (`VariantAnnotationVersion.visible_columns` - T2T has
  no dbNSFP, COSMIC count or conservation scores, #2787) matches nothing rather than everything. The editor doesn't
  offer it, except while the node has a value for it (copied from another build), so it can be cleared
  (`analysis/models/nodes/filters/damage_node.py:DamageNode.shows_filter`); the node skips that value and says so in
  `get_warnings` (`analysis/models/nodes/filters/damage_node.py:DamageNode._filter_column_applied`).
- Walk ancestors / descendants / roots with `analysis/models/nodes/analysis_node.py:AnalysisDag` (one edge query, pks),
  not recursive `parents()` calls. `parents()` returns base `AnalysisNode` rows, which never `==` a subclass instance -
  compare by pk (#2060). `AnalysisEdge.save()` rejects an edge that would make a cycle.
- Several subqueries combine as `pk = ANY(ARRAY(<a> UNION <b>))`
  (`analysis/models/nodes/node_query_mixin.py:querysets_to_pk_any_array_q`), never an OR of `pk IN (subquery)` - Postgres
  can't index an OR of IN-subqueries and walks all of snpdb_variant (#1894). Plain `pk IN (<union>)` fixes count() but
  the planner misestimates the union and sorted grid pages get slower.
- A negated filter on an annotation column - `~Q(variantannotation__symbol__in=...)`, or `~Exists` correlated on it -
  becomes a per-row subquery, and the planner scans the whole annotation partition before joining the sample (#2600:
  116 s vs 0.3 s). Write it as `~Q(In(F("variantannotation__symbol"), subquery))`, a hashed `NOT IN` on the joined row
  (`annotation/effect_filters.py:gene_constraint_q`).
- Never call `node.save()` inside a celery task — use `analysis/models/nodes/analysis_node.py:AnalysisNode.update`, a
  conditional UPDATE on (pk, version) that raises `analysis/exceptions.py:NodeOutOfDateException` if the user bumped the
  node meanwhile; `update_node_task` treats that as "exit quietly, a newer version is coming".
- `analysis/models/nodes/node_utils.py:cancel_node_tasks` is the one place a running load is stopped (revoke + abort the
  celery task, `pg_cancel_backend` its query, then wait for the backends to go idle): the node's cancel button, deleting
  the analysis (`analysis/signals/signal_handlers.py:analysis_pre_delete` - it is registered from `analysis/apps.py`
  rather than beside `pre_delete_analysis`, since models_analysis is imported by the module NodeTask lives in) and
  `analysis/tasks/node_update_tasks.py:delete_analysis_old_node_versions`, which cancels before dropping the old
  versions' NodeCache partitions rather than deadlocking with the load reading them (SACGF/variantgrid_com#2).
- A cancelled query reaches the task as `OperationalError` with a `psycopg.errors.QueryCanceled` cause
  (`analysis/tasks/node_update_tasks.py:query_was_cancelled`) and means exit, never back off - the transient-error
  branch would re-queue the load that was just cancelled.
- `AnalysisNode.save` locks the Analysis row first (`select_for_update`) so concurrent subtree cascades take NodeVersion
  locks in one order; copy `analysis/signals/source_data_invalidation.py:_bump_nodes` or
  `analysis/models/nodes/node_utils.py:reload_analysis_nodes` when writing a new bulk bump. Under that lock a bump counts on
  from the stored version, not the one the request loaded (`AnalysisNode.bump_version`). An edit that doesn't bump (move,
  name/notes) saves with `update_fields`: a whole-row save writes back the status and count read at request start over
  the worker's load result (#2444).
- The Q-object cache is on by default (`ANALYSIS_NODE_CACHE_Q`) and keyed only on NodeVersion pk. A test that changes a
  node and expects a different queryset without saving needs `@override_settings(ANALYSIS_NODE_CACHE_Q=False)`.
- A small node answers `get_arg_q_dict` with `Q(pk__in=[...])` from `NodeVersion.variant_ids` (issue #546) - for its
  own grid and export as much as for the children composing it, and ahead of the Redis Q cache, which holds the real
  filter the load ran. A node with no stored pks falls back to its filter chain - a count mismatch
  between the two paths is a real bug.
- Anything that evaluates a node's Variant queryset runs under
  `analysis/models/nodes/node_query_mixin.py:node_query_planner_settings` (grid handler, export task, `update_node_task`,
  tag recounts, Venn cache). With the grid's columns selected the query joins 50+ relations, past Postgres's
  `join_collapse_limit` of 8, and the planner keeps the SQL's join order - whole variant table first, the node's
  selective filter last. It is per operation rather than server-wide because the extra planning time slows
  unrelated queries.
- `load_seconds` is one number - `NodeVersion.load_data["timings"]` is where to look when it's big: seconds per load
  phase (`load`, `live_data_sources`, `counts`, `variant_ids`, `load_data`), also logged as a warning past
  `settings.ANALYSIS_NODE_SLOW_LOAD_SECONDS` and printed by `manage.py profile_analysis_nodes` (#1838).
- The TagNode editor's tag pills are counted at render from `analysis_varianttag` alone
  (`analysis/models/nodes/filters/tag_node.py:TagNode.get_tag_counts`) - taggings in scope, not variants in the node's
  input. Counting them over the node's queryset would put a per-tag aggregate over `snpdb_variant` in every TagNode load.
- Tagging does not bump versions: `analysis/signals/signal_handlers.py:variant_tag_create` marks tag nodes dirty and
  `analysis/models/nodes/node_utils.py:update_analysis_tag_node_counts` recounts tag labels in place on the existing
  NodeVersion. It runs concurrently with loads and only computes the tag labels, so it merges into `load_data["counts"]`
  DB-side (`jsonb_set` + `||`) rather than writing the whole dict.
- Counts are sanity-checked at load (`analysis/models/nodes/analysis_node.py:AnalysisNode._raise_or_warn_count_mismatch`):
  any label count > total, or a single-parent node with more variants than its parent. A filter that fans out over a
  multi-valued join (transcript annotation, gene lists) must filter on a `pk__in` subquery - node querysets are never
  `distinct()`.
- A SampleNode threshold only filters when the sample's VCF carries that column
  (`analysis/models/nodes/sources/sample_node.py:SampleNode.get_applied_thresholds`) - PL<=0 against a fusion caller's
  VCF (AD, no PL) would empty the node while the cached stats still answer with its whole count, and the two disagreeing
  is what `_raise_or_warn_count_mismatch` raises on. Anything reading a threshold - query, cache check, method summary -
  goes through there.
- The Duo/Trio/Quad editors' zygosity table is built once per page from a stub node
  (`analysis/models/nodes/family_inheritance.py:FamilyInheritanceNodeMixin.get_zygosity_table_data`), so it cannot see a field's live
  value - anything that depends on one ships as a `{placeholder}` the editor's `updateZygosityTable()` substitutes
  (the mosaic thresholds, #1830). A member with no `other_filters_<member>` key renders a blank cell.
- Tag colours, sort order, 1-click tags and staleness in an analysis come from its own
  `Analysis.tag_config_collection` (copied from the creator's `UserSettings.tag_config`), so everyone opening it sees
  the same thing. Pass the analysis to `render_tag_styles_and_formatter` / `render_variant_tag_order` /
  `render_variant_quick_tags` / `render_node_count_styles` - with no analysis they fall back to the viewer's own.
- Changing `Analysis.VERSION_BUMP_FIELDS` (custom columns, default sort, tag config) must bump `Analysis.version`
  (`analysis/forms/forms.py:AnalysisForm`): node grids and editors are `cache_page`d under the analysis version in the
  URL (`analysis/views/views_node.py:node_view`).
  Anything else an editor shows from outside the node and analysis stays stale for that week, so data that can change
  under it comes from its own uncached request: gene lists through autocompletes, ACMG presets through
  `analysis/views/views_node.py:node_presets`.
- A worker that dies mid-LOADING perma-fails the node on the next sweep (`lease_ready_nodes`) on the assumption it OOM'd
  the box; only QUEUED nodes are re-leased, up to `analysis/tasks/node_update_tasks.py:MAX_NODE_ATTEMPTS`.
- A hidden (`visible=False`) node with errors is never dispatched: reload and `lease_ready_nodes` set it straight to its
  error status (`analysis/models/nodes/node_utils.py:get_hidden_error_node_statuses`), so a template's hidden branch
  stays in error until revealed (#2076). A hidden node that must load, like the analysis tags TagNode, needs no errors.
- Templates run by cloning the snapshot then setting AnalysisVariable-bound fields in toposort order
  (`analysis/models/models_analysis.py:AnalysisTemplateRun.populate_arguments`); a source node's editor gets the variable
  widget only when `analysis.template_type == TEMPLATE` (`analysis/views/nodes/node_view.py:NodeView.get_form`).
- Auto-launch is `analysis/auto_launch.py`. A group-level rule's analysis is keyed per sequencing run, but its SampleNode
  reads every sample the group has when it loads, so a specimen re-sequenced on a second run shows both runs' calls in the
  second run's analysis, and in the first run's once that is reloaded.
- A group level SampleNode keeps the samples it loaded with in `NodeVersion.load_data["source_samples"]`
  (`analysis/models/nodes/sources/sample_node.py:SampleNode._get_loaded_sample_ids`): a sample linked or a VCF re-sent
  later is only a warning until the node's version is bumped, so an analysis someone is working from doesn't change
  under them (#2929). Something that changes a node's warnings without bumping it rewrites the card's copy with
  `analysis/models/nodes/node_utils.py:update_node_warnings`.
- Cache keys are pks (`analysis/models/nodes/node_query_mixin.py` keys node Q dicts on `node_version.pk`), so cached
  entries survive a deploy. One whose pickled class was since renamed, moved or removed is a miss
  (`library/django_utils/redis_cache.py:UnpickleTolerantRedisCache`); a change that leaves old entries unpickling but
  wrong needs a `CACHE_VERSION` bump in `variantgrid/settings/components/default_settings.py`.
- A node mixin is listed before `AnalysisNode`, so a `def` on the mixin wins the MRO ahead of the node's
  implementation. State what the mixin only reads from the node as a class-level annotation
  (`get_filter_description: Callable[[], str]` on `analysis/models/nodes/family_inheritance.py:FamilyInheritanceNodeMixin`),
  and keep a `raise NotImplementedError()` body for what each subclass provides
  (`analysis/models/nodes/cohort_mixin.py:CohortMixin._get_cohort`) - a subclass is ahead of the mixin either way.
Tests:
- `analysis/tests/utils.py:AnalysisSetupMixin` gives `cls.analysis` + `cls.grch37` with a fake annotation version
  (`annotation/fake_data.py:get_fake_annotation_version`); samples/cohorts/trios/quads/pedigrees from
  `snpdb/fake_data.py:create_fake_cohort` and friends;
  `snpdb/tests/utils/vcf_testing_utils.py:slowly_create_test_variant` for a handful of real Variants.
- `analysis/tests/test_urls.py:Test` is the URLTestCase (every analysis/node URL incl. editors and grid exports, owner vs
  non-owner) — run it after touching urls.py, a view signature or an editor template. Celery is eager under URLTestCase,
  so `update_analysis` executes inline. `analysis/tests/test_scheduler.py` covers lease/backoff/reclaim.
- A test that creates a classification needs `@override_settings(CLINGEN_ALLELE_REGISTRY_LOGIN=None)` — autopopulate
  asks ClinGen for the variant and `snpdb/tests/utils/mock_clingen_api.py` raises on an HGVS it has no recorded response
  for, which surfaces as a 500 from the create POST rather than as a ClinGen error
  (`analysis/tests/test_classify_report.py`).
- `manage.py profile_analysis_nodes --analysis <id> --rerun --explain` times every node's queryset and dumps EXPLAIN plans
  (also `--sample/--trio/--cohort` synthetic runs) — run it before and after changing a Q.
Deep reference: __analysis_readme.md · claude/research/analysis.md · claude/maps/models.md#analysis
