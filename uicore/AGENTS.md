# uicore — agent notes
Owns: template tags (labelled/modal/tabs/menus/help), js_tags JSON-for-JS filters, ValidatedJson, AJAX form embedding
  (LazyRender), "other" choice widgets, crispy FormHelper builders, page frame (uicore/page/base.html and the
  per-user parts in uicore/page_frame.py). No models; one url, `page_frame` (uicore/urls.py).
Start with: templatetags/ui_utils.py (labelled, modal, preview, if_user_can_edit, embed), templatetags/js_tags.py
  (jsonify, format_value, timestamp, code_json), templatetags/ui_tabs_builder.py (ui_register_tab, ui_render_tabs),
  views/ajax_form_view.py (LazyRender, AjaxFormView), json/validated_json.py (ValidatedJson, JsonMessages),
  variantgrid/static_files/default_static/js/global.js (the DOM processor registry that wires behaviour to markup).
Patterns here:
- No new select2 or chosen widgets: both are being retired (#1497, #2009). A new dropdown is a native `<select>`
  (or `autocomplete_light` where the page already uses it), and a page you touch keeps the widget it has unless
  the change is to remove it.
- An `autocomplete_light` widget reads its `forward` config from inside the select's own `<form>`
  (`yl.getForwards`), so one rendered without a form - a field dropped bare into a modal - silently forwards
  nothing, not even the genome build. Wrap it in a form (`classification/templates/classification/classification.html`, `#sample-change-form`).
- Behaviour is attached to markup, not called: `registerDomProcessor(selector, func)` adds a processor that runs on
  document ready and again for every node the MutationObserver sees added
  (variantgrid/static_files/default_static/js/global.js:processDomNode). Render the attribute/class
  (`table[data-datatable-url]`, `.format-json`, `[data-preview-db]`, `[data-toggle="ajax-modal"]`, `[data-replace]`,
  `input[type=checkbox][data-cookie]`) and it works in a page, an AJAX tab and a modal alike. Generic behaviours
  register in global.js; a feature's register from its own file (`[data-citation-id]` in citations.js,
  `[data-preview-db]` in vc_form.js), which must load before `globalSetup()` runs on ready - registration order
  is the order processors run.
- Put Python values into a `<script>` with `{{ value|jsonify }}` (uicore/templatetags/js_tags.py:jsonify_for_js) -
  it escapes `<`, `>` and `&` and marks safe (no quotes or backticks around it); `{{ value|js_symbol }}` for identifiers. Never build JS literals with `{{ }}`.
- Label/value rows are `{% labelled label="..." %}...{% endlabelled %}` (uicore/templatetags/ui_utils.py:LabelledValueTag),
  which takes hint, help, admin_only, show_if - use it rather than a hand-built Bootstrap row. New block tags parse
  kwargs with uicore/templatetags/ui_utils.py:parse_tag.
- Tabs: `{% ui_register_tab tab_set="x" label="..." url="view_name" param=obj.pk %}` then `{% ui_render_tabs tab_set="x" %}`
  (uicore/templatetags/ui_tabs_builder.py:ui_register_tab) loads the view by AJAX on first click; `url_check=True`
  hides the tab when the URL is unregistered on this deployment; `{% ui_register_tab_embedded %}` inlines content.
- Menus are data: variantgrid/menus.py:MENUS (the registry `settings.MENUS` names; uicore/menus.py is the
  mechanism). A new page gets its top-bar highlight and side bar by adding its url
  name there (a new item, an item's `pages` if it is that item's detail page, else the menu's `pages`) - templates
  never pick a menu; a url name in no menu renders with no side bar.
- Nothing in a page body depends on the user: menus, username, inbox, site and Django messages arrive as JSON from
  uicore/views/page_frame_view.py:page_frame after the page loads (uicore/page_frame.py:PageFrame, filled by
  `loadPageFrame` in global.js). Something new that varies per user goes there or into an AJAX fragment.
- Deployment-visible URLs come from variantgrid/perm_path.py:get_visible_url_names - menus
  (uicore/menus.py:MenuItem) and snpdb/grids.py:url_if_visible check it; guard any link to a view
  a site unregisters (patients on Shariant) the same way. Only names passed through `variantgrid/perm_path.py:path`
  are enforced - a DRF router's patterns must go through `variantgrid/perm_path.py:router_urls` or the register
  does not apply to them.
- A link to an object with its own permissions, on a page more people can open than the object, is
  `{% link_if_can_view obj %}` (uicore/templatetags/ui_utils.py:link_if_can_view): just the name for a user who
  can't open it (`text=` shows something other than the name). Where the name is itself private (a patient, a sample),
  filter it out in the view instead.
- An object viewed inline, as a card, or edited in a modal is one template rendered through
  uicore/views/ajax_form_view.py:LazyRender - `{% embed lazy_render %}` in the page (uicore/templatetags/ui_utils.py:_embed),
  `.render(request, saved=True)` from the POST view; its wrappers (`embed-wrapper`, `data-replace`,
  `auto-close-modal`) are what global.js swaps.
- Hover cards: implement library/preview_request.py:PreviewModelMixin on the model (preview_icon, preview_with) and
  render `{% preview obj %}` / `{% preview_icon obj %}`; other apps add rows with
  `@receiver(preview_extra_signal, sender=Model)` (library/preview_request.py:preview_extra_signal). Text mentions
  (PMID:, OMIM:) answer library/preview_request.py:preview_request_signal, served by
  library/preview_request.py:preview_view (url name `preview_data`, registered in snpdb/urls.py).
- ValidatedJson carries messages beside data: build with uicore/json/validated_json.py:JsonMessages.error/warning,
  read `all_messages`/`has_errors` (uicore/json/validated_json.py:ValidatedJson). `to_json()`/`pure_json()` drop
  the messages, `serialize()`/`deserialize()` keep them - store the serialized form, send the pure form.
Gotchas:
- Page JS on document ready runs before the page frame arrives - the menus, `#current-record-spot` and
  `window.CURRENT_USERNAME` are not there yet (variantgrid/static_files/default_static/js/global.js:applyPageFrame).
- `{% load %}` names matter: labelled/modal/preview/badge/boolean live in `ui_utils`;
  jsonify/format_value/timestamp/code_json/duration/get_item live in `js_tags` (uicore/templatetags/js_tags.py:format_value).
  The wrong library fails `uicore/tests/test_templates_compile.py`, which compiles every project template.
- The MutationObserver marks processed top-level nodes `data-p` and skips subtrees under `domIgnoreMutationsWithin`
  (third party widgets) and nodes matching a `registerDomIgnore` selector - a processor that never fires on injected
  HTML is usually inside one (variantgrid/static_files/default_static/js/global.js:processDomNode).
- Preview handlers run under send_robust: an exception becomes a report_message and the card shows nothing
  (library/preview_request.py:PreviewRequest.preview_data).
- `var()` does not work in an SVG presentation attribute (`fill="var(--x, none)"` is silently dropped) - the
  pedigree symbols in uicore/templates/uicore/tags/svg_icon_sprite.html theme themselves through `style="fill: var(...)"`
  instead, which is what lets a page fill in the affected members with `--pedigree-*-fill`.
- The sprite `<svg>` is `display: none`, so a symbol drawn through `clipPath`, `mask`, a gradient or anything else
  referenced by `url(#...)` is unreliable under `<use>` (Chrome drops the clip) - draw the shape directly
  (`file-icon-fusion` is two paths).
Tests: uicore/tests/test_menus.py covers the registry and the page frame endpoint, test_js_tags.py jsonify escaping,
  test_ui_tabs_builder.py embedded admin_only tabs. Tag logic is tested by rendering a `Template("{% load x %}...")` with a Context
  (variantgrid/tests/test_tips.py) or `render_to_string` of the template (analysis/tests/test_node_display.py);
  ValidatedJson in classification/tests/utils/test_json_utils.py. Pages are covered by URL tests:
  library/django_utils/unittest_utils.py:URLTestCase - `_test_urls` for pages, `_test_datatable_urls` for grid
  endpoints (hits the URL and `?dataTableDefinition=1`). No JS tests - check processors in a browser (`run` skill).
Deep reference: __uicore_readme.md · claude/research/uicore.md

## Verifying pages
Run `vg page <url> --queries` before and after a template or view change; a rising query count is an N+1.
`--user-reads` lists where a page reads the user - none, and it can be shared between users (`library/AGENTS.md`).
`--js-writes-to-database` checks a change to a page's JavaScript (inline or static): it loads the page in headless chromium and
reports uncaught errors and console warnings at the template or static file line they came from, plus failed
requests; `--click '#tab'` runs a tab's JS too. Pick a URL whose data reaches the changed code. **It writes to the
database and nothing is rolled back** - plain `vg page` rolls back, this does not: the page and the ajax it fires run
as `claude_agent` exactly as for a user. It counts as a write under the root `AGENTS.md` "This box": fine on a
developer box, ask first on a shared test one, and the command refuses to run anywhere else (production included).
It needs `scripts/browser/setup.sh` once per box and serves `/static/` from `STATIC_ROOT` and `/media/` from
`MEDIA_ROOT` as nginx does (run `collectstatic` after a static JS edit, and in a new worktree before the first run:
`collectstatic_js_reverse`, then `collectstatic`). A worktree's `MEDIA_ROOT` is its own empty `media_root`, so files the
deployment generated aren't there and their cached graphs are requested again. Celery tasks are queued but never run: a
graph it launches shows as generating, to users too, until `CACHED_GENERATED_FILE_STALLED_MINUTES` retries it.
For layout - what a CSS or template change actually looks like - `scripts/browser/README.md` has a headless
chromium harness (screenshots, element boxes, quirks-vs-standards diff, try-a-fix patches) that runs against a
working-tree `runserver` as `claude_agent`; read the PNGs it writes rather than guessing at a render.

## Grids
- One engine: subclass snpdb/views/datatable_view.py:DatatableConfig, set `self.rich_columns` (list of
  snpdb/views/datatable_view.py:RichColumn) in `__init__`, implement `get_initial_queryset`, and put per-request
  narrowing in `filter_queryset` reading `self.get_query_param(...)` (URL kwargs first, then GET/POST). Worked
  example with tests: snpdb/tests/test_datatable_server_csv.py:CohortCsvColumns.
- Always subscript the base: `class XColumns(DatatableConfig[X])`. The model behind pk links, delete permissions
  and the default CSV name is read off that declaration (`_declared_model`); a bare `DatatableConfig` falls back to
  building `get_initial_queryset()` for it, with a warning in the log (#1913).
- Wire it with `path('.../datatable', DatabaseTableView.as_view(column_class=XColumns), name='x_datatable')`
  (snpdb/views/datatable_view.py:DatabaseTableView). That one endpoint answers `?dataTableDefinition=1` (columns),
  the DataTables row requests, and `?dataTableCsv=1` (server CSV).
- The endpoint checks nothing beyond login, so the config (or its url) repeats the page's restriction: a
  superuser-only page's grid is wrapped in `require_superuser(DatabaseTableView.as_view(...))` (a url name disabled in
  `URLS_NAME_REGISTER` covers that name only, not the grid's), and an object id from the request goes through
  `get_for_user` / `check_can_view`. Filter rules on a field `filter_fields()` doesn't offer are dropped
  (snpdb/views/datatable_view.py:DatatableConfig.restrict_to_filter_fields).
- Mount it with markup only: `<table data-datatable-url="{% url 'x_datatable' %}" data-datatable-data="jsFunc"></table>`;
  the global.js processor builds a variantgrid/static_files/default_static/js/datatable_definition.js:DataTableDefinition
  from it. `data-datatable-data` names a JS function whose return object is merged into every request.
- RichColumn: `key` is a `.values()` path and the sort/search key; `name` is the JSON field (no dots); `renderer`
  is a server callable taking snpdb/views/datatable_view.py:CellData (list `extra_columns` it reads);
  `client_renderer` is the dotted name of a JS function, usually `TableFormat.*`
  (variantgrid/static_files/default_static/js/datatable_definition.js:TableFormat) or a function in
  datatables_client_renderers.js, called as `(data, type, row, ctx)`; `visible=False` sends data without a column;
  `detail=True` moves it to the expand row.
- Client renderers are looked up by name on `window` (`resolveFunctionName` in datatable_definition.js), never
  eval'd, and RichColumn raises on anything but a dotted name: a renderer's settings go in `client_renderer_kwargs`
  and arrive as `ctx.kwargs` (`RichColumn.choices_client_renderer` returns both, spread with `**`). A namespace
  declared with top-level `const` isn't on `window` by itself, so its file assigns it (`window.TableFormat = TableFormat`).
  Row expansion is the same: `expand_client_renderer` + `expand_client_renderer_kwargs`, called as `(rowData, ctx)`;
  `set_expand_ajax(view, ...)` (snpdb/views/datatable_view.py:DatatableConfig.set_expand_ajax) loads a view per row.
- Cells and labels go into the page as HTML, so they're escaped by default: a string cell with no `client_renderer` is
  escaped in snpdb/views/datatable_view.py:escape_cell (the CSV stays raw), and labels in `rich_column_json`. A server
  renderer or label that means HTML returns a `SafeString` (`format_html`, `render_to_string`, `mark_safe` on a constant).
  A client renderer gets the raw value, so it builds markup with jQuery `text:` or `escapeHtml`, never by concatenation.
- A renderer needing more than the row's values resolves it for the whole page in
  snpdb/views/datatable_view.py:DatatableConfig.pre_render (it gets the page's rows; the page's objects under
  `server_calculate_mode = DatatableConfigQuerySetMode.OBJECTS`), never a `.get()` per row - per-row write
  permission is `_writable_pks_for_page`, and snpdb/grids.py:AbstractAlleleLiftoverColumns.pre_render is an example.
- A row the user can view but not write shows an eye after its name: `view_primary_key` flags `read_only` on any
  Guardian model's link, and a grid with its own link renderer passes the link through
  snpdb/views/datatable_view.py:DatatableConfig.mark_read_only (`TableFormat.readOnlyIcon` draws it, #968).
- A User FK column is `self.user_column(fk, label=...)` (snpdb/views/datatable_view.py:DatatableConfig.user_column):
  it sorts/exports on the username, renders through `render_user` and its search matches the "First Last" the cell
  shows via `RichColumn.search_annotations` - expressions power_search annotates only while a search is in flight.
- Sorting: orderable needs a `key` or `sort_keys`; `default_sort=SortOrder.ASC` picks the initial order, else the
  first enabled column sorts (snpdb/views/datatable_view.py:DatatableConfig.initial_order); a pk tiebreaker is
  always appended (`_get_sort_tiebreaker` - override on grouped querysets); `null_order` places NULLs.
- Search box, CSV button, filter builder (`filter_builder` + `column_filter=FilterField(...)`), row expansion
  (`expand_client_renderer`) and per-user page length (`grid_name` -> snpdb/models/models_user_settings.py:UserGridConfig)
  are class flags; the definition JSON from snpdb/views/datatable_view.py:datatable_definition is all the client reads.
- CSV follows the config: `server_csv_download = True` streams `csv_columns()` over `iter_export_rows()`
  (snpdb/views/datatable_view.py:DatatableConfig.export_columns) with the grid's filters and ordering; set `csv_rendered=True`
  where the server renderer changes the value, `include_in_csv=False` on action columns; a keyless (renderer only) column needs
  `include_in_csv=True, csv_rendered=True`, and a hidden column with a key is exported. A `csv_rendered` renderer can rely
  on `pre_render`, called per batch of export rows. A column the grid shows as a label rather than its code exports the
  label from `csv_choices`, which `choices_client_renderer` and snpdb/grids.py:import_status_client_renderer pass - a
  new code-to-label client renderer gets a kwargs helper that does the same. Datetimes go out
  as dates, not the epoch seconds the JSON carries. A table whose rows are all in the page (no endpoint) downloads through
  `CsvExport` (variantgrid/static_files/default_static/js/csv_export.js), which writes cells as the server exports do.
- A page is 1 to `max_page_length` (100, `UserGridConfig.MAX_ROWS`) rows: a longer request, or `length=-1`, is a 400
  rather than a short page (snpdb/views/datatable_view.py:page_bounds) - every row is `server_csv_download`.
- COUNTs cost: `count_unfiltered = False` skips the unfiltered one; `known_count()` / `approximate_count_enabled`
  supply a stored or estimated total (snpdb/views/datatable_view.py:datatable_response).
- A page sorted or filtered across expensive joins sets `page_pks_first`: the OFFSET/LIMIT runs on a pk query and the
  columns are fetched for the page's pks only (`snpdb/views/datatable_view.py:DatatableConfig.paging`). The queryset
  must be one row per pk.
- The Variant cell's kind badge (`VariantGridFormat.variantKindBadge` in
  variantgrid/static_files/default_static/js/variantgrid_formats.js) is drawn from members already riding along
  hidden - `alt__seq` and `svlen` - so a new "what kind of row is this?" signal needs no extra column. Small
  variants deliberately get no badge. @see claude/domain.md **Variant kind**.
- A per-sample value with no packed CohortGenotype column (copy number - which FORMAT/INFO key means it is
  per VCF) is annotated out of the stored JSON, one alias per sample, by
  snpdb/grid_columns/grid_sample_columns.py:get_copy_number_annotation; the cell reads it like any other
  member and the server renderer rounds it so the CSV matches.
- Variant grids differ: snpdb/grids.py:AbstractVariantGrid builds `rich_columns` per user from the UserSettings
  CustomColumnsCollection via snpdb/grid_columns/custom_columns.py:get_variant_grid_columns (VariantGridColumn
  catalogue, composite cells, columns dropped when this build's annotation version never annotates them) plus
  snpdb/grids.py:get_standard_overrides for renderers. They use `ajax_type = 'GET'` + `cache_stable_params` for
  `@cache_page`, `table-layout: fixed` so every column needs a `width` (`default_column_width` fills in), sort the
  Variant column genomically (`_genomic_order_by`) and filter `variantallele` to the grid's build so shared contigs
  (MT) do not duplicate rows.
- A field with `choices` (any type, not just CharField) reaches the grid, the CSV and the column summary as its
  label - snpdb/grid_columns/custom_columns.py:_model_field_column_kwargs gives it a `select` column filter and the
  label renderer - so a client renderer for one keys by label, not by the stored value, and
  analysis/views/views_node.py:node_column_summary counts it rather than drawing a box plot.
- The analysis node grid skips DatabaseTableView and calls snpdb/views/datatable_view.py:datatable_response
  directly; grid tests do the same on a RequestFactory request (analysis/tests/test_grid_export.py:GridExportTestCase).
- Filter rules become Django lookups on the column key via library/django_utils/filter_rules.py:rules_to_q; they are
  applied once in `apply_filters` - repeating them in `get_initial_queryset` adds a second JOIN and multiplies rows.
