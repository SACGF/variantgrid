"""
Tests for the DB-free parts of `manage.py vg` (library/vg): import resolution, test selection rules,
the AST parsers behind the tasks / signals / settings maps, Markdown rendering, module outlines, the
settings chain, doc citation checking, the inspect renderer, the health parsers and the deprecation report parsers.
"""
import ast
import tempfile
from pathlib import Path

from bs4 import BeautifulSoup
from django.test import SimpleTestCase

from library.vg import css, css_rendered, docs
from library.vg import inspect as inspect_pkg
from library.vg.deprecations import (
    deprecated_names_in_source,
    runtime_deprecations,
    static_deprecations,
)
from library.vg.health import UNDECLARED, _command_category, lint_health
from library.vg.import_graph import (
    ImportGraph,
    _add_parent_package_edges,
    folders_without_init,
    import_cycles,
    iter_import_statements,
    iter_module_load_imports,
    relative_base,
    resolve_from_import,
)
from library.vg.issue import (
    _ISSUE_CITATION_RE,
    DEFAULT_REPO,
    IssueRef,
    IssueWork,
    LinkedWork,
    parse_issue_ref,
    render_existing_work,
    render_issue,
)
from library.vg.maps import settings as settings_map
from library.vg.maps import signals as signals_map
from library.vg.maps import tasks as tasks_map
from library.vg.markdown import MapTable, render_markdown
from library.vg.outline import module_doc, outline, render_outline
from library.vg.page_js import FrameMapper, WritesRefused, build_report, check_box_allows_writes
from library.vg.repo import REPO_ROOT
from library.vg.settings_chain import (
    assignments,
    flattened_hostname,
    resolved_settings_module,
    settings_chain,
    trail,
)
from library.vg.test_selection import paths_as_changed, select_tests


def _graph(edges: dict[str, list[str]]) -> ImportGraph:
    graph = ImportGraph()
    for importer, imported in edges.items():
        for target in imported:
            graph.add_edge(importer, target)
    return graph


class ImportGraphTest(SimpleTestCase):

    def test_relative_import_base(self):
        self.assertEqual(relative_base("snpdb.models.models_variant", False, 1, "models_genome"), "snpdb.models.models_genome")
        self.assertEqual(relative_base("snpdb.models", True, 1, "models_genome"), "snpdb.models.models_genome")
        self.assertEqual(relative_base("snpdb.views.views", False, 2, "models"), "snpdb.models")

    def test_from_import_prefers_submodule_over_symbol(self):
        known = {"snpdb.models", "snpdb.models.models_variant"}
        self.assertEqual(resolve_from_import(known, "snpdb.models", "models_variant"), "snpdb.models.models_variant")
        self.assertEqual(resolve_from_import(known, "snpdb.models", "Variant"), "snpdb.models")
        self.assertIsNone(resolve_from_import(known, "django.db", "models"))

    def test_import_statements_found_inside_functions_and_try_blocks(self):
        tree = ast.parse("import a\ndef f():\n    from b import c\ntry:\n    import d\nexcept ImportError:\n    import e\n")
        names = sorted(getattr(n, "module", None) or n.names[0].name for n in iter_import_statements(tree))
        self.assertEqual(names, ["a", "b", "d", "e"])

    def test_module_load_imports_skip_function_bodies_and_type_checking(self):
        tree = ast.parse("import a\ndef f():\n    import b\nclass C:\n    import c\n"
                         "if TYPE_CHECKING:\n    import d\nelse:\n    import e\n")
        names = sorted(n.names[0].name for n in iter_module_load_imports(tree))
        self.assertEqual(names, ["a", "c", "e"])

    def test_import_cycles_ignore_tests_and_migrations(self):
        graph = _graph({
            "app.models": ["app.models.models_a"], "app.models.models_a": ["app.models"],  # aggregator cycle
            "app.views": ["app.tests.test_views"], "app.tests.test_views": ["app.views"],
            "app.forms": ["app.models"],
        })
        self.assertEqual(import_cycles(graph), [["app.models", "app.models.models_a"]])

    def test_import_cycles_follow_the_package_init_a_submodule_import_runs(self):
        edges = {
            "app.models": ["app.models.models_a"],  # re-exporting __init__
            "app.models.models_a": ["app.helper", "app.models.models_b"],
            "app.helper": ["app.models.models_b"],  # never names app.models, but importing it runs app.models first
        }
        graph = _graph(edges)
        graph.modules = {module: None for module in ["app.models", "app.models.models_a", "app.models.models_b", "app.helper"]}
        self.assertEqual(import_cycles(graph), [])
        _add_parent_package_edges(graph)
        self.assertEqual(import_cycles(graph), [["app.helper", "app.models", "app.models.models_a"]])
        # models_a's import of a sibling adds no edge to the package it is already inside
        self.assertNotIn("app.models", graph.imports["app.models.models_a"])

    def test_folders_without_init_includes_a_folder_holding_only_folders(self):
        """ management/ holds no .py itself, but without its __init__ import-linter reads nothing below it """
        self.assertEqual(folders_without_init(["app/__init__.py", "app/views/__init__.py", "app/views/views.py",
                                               "app/management/commands/__init__.py",
                                               "app/management/commands/load.py"]),
                         ["app/management"])

    def test_dependents_are_transitive(self):
        graph = _graph({"app.tests.test_x": ["app.views"], "app.views": ["app.models"], "other": ["app.views"]})
        self.assertEqual(graph.dependents("app.models"), {"app.views", "app.tests.test_x", "other"})


class TestSelectionTest(SimpleTestCase):
    GRAPH = _graph({
        "snpdb.tests.test_variant": ["snpdb.models.models_variant"],
        "analysis.tests.test_merge_node": ["analysis.models.nodes.filters.merge_node"],
        "analysis.models.nodes.filters.merge_node": ["snpdb.models.models_variant"],
        "snpdb.views.views_data": ["snpdb.models.models_variant"],
    })

    def _labels(self, changed):
        return select_tests(changed=changed, graph=self.GRAPH).labels

    def test_changed_module_selects_transitive_test_importers(self):
        self.assertEqual(self._labels(["snpdb/models/models_variant.py"]),
                         ["analysis.tests.test_merge_node", "snpdb.tests.test_variant"])

    def test_changed_test_module_selects_itself(self):
        self.assertEqual(self._labels(["snpdb/tests/test_variant.py"]), ["snpdb.tests.test_variant"])

    def test_template_and_static_select_the_owning_apps_url_test(self):
        self.assertEqual(self._labels(["analysis/templates/analysis/analysis.html"]), ["analysis.tests.test_urls"])
        self.assertEqual(self._labels(["variantgrid/static_files/default_static/js/analysis/x.js"]), ["analysis.tests.test_urls"])

    def test_migration_selects_whole_app_and_absorbs_module_labels(self):
        selection = select_tests(changed=["snpdb/migrations/0001_initial.py", "snpdb/tests/test_variant.py"], graph=self.GRAPH)
        self.assertEqual(selection.labels, ["snpdb.tests"])
        self.assertEqual(selection.reasons["snpdb.tests"], ["snpdb/migrations/0001_initial.py", "snpdb/tests/test_variant.py"])

    def test_docs_and_data_select_nothing(self):
        self.assertEqual(self._labels(["claude/plans/x.md", "snpdb/AGENTS.md", "requirements.txt"]), [])

    def test_web_module_selects_the_owning_apps_url_test_as_well_as_importers(self):
        self.assertEqual(self._labels(["snpdb/views/views_data.py"]), ["snpdb.tests.test_urls"])
        self.assertEqual(self._labels(["analysis/grid_export.py"]), ["analysis.tests.test_urls"])
        self.assertEqual(self._labels(["snpdb/models/models_genome.py"]), [])

    def test_template_tag_library_selects_url_tests_of_apps_whose_templates_load_it(self):
        labels = self._labels(["uicore/templatetags/ui_utils.py"])
        self.assertIn("snpdb.tests.test_urls", labels)
        self.assertIn("analysis.tests.test_urls", labels)

    def test_settings_change_selects_nothing_with_a_warning(self):
        selection = select_tests(changed=["variantgrid/settings/components/default_settings.py"], graph=self.GRAPH)
        self.assertEqual(selection.labels, [])
        self.assertEqual(len(selection.warnings), 1)
        self.assertIn("default_settings.py", selection.warnings[0])

    def test_paths_as_changed_makes_paths_repo_relative(self):
        self.assertEqual(paths_as_changed([str(REPO_ROOT / "snpdb" / "urls.py"), "snpdb/deleted_module.py"]),
                         ["snpdb/urls.py", "snpdb/deleted_module.py"])


class TasksMapTest(SimpleTestCase):

    def test_routes_resolve_queue_constants(self):
        routes = tasks_map.task_routes()
        self.assertEqual(routes["analysis.tasks.node_update_tasks.update_node_task"], "analysis_workers")

    def test_enqueue_targets_cover_delay_signature_and_task_classes(self):
        tree = ast.parse("a.delay(1)\nb.si(2)\nMyTask().apply_async()\nunrelated.filter()\nmod.c.s()\n")
        self.assertEqual(tasks_map.enqueue_targets(tree), {"a", "b", "MyTask", "c"})

    def test_decorator_queue(self):
        decorator = ast.parse("@celery.shared_task(queue='web_workers')\ndef f(): pass").body[0].decorator_list[0]
        self.assertEqual(tasks_map.decorator_queue(decorator), "web_workers")
        self.assertEqual(tasks_map.decorator_name(decorator), "shared_task")


class SignalsMapTest(SimpleTestCase):

    def test_receiver_decorator_signals_and_sender(self):
        decorator = ast.parse("@receiver([post_save, pre_delete], sender=Variant)\ndef f(): pass").body[0].decorator_list[0]
        self.assertEqual(signals_map.receiver_signal_names(decorator), ["post_save", "pre_delete"])
        self.assertEqual(signals_map.receiver_sender(decorator), "Variant")
        keyword_form = ast.parse("@receiver(signal=signals.my_signal)\ndef f(): pass").body[0].decorator_list[0]
        self.assertEqual(signals_map.receiver_signal_names(keyword_form), ["my_signal"])

    def test_signal_call_detection(self):
        self.assertTrue(signals_map.is_signal_call(ast.parse("x = django.dispatch.Signal()").body[0].value))
        self.assertFalse(signals_map.is_signal_call(ast.parse("x = Signal").body[0].value))


class SettingsMapTest(SimpleTestCase):

    def test_assigned_names_distinguish_reassignment_from_mutation(self):
        source = ("FOO = 1\nBAR['x'] = 2\nBAZ.update({'a': 1})\nQUX += [3]\nlower = 4\n_PRIVATE = 5\n"
                  "ANNOTATION[BUILD]['enabled'] = True\n")
        with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False) as f:
            f.write(source)
        names = settings_map.assigned_names(Path(f.name))
        self.assertEqual(names, [("FOO", False), ("BAR", True), ("BAZ", True), ("QUX", False), ("ANNOTATION", True)])


class MarkdownTest(SimpleTestCase):

    def test_pipes_and_newlines_are_escaped_in_cells(self):
        table = MapTable(title="T", columns=["A"], rows=[["a|b\nc"]])
        rendered = render_markdown("h", "intro", [table])
        self.assertIn("| a\\|b c |", rendered)
        self.assertIn("## T\n", rendered)

    def test_empty_table_renders_placeholder(self):
        rendered = render_markdown("h", "intro", [MapTable(title="Empty", columns=["A"])])
        self.assertIn("(none)", rendered)


class OutlineTest(SimpleTestCase):

    def test_outline_lists_classes_methods_and_first_doc_line(self):
        source = ('"""Module doc.\n\nMore."""\n\nclass Variant(models.Model):\n    """Variants represent alleles.\n\n    Long."""\n'
                  "    def save(self):\n        pass\n\n    def _q(self):\n        def inner():\n            pass\n\n"
                  "def helper():\n    return 1\n")
        with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False) as f:
            f.write(source)
        entries = outline(f.name)
        self.assertEqual([(e.kind, e.name, e.depth) for e in entries],
                         [("class", "Variant", 0), ("def", "save", 1), ("def", "_q", 1), ("def", "helper", 0)])
        self.assertEqual(entries[0].doc, "Variants represent alleles.")
        self.assertEqual(entries[0].bases, ["models.Model"])
        self.assertEqual(module_doc(f.name), "Module doc.")
        rendered = render_outline(f.name, entries, min_lines=3)
        self.assertNotIn(" def save", rendered)   # 2-line method hidden by min_lines
        self.assertIn("def helper", rendered)      # module level is never hidden


class HealthTest(SimpleTestCase):

    @staticmethod
    def _temp_file(text: str, suffix: str) -> Path:
        with tempfile.NamedTemporaryFile("w", suffix=suffix, delete=False) as f:
            f.write(text)
        return Path(f.name)

    def test_command_category(self):
        declared = 'class Command(BaseCommand):\n    help = "x"\n    category = "one-off"\n'
        undeclared = 'class Command(BaseCommand):\n    def handle(self):\n        category = "ops"\n'
        helper = 'def build():\n    category = "ops"\n'
        self.assertEqual(_command_category(self._temp_file(declared, ".py")), "one-off")
        self.assertEqual(_command_category(self._temp_file(undeclared, ".py")), UNDECLARED)
        self.assertIsNone(_command_category(self._temp_file(helper, ".py")))

    def test_lint_health_counts_messages_by_type(self):
        report = ("************* Module snpdb.models\n"
                  "snpdb/models.py:12:4: W0612: Unused variable 'x' (unused-variable)\n"
                  "snpdb/models.py:40:0: E1101: Instance has no member (no-member)\n"
                  "snpdb/models.py:41:0: W1514: Using open without encoding (unspecified-encoding)\n\n"
                  "Your code has been rated at 9.91/10 (previous run: 9.91/10, -0.00)\n")
        lint = lint_health(self._temp_file(report, ".txt"))
        self.assertEqual((lint.messages, lint.by_type, lint.score), (3, {"W": 2, "E": 1}, "9.91"))
        self.assertEqual(lint.errors, ["snpdb/models.py:40:0: E1101: Instance has no member (no-member)"])


class DeprecationsTest(SimpleTestCase):

    def test_deprecated_names_are_qualified_by_class(self):
        source = ('@deprecated("x")\ndef old(): pass\n'
                  '@typing_extensions.deprecated("x")\nclass Old:\n    pass\n'
                  'class Keeper:\n    @deprecated("x")\n    def stale(self): pass\n    def fresh(self): pass\n'
                  '@cache\ndef current(): pass\n')
        self.assertEqual(deprecated_names_in_source(source), {"old", "Old", "Keeper.stale"})

    def test_static_hit_is_ours_only_when_we_declared_the_symbol(self):
        def diagnostic(message, line=0):
            return {"rule": "reportDeprecated", "file": str(REPO_ROOT / "snpdb" / "x.py"), "message": message,
                    "range": {"start": {"line": line}}}

        pyright_json = {"generalDiagnostics": [
            diagnostic('The method "utcnow" in class "datetime" is deprecated\n  Use .now(UTC)', line=4),
            diagnostic('The method "stale" in class "Keeper" is deprecated\n  Use fresh'),
            diagnostic('The function "md5sum_str" is deprecated\n  Use sha256sum_str instead'),
            {"rule": "reportAttributeAccessIssue", "file": str(REPO_ROOT / "snpdb" / "x.py"), "message": "x",
             "range": {"start": {"line": 0}}},
        ]}
        hits = static_deprecations(pyright_json, ours={"md5sum_str", "Keeper.stale"})
        self.assertEqual([(h.symbol, h.ours) for h in hits],
                         [("datetime.utcnow", False), ("Keeper.stale", True), ("md5sum_str", True)])
        self.assertEqual((hits[0].path, hits[0].line, hits[0].reason), ("snpdb/x.py", 5, "Use .now(UTC)"))

    def test_runtime_warnings_split_repo_from_packages_and_skip_other_categories(self):
        package = REPO_ROOT / ".venv" / "lib" / "python3.12" / "site-packages" / "pkg" / "admin.py"
        stderr = (f"{REPO_ROOT}/genes/hgvs/__init__.py:8: DeprecationWarning: hgvs.parser is deprecated\n"
                  "  import hgvs.parser\n"
                  f"{REPO_ROOT}/genes/hgvs/__init__.py:8: DeprecationWarning: hgvs.parser is deprecated\n"
                  f"{package}:20: RemovedInDjango70Warning: list_select_related=True is deprecated\n"
                  f"{REPO_ROOT}/snpdb/x.py:3: UserWarning: not a deprecation\n")
        found = [(w.path, w.category, w.ours) for w in runtime_deprecations(stderr)]
        self.assertEqual(found, [("genes/hgvs/__init__.py", "DeprecationWarning", True),
                                 ("pkg/admin.py", "RemovedInDjango70Warning", False)])


class SettingsChainTest(SimpleTestCase):

    def test_flattened_hostname_matches_settings_init(self):
        self.assertEqual(flattened_hostname("vg-test2"), "vgtest2")
        self.assertEqual(flattened_hostname("Shariant.Prod.local"), "shariant")
        self.assertEqual(flattened_hostname("1box"), "s1box")

    def test_explicit_settings_module_wins_over_hostname(self):
        self.assertEqual(resolved_settings_module({"DJANGO_SETTINGS_MODULE": "variantgrid.settings.env.github_actions"}),
                         "variantgrid.settings.env.github_actions")

    def test_chain_is_post_order_of_star_imports(self):
        chain = [p.name for p in settings_chain("variantgrid.settings.env.github_actions")]
        self.assertEqual(chain[-1], "github_actions.py")
        self.assertIn("default_settings.py", chain)
        self.assertLess(chain.index("default_settings.py"), chain.index("github_actions.py"))
        self.assertEqual(len(chain), len(set(chain)))

    def test_assignments_inside_if_and_try_blocks_are_module_level(self):
        source = ("if UNIT_TEST:\n    BROKER = 'memory://'\nelse:\n    BROKER = get_secret('x')\n"
                  "try:\n    import thing\n    HAS_THING = True\nexcept ImportError:\n    HAS_THING = False\n"
                  "def f():\n    NOT_A_SETTING = 1\n")
        with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False) as f:
            f.write(source)
        names = [(name, a.lineno, a.mutated) for name, a in assignments(Path(f.name))]
        self.assertEqual(names, [("BROKER", 2, False), ("BROKER", 4, False), ("HAS_THING", 7, False), ("HAS_THING", 9, False)])

    def test_trail_orders_component_before_env_and_marks_mutation(self):
        found = trail("ANNOTATION", "variantgrid.settings.env.vgtest2")
        self.assertEqual(found[0].path.name, "annotation_settings.py")
        self.assertFalse(found[0].mutated)
        self.assertTrue(all(a.mutated for a in found if a.path.name == "vgtest2.py"))


class DocsCheckTest(SimpleTestCase):
    """ `vg docs check`: what counts as a citation and how one resolves (library/vg/docs.py) """

    def _doc(self, text: str, directory=None) -> Path:
        directory = directory or REPO_ROOT / "claude"
        with tempfile.NamedTemporaryFile("w", suffix=".md", dir=directory, delete=False) as f:
            f.write(text)
        self.addCleanup(Path(f.name).unlink)
        return Path(f.name)

    def test_backticked_paths_and_symbols_are_citations_but_commands_and_urls_are_not(self):
        # Cite committed files only: claude/maps/ is generated, so a maps citation resolves here but not on a fresh checkout
        doc = self._doc("See `snpdb/models/models_variant.py:Variant.get_contigs_q`, `library/vg/repo.py`, "
                        "`claude/domain.md#genome-and-variants-snpdb`, `vg page /variantopedia/dashboard`, "
                        "`settings.UNIT_TEST`, `org/lab`, `.scss` and [ops](guides/operations.md#scale).\n"
                        "```\nsnpdb/does_not_exist.py\n```\n")
        citations = docs.citations_in(doc)
        self.assertEqual([c.text for c in citations],
                         ["snpdb/models/models_variant.py:Variant.get_contigs_q", "library/vg/repo.py",
                          "claude/domain.md#genome-and-variants-snpdb", "guides/operations.md#scale"])
        self.assertEqual([docs.check_citation(c) for c in citations], [None] * 4)

    def test_bare_module_symbol_and_relative_path_resolve_against_the_doc_directory(self):
        doc = self._doc("Uses models/models_variant.py:Variant.REFERENCE_ALT and `vg/docs.py:check_docs`.",
                        directory=REPO_ROOT / "snpdb")
        citations = docs.citations_in(doc)
        self.assertEqual([c.symbol for c in citations], ["check_docs", "Variant.REFERENCE_ALT"])
        self.assertEqual(docs.check_citation(citations[1]), None)          # relative to snpdb/
        self.assertEqual(docs.check_citation(citations[0]), "no such file")  # library/vg is not under snpdb/

    def test_dead_file_symbol_member_and_anchor_are_reported(self):
        doc = self._doc("`snpdb/models/nope.py`, `library/vg/repo.py:no_such_function`, "
                        "`library/vg/outline.py:OutlineEntry.no_member`, `claude/domain.md#no-such-heading`")
        reasons = [docs.check_citation(c) for c in docs.citations_in(doc)]
        self.assertEqual(reasons[0], "no such file")
        self.assertEqual(reasons[1], "no top-level `no_such_function`")
        self.assertEqual(reasons[2], "`OutlineEntry` has no member `no_member` defined in this module")
        self.assertIn("no heading or anchor", reasons[3])

    def test_bare_filename_resolves_anywhere_in_the_repo(self):
        doc = self._doc("`default_settings.py` and `not_a_real_file_anywhere.py`")
        reasons = [docs.check_citation(c) for c in docs.citations_in(doc)]
        self.assertEqual(reasons, [None, "no such file"])

    def test_build_output_resolves_without_existing(self):
        """ CI has no collectstatic output or lint report, so these must not depend on the working tree """
        doc = self._doc("`variantgrid/sitestatic/static/js/never_built.js`, `lint.txt`, `variantgrid/nope/x.js`")
        reasons = [docs.check_citation(c) for c in docs.citations_in(doc)]
        self.assertEqual(reasons, [None, None, "no such file"])

    def test_only_live_plans_are_read(self):
        live = self._doc("Status: in progress\n`nope/missing.py`", directory=REPO_ROOT / "claude" / "plans")
        landed = self._doc("Status: landed abc123\n`nope/missing.py`", directory=REPO_ROOT / "claude" / "plans")
        report = docs.check_docs([live, landed])
        self.assertEqual([d.citation.path for d in report.plan_dead], ["nope/missing.py"])
        self.assertEqual(list(report.unchecked_plans.values()), ["landed abc123"])
        self.assertEqual(len(docs.check_docs([live, landed], all_plans=True).plan_dead), 2)

    def test_a_dead_citation_in_a_plan_is_reported_but_never_fatal(self):
        plan = self._doc("Status: draft\n`nope/missing.py`", directory=REPO_ROOT / "claude" / "plans")
        report = docs.check_docs([plan])
        self.assertEqual(report.dead, [])
        self.assertTrue(report.ok)
        self.assertEqual([d.citation.path for d in report.plan_dead], ["nope/missing.py"])

    def test_citing_a_deleted_plan_is_counted_not_dead_wherever_it_is_cited(self):
        """ A landed plan is deleted and git history is its record, so deleting one must not mean
            editing every doc that mentioned it """
        plan = self._doc("Status: draft\n`claude/plans/999_gone_plan.md`", directory=REPO_ROOT / "claude" / "plans")
        research = self._doc("`claude/plans/999_gone_plan.md`", directory=REPO_ROOT / "claude" / "research")
        for doc in (plan, research):
            report = docs.check_docs([doc])
            self.assertEqual(report.dead, [])
            self.assertEqual(report.plan_dead, [])
            self.assertEqual(report.deleted_plan_citations, 1)
            self.assertTrue(report.ok)


class InspectRenderTest(SimpleTestCase):
    """ The shared `vg inspect` renderer and list cap (library/vg/inspect/__init__.py) """

    def test_capped_list_carries_truncated_count(self):
        result = inspect_pkg.capped(list(range(15)), lambda x: x, cap=10)
        self.assertEqual((result["count"], len(result["items"]), result["truncated"]), (15, 10, 5))
        self.assertNotIn("truncated", inspect_pkg.capped([1, 2], lambda x: x))

    def test_render_shows_refs_inline_and_truncation_in_the_heading(self):
        data = {"kind": "variant", "id": 1, "variant": "1:965125 G>C", "svlen": None,
                "allele": {"kind": "allele", "id": 9, "label": "Allele 9"},
                "annotation": {"GRCh38": {"vav": 8, "gene": "KLHL17", "gnomad_af": 0.257811}},
                "samples": {"count": 12, "items": [{"kind": "sample", "id": 4, "label": "s4", "zygosity": "E"}], "truncated": 11}}
        rendered = inspect_pkg.render_inspection(data)
        self.assertNotIn("kind: variant", rendered)
        self.assertIn("svlen: -", rendered)
        self.assertIn("allele: allele 9  Allele 9", rendered)
        self.assertIn("gnomad_af=0.2578", rendered)
        self.assertIn("samples (12)  showing 1, 11 more", rendered)
        self.assertIn("  - sample 4  s4, zygosity=E", rendered)

    def test_unknown_kind_is_a_lookup_error(self):
        with self.assertRaises(LookupError):
            inspect_pkg.inspect("planet", "1")


class CssUnusedTest(SimpleTestCase):
    """ `vg css unused`: which selectors a stylesheet declares and what counts as naming one (library/vg/css.py) """

    def test_selectors_come_from_rule_openers_and_continuations_not_values_or_comments(self):
        with tempfile.NamedTemporaryFile("w", suffix=".scss", dir=REPO_ROOT / "library", delete=False) as f:
            f.write("""
                // .commented-out { }
                /* .block-commented,
                   .still-commented { } */
                .card, #main > .body,
                .continued { color: #fff; background: url(x.png); }
                table.grid { .cell { &:hover { .inner-hover { } } } }
                $var: .not-a-selector;
                @media (max-width: 600px) { .narrow { } }
            """)
        self.addCleanup(Path(f.name).unlink)
        found = css.selectors_in(Path(f.name))
        self.assertEqual(sorted(name for _, name in found), ["body", "card", "cell", "continued", "grid", "inner-hover", "main", "narrow"])
        self.assertEqual(found[("class", "continued")].locations[0][1], 6)

    def test_whole_token_match_dynamic_prefix_and_library_owned(self):
        self.assertEqual(css.classify("cs-r", {"cs-report"}), "unused")  # a substring of cs-report is not a mention
        tokens = {"cs-", "crit-strength-", "used", "flag-classification_"}
        self.assertEqual(css.classify("used", tokens), "used")
        self.assertEqual(css.classify("cs-vus_a", tokens), "dynamic")
        self.assertEqual(css.classify("crit-strength-3", tokens), "dynamic")
        self.assertEqual(css.classify("flag-classification_withdrawn", tokens), "dynamic")
        self.assertEqual(css.classify("errorlist", tokens), "library")
        self.assertEqual(css.classify("hiseq-2000", tokens), "library")  # SequencerModel.css_class, from data
        self.assertEqual(css.classify("gone", tokens), "unused")

    def test_tokens_include_the_stem_of_a_built_up_name(self):
        with tempfile.NamedTemporaryFile("w", suffix=".html", dir=REPO_ROOT / "library", delete=False) as f:
            f.write('<span class="cs-{{ status }} crit-strength-${n} {{ "share-level-" + level }}">')
        self.addCleanup(Path(f.name).unlink)
        tokens = css.source_tokens([Path(f.name)])
        self.assertTrue({"cs-", "crit-strength-", "share-level-"} <= tokens)

    def test_rendered_crawl_follows_only_local_paths(self):
        soup = BeautifulSoup("""
            <a href="/snpdb/view_sample/3?tab=vcf#x">local</a>
            <a href="http://localhost/genes/view_gene/1">same host</a>
            <div data-url="/analysis/1/node_doc/2/"></div>
            <a href="https://gnomad.broadinstitute.org/variant/1">external</a>
            <a href="#top">anchor</a> <a href="mailto:x@y">mail</a> <a href="relative/page">relative</a>
        """, "html.parser")
        self.assertEqual(css_rendered._links(soup),  # pylint: disable=protected-access
                         ["/snpdb/view_sample/3", "/genes/view_gene/1", "/analysis/1/node_doc/2/"])


class PageJsTest(SimpleTestCase):
    DOCUMENT = "<html>\n<script>\n    const hasMaxEntScan = names.some(name => data[name] != null);\n});\n</script>"
    URL = "http://localhost:4321/variantopedia/view_variant/1"

    class _TemplateLines:
        def find(self, line):
            return "variantopedia/templates/variant_details.html:211" if "hasMaxEntScan" in line else None

    def test_frames_map_to_template_page_line_or_static_source(self):
        mapper = FrameMapper(self.URL, self.DOCUMENT, self._TemplateLines())
        stack = (f"TypeError: x\n    at transcriptFunc ({self.URL}:3:100)\n    at {self.URL}:4:1\n"
                 "    at e (http://localhost:4321/static/js/global.0123456789ab.js:12:5)")
        self.assertEqual(mapper.stack(stack), [
            "at transcriptFunc (variantopedia/templates/variant_details.html:211)",
            "at page line 4: });",
            "at e (/static/js/global.js:12)",
        ])

    def test_console_lines_are_zero_based_and_repeats_counted(self):
        warning = {"type": "warning", "text": "slow", "url": self.URL, "lineNumber": 2, "columnNumber": 0}
        data = {"url": self.URL, "status": 200, "document": self.DOCUMENT, "errors": [], "click_failures": [],
                "console": [warning, warning], "requests": []}
        report = build_report(data, [])
        self.assertEqual(report.console, ["warning: slow  [page line 3: const hasMaxEntScan = names.some(name => data[name] != null);] (x2)"])

    def test_writes_allowed_only_on_developer_and_test_boxes(self):
        check_box_allows_writes("variantgrid.settings.env_developers.anybox")
        check_box_allows_writes("variantgrid.settings.env.vgtest2")
        for module in ["variantgrid.settings.env.vgaws", "variantgrid.settings.env.shariant",
                       "variantgrid.settings.env.newhost (missing - settings would fail to load)"]:
            with self.assertRaises(WritesRefused, msg=module):
                check_box_allows_writes(module)


class IssueTest(SimpleTestCase):
    """ vg issue without gh: reference parsing and what the private-repo rule withholds """

    def test_parse_issue_ref_forms(self):
        for text in ("2317", "#2317", "https://github.com/SACGF/variantgrid/issues/2317#issuecomment-6455689234",
                     "https://github.com/SACGF/variantgrid/pull/2317", "repos/SACGF/variantgrid/issues/2317/comments"):
            self.assertEqual(parse_issue_ref(text), IssueRef(DEFAULT_REPO, 2317), text)
        self.assertEqual(parse_issue_ref("SACGF/variantgrid_private#12"), IssueRef("SACGF/variantgrid_private", 12))
        self.assertEqual(parse_issue_ref("12", default_repo="SACGF/other"), IssueRef("SACGF/other", 12))
        with self.assertRaises(ValueError):
            parse_issue_ref("2317_preferred_hgvs_none")

    def test_existing_work_lists_prs_branches_plans_and_commits(self):
        work = IssueWork(ref=IssueRef(DEFAULT_REPO, 2317), title="t", state="open", author="a", created="2026-10-17",
                         labels=[], body="", is_pull_request=False,
                         linked=[LinkedWork(kind="pr", repo=DEFAULT_REPO, number=2373, state="open",
                                            title="never return None", branch="2317_preferred_hgvs_none"),
                                 LinkedWork(kind="issue", repo="SACGF/variantgrid_private", number=9, state="closed")],
                         branches=["origin/2317_preferred_hgvs_none"], plans=["claude/plans/2317_x_plan.md"],
                         commits=["abc1234 Something #2317"])
        self.assertEqual(render_existing_work(work), [
            "PR #2373 open (2317_preferred_hgvs_none) never return None",
            "issue SACGF/variantgrid_private#9 closed",
            "branch origin/2317_preferred_hgvs_none",
            "plan claude/plans/2317_x_plan.md",
            "commits on master citing it:",
            "  abc1234 Something #2317",
        ])

    def test_no_existing_work_says_so_and_lists_unreferenced_prs(self):
        work = IssueWork(ref=IssueRef(DEFAULT_REPO, 1), title="t", state="open", author="a", created="",
                         labels=[], body="", is_pull_request=False,
                         unreferenced_prs=[LinkedWork(kind="pr", repo=DEFAULT_REPO, number=2470, state="open",
                                                      title="OIDC login", branch="oidc_user_lookup_by_sub")])
        self.assertFalse(work.has_existing_work)
        self.assertEqual(len(render_existing_work(work)), 1)
        self.assertIn("check by hand:\n  PR #2470 open (oidc_user_lookup_by_sub) OIDC login", render_issue(work))

    def test_issue_citation_forms_a_pr_body_can_use(self):
        for text in ("Fixes #12", "For SACGF/variantgrid_private#3932.", "https://github.com/SACGF/variantgrid/issues/5"):
            self.assertTrue(_ISSUE_CITATION_RE.search(text), text)
        for text in ("branch 2317_preferred_hgvs_none", "a/b path", "/usr/bin#1"):
            self.assertFalse(_ISSUE_CITATION_RE.search(text), text)

    def test_private_repo_render_warns_titles_are_withheld(self):
        work = IssueWork(ref=IssueRef("SACGF/variantgrid_private", 12), title="t", state="open", author="a",
                         created="", labels=[], body="b", is_pull_request=False)
        self.assertIn("Private repo", render_issue(work))
        self.assertNotIn("Private repo", render_issue(IssueWork(ref=IssueRef(DEFAULT_REPO, 1), title="t",
                                                                state="open", author="a", created="", labels=[],
                                                                body="b", is_pull_request=False)))
