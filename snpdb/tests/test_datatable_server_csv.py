from django.contrib.auth.models import User
from django.core.exceptions import BadRequest, PermissionDenied
from django.db.models import QuerySet
from django.test import RequestFactory, TestCase

from snpdb.enums import ImportStatus
from snpdb.grids import import_status_client_renderer
from snpdb.models import Cohort, GenomeBuild, UserGridConfig
from snpdb.views.datatable_view import CellData, DatabaseTableView, DatatableConfig, RichColumn, SortOrder


class CohortCsvColumns(DatatableConfig[Cohort]):
    server_csv_download = True
    csv_name = "cohorts"

    def __init__(self, request):
        super().__init__(request)
        self.rich_columns = [
            RichColumn(key="id", label="ID", visible=False),
            RichColumn(key="name", label="Name", orderable=True, default_sort=SortOrder.ASC),
            RichColumn(key="import_status", label="Status", orderable=True),
            # An action column shares its key with the column it acts on, and has nothing to export
            RichColumn(key="id", name="delete", label="", renderer=self.render_delete),
        ]

    def get_initial_queryset(self) -> QuerySet[Cohort]:
        return Cohort.objects.all()

    def filter_queryset(self, qs: QuerySet[Cohort]) -> QuerySet[Cohort]:
        if name := self.get_query_param("name"):
            qs = qs.filter(name=name)
        return qs


class NoCsvColumns(CohortCsvColumns):
    server_csv_download = False


class CohortRenderedCsvColumns(DatatableConfig[Cohort]):
    """ What the user sees: a choice's label, and a server renderer that looks its value up per page """
    server_csv_download = True

    def __init__(self, request):
        super().__init__(request)
        self.rich_columns = [
            RichColumn(key="name", label="Name", orderable=True, default_sort=SortOrder.ASC),
            RichColumn(key="import_status", label="Status",
                       **RichColumn.choices_client_renderer(ImportStatus.choices)),
            RichColumn(key="id", name="upper_name", label="Upper Name", renderer=self.render_upper_name,
                       csv_rendered=True),
        ]

    def pre_render(self, qs, rows):
        super().pre_render(qs, rows)
        self._page_upper_names = {row["id"]: row["name"].upper() for row in rows}

    def render_upper_name(self, cell: CellData):
        return self._page_upper_names[cell.value]

    def get_initial_queryset(self) -> QuerySet[Cohort]:
        return Cohort.objects.all()


class CohortStatusIconCsvColumns(DatatableConfig[Cohort]):
    """ The grid draws the status as an icon titled with its label """
    server_csv_download = True

    def __init__(self, request):
        super().__init__(request)
        self.rich_columns = [
            RichColumn(key="name", label="Name", orderable=True, default_sort=SortOrder.ASC),
            RichColumn(key="import_status", label="Status", **import_status_client_renderer()),
        ]

    def get_initial_queryset(self) -> QuerySet[Cohort]:
        return Cohort.objects.all()


class DatatableServerCsvTests(TestCase):
    def setUp(self):
        self.user = User.objects.create(username='datatable_csv_user')
        genome_build = GenomeBuild.get_name_or_alias("GRCh38")
        for name in ["zebra", "alpha"]:
            Cohort.objects.create(name=name, user=self.user, genome_build=genome_build,
                                  import_status=ImportStatus.SUCCESS, vcf=None)

    def _view(self, column_class=CohortCsvColumns, **params) -> DatabaseTableView:
        request = RequestFactory().get("/fake/cohorts/", params)
        request.user = self.user
        view = DatabaseTableView(column_class=column_class)
        view.request = request
        view.config = column_class(request)
        return view

    def _csv_lines(self, **params) -> list[str]:
        response = self._view(**params).download_csv()
        return b"".join(response.streaming_content).decode().strip().splitlines()

    def test_csv_columns_deduplicated(self):
        # 'id' is both the hidden column and the delete column's key - one column, under its own label.
        # Excel reads a file starting with the letters ID as SYLK, so the header goes out quoted
        self.assertEqual(self._csv_lines()[0], '"ID","Name","Status"')

    def test_csv_applies_default_sort(self):
        self.assertEqual([line.split(",")[1] for line in self._csv_lines()[1:]], ["alpha", "zebra"])

    def test_csv_applies_filters(self):
        lines = self._csv_lines(name="zebra")
        self.assertEqual(len(lines), 2)
        self.assertEqual(lines[1].split(",")[1], "zebra")

    def test_definition_offers_download_url(self):
        definition = self._view().json_definition()
        self.assertIn("dataTableCsv=1", definition["downloadUrl"])

        self.assertNotIn("downloadUrl", self._view(column_class=NoCsvColumns).json_definition())

    def test_csv_writes_what_the_grid_shows(self):
        lines = self._csv_lines(column_class=CohortRenderedCsvColumns)
        self.assertEqual(lines, ["Name,Status,Upper Name", "alpha,success,ALPHA", "zebra,success,ZEBRA"])

    def test_csv_writes_status_icon_label(self):
        lines = self._csv_lines(column_class=CohortStatusIconCsvColumns)
        self.assertEqual(lines, ["Name,Status", "alpha,success", "zebra,success"])

    def test_csv_refused_where_not_enabled(self):
        with self.assertRaises(PermissionDenied):
            self._view(column_class=NoCsvColumns).download_csv()


class CohortDisplayOnlyColumns(CohortCsvColumns):
    def __init__(self, request):
        super().__init__(request)
        self.rich_columns.append(RichColumn(name="contents", client_renderer="TableFormat.text"))


class DatatableOrderingTests(TestCase):
    def setUp(self):
        self.user = User.objects.create(username='datatable_ordering_user')
        genome_build = GenomeBuild.get_name_or_alias("GRCh38")
        for name in ["zebra", "alpha"]:
            Cohort.objects.create(name=name, user=self.user, genome_build=genome_build,
                                  import_status=ImportStatus.SUCCESS, vcf=None)

    def _names(self, *order: tuple[str, str]) -> list[str]:
        params = {}
        for i, (column_name, direction) in enumerate(order):
            column_names = ["id", "name", "import_status", "delete", "contents"]
            params[f"order[{i}][column]"] = str(column_names.index(column_name))
            params[f"order[{i}][dir]"] = direction
        request = RequestFactory().get("/fake/cohorts/", params)
        request.user = self.user
        config = CohortDisplayOnlyColumns(request)
        qs = config.get_initial_queryset().filter(user=self.user)
        return list(config.ordering(qs).values_list("name", flat=True))

    def test_display_only_column_is_skipped(self):
        self.assertEqual(self._names(("contents", "desc")), ["alpha", "zebra"])  # the grid's default sort
        self.assertEqual(self._names(("contents", "asc"), ("name", "desc")), ["zebra", "alpha"])

    def test_column_not_offered_for_sorting_still_sorts(self):
        """ A table with no default_sort starts sorted on its first column, orderable or not """
        self.assertEqual(self._names(("id", "asc")), ["zebra", "alpha"])
        self.assertEqual(self._names(("id", "desc")), ["alpha", "zebra"])


class DatatablePagingTests(TestCase):
    """ A page longer than the grid serves is refused, not cut short - a short page reads as the end of the
        data, which is how client built CSVs came out truncated (#2812) """

    def setUp(self):
        self.user = User.objects.create(username='datatable_paging_user')

    def _paged(self, **params):
        request = RequestFactory().get("/fake/cohorts/", params)
        request.user = self.user
        config = CohortCsvColumns(request)
        return config.paging(config.get_initial_queryset())

    def test_page_within_limit(self):
        self.assertEqual(self._paged(start="0", length=str(UserGridConfig.MAX_ROWS)).query.high_mark,
                         UserGridConfig.MAX_ROWS)

    def test_page_outside_limit_refused(self):
        for length in [str(UserGridConfig.MAX_ROWS + 1), "2147483647", "-1", "0", "ten"]:
            with self.subTest(length=length), self.assertRaises(BadRequest):
                self._paged(length=length)

    def test_stored_rows_past_limit_not_offered(self):
        UserGridConfig.objects.create(user=self.user, grid_name="cohorts", rows=UserGridConfig.MAX_ROWS + 1)
        rows, selections = UserGridConfig.get_rows_and_selections(self.user, "cohorts")
        self.assertEqual(rows, UserGridConfig.DEFAULT_ROWS)
        self.assertLessEqual(max(selections), UserGridConfig.MAX_ROWS)
