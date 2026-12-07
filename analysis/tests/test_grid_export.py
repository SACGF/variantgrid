"""
Tests for the analysis node CSV/VCF export path (issue #1257).

Builds a small but real node export - a SampleNode over a cohort whose VCF has FT filters, with
variants spread over several contigs - and runs it through node_grid_get_export_iterator, the same
entry point the view and the Celery export tasks use.
"""
import csv
import json
import os
import tempfile
from dataclasses import dataclass
from datetime import UTC, datetime, timedelta, timezone
from unittest import mock
from urllib.parse import urlencode

from django.conf import settings
from django.contrib.auth.models import User
from django.core.management import call_command
from django.core.management.base import CommandError
from django.db import connection
from django.test import SimpleTestCase, TestCase, override_settings
from django.test.client import Client
from django.test.utils import CaptureQueriesContext
from django.urls.base import resolve, reverse

from analysis.analysis_templates import get_sample_analysis
from analysis.enums import AnalysisTemplateType, NodeStatus
from analysis.grid_export import (
    format_items_iterator,
    get_canonical_transcript_collection_filename_part,
    get_node_export_basename,
    node_grid_get_export_iterator,
)
from analysis.grids import ExportVariantGrid, VariantGrid
from analysis.models import Analysis, AnalysisTemplate, AnalysisVariable
from analysis.models.models_variant_tag import VariantTag
from analysis.models.nodes.sources.cohort_node import CohortNode
from analysis.models.nodes.sources.sample_node import SampleNode
from analysis.tasks.analysis_grid_export_tasks import (
    NODE_EXPORT_GENERATOR,
    export_node_to_downloadable_file,
    export_sample_to_downloadable_file,
    get_annotated_download_files_cgf,
    get_grid_downloadable_file_params_hash,
)
from annotation.fake_data import get_fake_annotation_version
from annotation.models import AnnotationVersion
from genes.models import CanonicalTranscriptCollection, GeneSymbol
from genes.tests.gene_fusion_test_utils import create_gene_fusion
from library.django_utils import FakeRequest
from library.django_utils.django_partition import temporary_db_table
from library.django_utils.grid_export import EXPORT_ROWS_PER_CHUNK, grid_export_csv
from library.django_utils.unittest_utils import prevent_request_warnings
from library.genomics.vcf_writer import percent_encode_info_value
from snpdb.enums import CohortGenotypeCollectionType, VCFInfoTypes
from snpdb.fake_data import create_fake_cohort
from snpdb.gene_level_variants import GENE_LEVEL_CONTIG_NAME
from snpdb.models import (
    CachedGeneratedFile,
    CohortGenotype,
    CustomColumn,
    CustomColumnsCollection,
    GenomeBuild,
    Tag,
    VariantGridColumn,
    VCFInfo,
)
from snpdb.models.models_cohort import CohortGenotypeCollection
from snpdb.tests.utils.vcf_testing_utils import slowly_create_test_variant
from upload.tso500.dragen_all_fusions_parser import FUSION_OBSERVATIONS_INFO

# (contig name, position) - deliberately out of both PK order and contig-name string order, so an
# export that leaks either shows up as a difference
VARIANT_COORDINATES = [
    ("3", 3000),
    ("1", 2000),
    ("10", 1000),
    ("1", 1000),
    ("2", 5000),
    ("10", 500),
]


class TestCsvChunking(SimpleTestCase):
    """ (A5) Rows are buffered into chunks rather than yielded one WSGI chunk at a time """

    def test_rows_are_buffered_into_chunks(self):
        csv_columns = [{"name": "id", "label": "id"}, {"name": "value", "label": "value"}]
        num_rows = EXPORT_ROWS_PER_CHUNK * 2 + 5
        items = ({"id": i, "value": f"row_{i}"} for i in range(num_rows))

        chunks = list(grid_export_csv(csv_columns, items))
        # header, 2 full chunks, then the remainder
        self.assertEqual(len(chunks), 4)
        lines = "".join(chunks).splitlines()
        self.assertEqual(len(lines), num_rows + 1)
        self.assertEqual(lines[-1], f"{num_rows - 1},row_{num_rows - 1}")


class GridExportTestCase(TestCase):
    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        cls.user = User.objects.get_or_create(username='testuser_1257_export')[0]
        cls.genome_build = GenomeBuild.get_name_or_alias("GRCh37")
        get_fake_annotation_version(cls.genome_build)

        cls.cohort = create_fake_cohort(cls.user, cls.genome_build)
        cls.vcf = cls.cohort.vcf
        # FT is only offered as a grid column when the VCF declares a sample filters field
        cls.vcf.sample_filters_field = "FT"
        cls.vcf.save()
        cls.sample = cls.cohort.cohortsample_set.get(sample__name='proband').sample

        cgc = CohortGenotypeCollection.objects.get(cohort=cls.cohort, cohort_version=cls.cohort.version,
                                                   collection_type=CohortGenotypeCollectionType.UNCOMMON)
        cls.variants = []
        for chrom, position in VARIANT_COORDINATES:
            variant = slowly_create_test_variant(chrom, position, "A", "T", cls.genome_build)
            cls.variants.append(variant)
            cls._add_genotype(cgc, variant)

        # One variant carries the missing sentinel in every numeric sample column, so exports can be
        # checked to render it as '.'
        cls.missing_variant = slowly_create_test_variant("2", 9000, "A", "T", cls.genome_build)
        cls._add_genotype(cgc, cls.missing_variant, read_depth=CohortGenotype.MISSING_NUMBER_VALUE)

        cls.analysis = Analysis(genome_build=cls.genome_build)
        cls.analysis.set_defaults_and_save(cls.user)

    @classmethod
    def _add_genotype(cls, cgc, variant, read_depth=40, sample_format=None, sample_info=None):
        """ Insert a CohortGenotype row into the collection's partition table (proband at index 0).
            sample_format: the FORMAT JSON the importer keeps, one dict per sample
            sample_info: the record's remaining INFO fields, as the importer stores them """
        with temporary_db_table(CohortGenotype, cgc.get_partition_table()):
            CohortGenotype.objects.create(
                collection=cgc, variant=variant,
                ref_count=0, het_count=1, hom_count=0, unk_count=0,
                filters="X",
                format=sample_format or [],
                info=sample_info or {},
                samples_zygosity="E..",
                samples_allele_depth=[20, 0, 0],
                samples_allele_frequency=[0.5, 0.0, 0.0],
                samples_read_depth=[read_depth, 0, 0],
                samples_genotype_quality=[30, 30, 30],
                samples_phred_likelihood=[0, 0, 0],
            )

    def _sample_node(self) -> SampleNode:
        node = SampleNode.objects.create(analysis=self.analysis, sample=self.sample)
        node.count = node.get_queryset().count()
        node.status = NodeStatus.READY
        node.save()
        return node

    def _request(self, position_less_than=None, rules=None) -> FakeRequest:
        request = FakeRequest(user=self.user)
        if position_less_than is not None:
            rules = [{"op": "lt", "field": "locus__position", "data": str(position_less_than)}]
        if rules:
            request.GET = {"filters": json.dumps({"groupOp": "AND", "rules": rules})}
        return request

    def _export_lines(self, node, export_type="csv", request=None) -> list[str]:
        if request is None:
            request = self._request()
        _filename, file_iterator = node_grid_get_export_iterator(request, node, export_type)
        return "".join(file_iterator).splitlines()

    def _export_csv(self, node, request=None) -> tuple[list[str], list[list[str]]]:
        """ (header, rows) of a CSV export """
        rows = list(csv.reader(self._export_lines(node, request=request)))
        return rows[0], rows[1:]


class TestExportPerRowQueries(GridExportTestCase):
    """ (A1) The VCF's filter code lookup is per-VCF, so it must not scale with the number of rows """

    def _export_and_count_filter_lookups(self, node, request) -> tuple[int, int]:
        with CaptureQueriesContext(connection) as queries:
            rows = self._export_lines(node, request=request)
        # get_code_lookup selects the VCF's filter rows - other snpdb_vcffilter queries (the node's own
        # filter settings, existence checks) join different tables
        lookups = [q["sql"] for q in queries.captured_queries
                   if 'FROM "snpdb_vcffilter"' in q["sql"] and "filter_code" in q["sql"]]
        return len(rows), len(lookups)

    def test_vcf_filter_lookup_is_not_per_row(self):
        node = self._sample_node()
        all_rows, all_lookups = self._export_and_count_filter_lookups(node, self._request())
        some_rows, some_lookups = self._export_and_count_filter_lookups(node, self._request(1500))

        self.assertEqual(all_rows, node.count + 1)  # header
        self.assertGreater(all_rows, some_rows)  # the two exports really do differ in row count
        self.assertEqual(all_lookups, some_lookups,
                         "VCFFilter code lookups should not scale with the number of exported rows")


class TestFormatItemsIterator(GridExportTestCase):
    """ (A2) format_items_iterator only summarises tags - the missing value substitution is done
        upstream by the sample columns' packed_data_replace """

    def test_tags_are_summarised_and_analysis_tags_applied(self):
        items = [
            {"id": 1, "tags_global": "foo:2024-03-01:|bar:2019-07-12:|foo:2019-07-12:", "tags": None},
            {"id": 2, "tags_global": None, "tags": None},
        ]
        formatted = list(format_items_iterator(iter(items), {2: "in_analysis"}))
        self.assertEqual(formatted[0]["tags_global"], "foo x 2, bar")
        self.assertIsNone(formatted[1]["tags_global"])
        self.assertIsNone(formatted[0]["tags"])
        self.assertEqual(formatted[1]["tags"], "in_analysis")

    def test_tags_fresh_counts_with_stale_cutoff(self):
        payload = "foo:2024-03-01:|foo:2019-07-12:|foo:2019-06-01:|bar:2019-01-01:|baz:2024-05-06:"
        items = [{"id": 1, "tags_global": payload, "tags": None}]
        stale_date = datetime(2020, 1, 1, tzinfo=UTC)
        formatted = list(format_items_iterator(iter(items), tag_stale_date=stale_date))
        # Multi-event tags show fresh of total; a single entirely-stale tag shows (0 fresh);
        # a single fresh tag stays as today
        self.assertEqual(formatted[0]["tags_global"], "foo x 3 (1 fresh), bar (0 fresh), baz")

    def test_resolved_tag_events_are_counted(self):
        """ A to-do a classification satisfied is done - the summary says how many of the events are """
        payload = "foo:2024-03-01:R|foo:2019-07-12:|bar:2019-01-01:R"
        items = [{"id": 1, "tags_global": payload, "tags": None}]
        formatted = list(format_items_iterator(iter(items)))
        self.assertEqual(formatted[0]["tags_global"], "foo x 2 (1 resolved), bar (1 resolved)")

    def test_a_tag_id_containing_a_colon_keeps_its_name(self):
        """ Tag ids are user supplied, so only the two trailing fields are separators """
        items = [{"id": 1, "tags_global": "a:b:2024-03-01:R", "tags": None}]
        formatted = list(format_items_iterator(iter(items)))
        self.assertEqual(formatted[0]["tags_global"], "a:b (1 resolved)")

    def test_missing_sample_values_export_as_dot(self):
        node = self._sample_node()
        header, rows = self._export_csv(node)
        variant_id_index = header.index("variant_id")
        read_depth_index = header.index("DP proband")

        by_variant_id = {int(row[variant_id_index]): row for row in rows}
        self.assertEqual(by_variant_id[self.missing_variant.pk][read_depth_index], ".")
        other_variant = self.variants[0]
        self.assertEqual(by_variant_id[other_variant.pk][read_depth_index], "40")


class TestFilteredExportRowCount(GridExportTestCase):
    """ (A3) Grid filters must be applied exactly once. A second .filter() over a multi-valued
        relation adds a second JOIN, multiplying the rows that relation already fans out """

    def test_filtered_export_applies_filter_once(self):
        tagged_variant = self.variants[0]
        for tag_id in ["tag_a", "tag_b"]:
            tag = Tag.objects.get_or_create(id=tag_id)[0]
            VariantTag.objects.create(variant=tagged_variant, genome_build=self.genome_build, tag=tag,
                                       analysis=self.analysis, user=self.user)

        node = self._sample_node()
        expected = node.get_queryset().filter(varianttag__tag__isnull=False).count()
        self.assertGreater(expected, 1)  # the relation fans out, so a second JOIN would show up

        request = self._request(rules=[{"op": "nn", "field": "varianttag__tag", "data": ""}])
        with mock.patch.object(ExportVariantGrid, "filter_field_names", return_value={"varianttag__tag"}):
            header, rows = self._export_csv(node, request=request)
        self.assertEqual(len(rows), expected)
        variant_id_index = header.index("variant_id")
        self.assertEqual({int(row[variant_id_index]) for row in rows}, {tagged_variant.pk})


class TestPkBatchedExport(GridExportTestCase):
    """ (B) Export walks the node's PKs a contig at a time, in genome build contig order, running the
        annotated queryset against batches of them """

    def _expected_pk_order(self, node) -> list[int]:
        pks = []
        for contig in self.genome_build.standard_contigs:
            contig_qs = node.get_queryset().filter(locus__contig=contig).order_by("locus__position", "pk")
            pks.extend(contig_qs.values_list("pk", flat=True))
        return pks

    def _exported_pks(self, node) -> list[int]:
        header, rows = self._export_csv(node)
        variant_id_index = header.index("variant_id")
        return [int(row[variant_id_index]) for row in rows]

    def test_export_is_in_contig_then_position_order(self):
        node = self._sample_node()
        expected = self._expected_pk_order(node)
        self.assertEqual(len(expected), node.count)
        # the fixture spans several contigs, so contig ordering is actually exercised
        contigs = {v.locus.contig_id for v in self.variants}
        self.assertGreater(len(contigs), 1)

        self.assertEqual(self._exported_pks(node), expected)

    def test_batch_size_does_not_change_output(self):
        node = self._sample_node()
        expected = self._exported_pks(node)
        # small enough that every contig's PKs span multiple batches
        with mock.patch.object(ExportVariantGrid, "EXPORT_PK_BATCH_SIZE", 1):
            self.assertEqual(self._exported_pks(node), expected)


class TestNodeExportLaunch(GridExportTestCase):
    """ (C) The view launches the export under Celery and redirects to the CachedGeneratedFile poll URL.
        get_or_create_and_launch de-dupes on the params hash, so a double-click can't start two of them,
        while a differently filtered view of the same node is a separate download """

    FAKE_TASK_ID = "fake-celery-task-id"

    def setUp(self):
        super().setUp()
        self.node = self._sample_node()
        self.client = Client()
        self.client.force_login(self.user)

    def _grid_params(self, **extra_params) -> dict:
        """ The whitelisted params the view passes on to the export task """
        params = {
            "node_id": str(self.node.pk),
            "version_id": str(self.node.version),
            "extra_filters": "",
        }
        params.update(extra_params)
        return params

    def _launch_export(self, **extra_params) -> CachedGeneratedFile:
        params = dict(self._grid_params(**extra_params), export_type="csv")
        url = reverse("node_grid_export", kwargs={"analysis_id": self.analysis.pk}) + "?" + urlencode(params)
        with mock.patch.object(export_node_to_downloadable_file, "apply_async") as mock_apply_async:
            mock_apply_async.return_value = mock.Mock(id=self.FAKE_TASK_ID, result=None)
            response = self.client.get(url)
        self.assertEqual(response.status_code, 302)
        cgf_id = resolve(response.url).kwargs["cgf_id"]
        return CachedGeneratedFile.objects.get(pk=cgf_id)

    def _num_cached_files(self) -> int:
        return CachedGeneratedFile.objects.filter(generator=NODE_EXPORT_GENERATOR).count()

    def test_identical_launch_reuses_cached_generated_file(self):
        first = self._launch_export()
        second = self._launch_export()
        self.assertEqual(first.pk, second.pk)
        self.assertEqual(self._num_cached_files(), 1)

    def test_stale_version_id_exports_latest_version(self):
        """ A node update (eg a tag delete) bumps the version while the grid is open - the export
            uses the latest version rather than rejecting the client's stale one (#789) """
        stale_version = self.node.version
        SampleNode.objects.filter(pk=self.node.pk).update(version=stale_version + 1)
        stale = self._launch_export(version_id=str(stale_version))
        self.node.refresh_from_db()
        current = self._launch_export()
        self.assertEqual(stale.pk, current.pk)

    @prevent_request_warnings
    def test_request_without_node_is_bad_request(self):
        """ A client error, not a 500 - a deferred grid's placeholder once sent no params at all (#2972) """
        url = reverse("node_grid_export", kwargs={"analysis_id": self.analysis.pk}) + "?export_type=csv"
        response = self.client.get(url)
        self.assertEqual(response.status_code, 400)
        self.assertEqual(self._num_cached_files(), 0)

    def test_missing_file_is_regenerated(self):
        """ A cached row whose file is gone - media cleaned up, or a database copied from a deployment
            with a different MEDIA_ROOT - is dropped so the next request generates it again """
        first = self._launch_export()
        CachedGeneratedFile.objects.filter(pk=first.pk).update(task_status="SUCCESS",
                                                               filename="/gone/annotated.csv")
        second = self._launch_export()
        self.assertNotEqual(first.pk, second.pk)
        self.assertFalse(CachedGeneratedFile.objects.filter(pk=first.pk).exists())
        self.assertEqual(self._num_cached_files(), 1)

    def _stall(self, cgf):
        stalled_minutes = settings.CACHED_GENERATED_FILE_STALLED_MINUTES + 1
        stalled_modified = datetime.now(tz=UTC) - timedelta(minutes=stalled_minutes)
        CachedGeneratedFile.objects.filter(pk=cgf.pk).update(modified=stalled_modified)

    @mock.patch("snpdb.models.models.AsyncResult")
    def test_stalled_generation_is_relaunched(self, mock_async_result):
        """ A worker killed mid-export records neither a filename nor an exception - once the heartbeat
            is old the row is relaunched, rather than reported as generating forever """
        mock_async_result.return_value.result = None
        first = self._launch_export()
        self.assertEqual(first.pk, self._launch_export().pk)  # Heartbeat still fresh
        self._stall(first)
        second = self._launch_export()
        self.assertNotEqual(first.pk, second.pk)
        self.assertEqual(self._num_cached_files(), 1)

    @mock.patch("snpdb.models.models.AsyncResult")
    def test_poll_reports_stalled_generation_as_failure(self, mock_async_result):
        mock_async_result.return_value.result = None
        cgf = self._launch_export()
        self._stall(cgf)
        url = reverse("cached_generated_file_check", kwargs={"cgf_id": cgf.pk})
        data = self.client.get(url).json()
        self.assertEqual(data["status"], "FAILURE")

    def test_failed_generation_stays_failed_until_reset(self):
        """ A failure is not retried on the next request - the cause gets fixed, then the fix clears the
            rows it explains with cached_generated_file_reset and they regenerate """
        failed = self._launch_export()
        CachedGeneratedFile.objects.filter(pk=failed.pk).update(task_status="FAILURE", exception="disk full")
        self.assertEqual(failed.pk, self._launch_export().pk)

        with self.assertRaises(CommandError):
            call_command("cached_generated_file_reset")
        call_command("cached_generated_file_reset", generator=NODE_EXPORT_GENERATOR, exception_contains="quota")
        self.assertTrue(CachedGeneratedFile.objects.filter(pk=failed.pk).exists())
        call_command("cached_generated_file_reset", generator=NODE_EXPORT_GENERATOR, exception_contains="disk")
        self.assertNotEqual(failed.pk, self._launch_export().pk)

    def test_poll_reports_missing_file_as_failure(self):
        """ Pollers holding a cgf_id (@see analysis_downloads.js) don't go through the launch view,
            so the poll has to tell them the file is gone rather than blowing up making its URL """
        cgf = self._launch_export()
        CachedGeneratedFile.objects.filter(pk=cgf.pk).update(task_status="SUCCESS",
                                                             filename="/gone/annotated.csv")
        url = reverse("cached_generated_file_check", kwargs={"cgf_id": cgf.pk})
        data = self.client.get(url).json()
        self.assertEqual(data["status"], "FAILURE")
        self.assertIn("no longer available", data["exception"])

    def test_different_grid_filters_are_separate_downloads(self):
        unfiltered = self._launch_export()
        filters = json.dumps({"groupOp": "AND",
                              "rules": [{"op": "lt", "field": "locus__position", "data": "1500"}]})
        filtered = self._launch_export(filters=filters)
        self.assertNotEqual(unfiltered.pk, filtered.pk)
        self.assertEqual(self._num_cached_files(), 2)

    def test_export_basename_is_short_and_unique(self):
        node = self.node
        node.name = "Pathogenic / likely (v2)"
        expected = f"Pathogenic_likely_v2_{self.sample.name}_a{self.analysis.pk}_n{node.pk}_v{node.version}"
        self.assertEqual(get_node_export_basename(node), expected)
        node.name = ""
        self.assertTrue(get_node_export_basename(node).startswith(node.get_node_class_label() + "_"))

    def test_export_basename_has_live_data_versions(self):
        """ A live-data node's file says which data version it reflects; a deterministic node's needs no suffix """
        node = self.node
        deterministic_basename = get_node_export_basename(node)
        self.assertTrue(deterministic_basename.endswith(f"_v{node.version}"))
        node.node_version.live_data_sources = {"vzcc:1": 42, "abc:7": 3}
        self.assertEqual(get_node_export_basename(node), f"{deterministic_basename}_abc7.3_vzcc1.42")

    def test_canonical_export_filename_part(self):
        ctc = CanonicalTranscriptCollection(description="", filename="/data/canonical/MedEx v2.GeneTable.tsv")
        self.assertEqual(get_canonical_transcript_collection_filename_part(ctc), "canonical_MedEx_v2")
        ctc.description = "Haem panel (2024)"
        self.assertEqual(get_canonical_transcript_collection_filename_part(ctc), "canonical_Haem_panel_2024")
        ctc.description = ""
        ctc.filename = ""
        self.assertEqual(get_canonical_transcript_collection_filename_part(ctc), "canonical")

    def test_export_task_writes_plain_csv(self):
        cgf = self._launch_export()
        # The view strips version_id from the grid params it hands the task (node.version is authoritative)
        task_grid_params = self._grid_params()
        task_grid_params.pop("version_id")
        with tempfile.TemporaryDirectory() as generated_dir:
            with override_settings(GENERATED_DIR=generated_dir):
                export_node_to_downloadable_file.apply(args=(self.node.pk, self.node.version, self.user.pk,
                                                             "csv", None, task_grid_params),
                                                       task_id=self.FAKE_TASK_ID)
                cgf.refresh_from_db()
                self.assertEqual(cgf.task_status, "SUCCESS")
                self.assertEqual(cgf.progress, 1)
                self.assertTrue(cgf.filename.endswith(".csv"), cgf.filename)
                with open(cgf.filename, encoding="utf-8") as f:
                    lines = f.read().splitlines()
                self.assertEqual(len(lines), self.node.count + 1)  # header

    def test_export_file_stays_in_its_directory_whatever_the_sample_name(self):
        """ A sample name is user-editable text - a '/' or '..' in it mustn't move the file out of the
            CachedGeneratedFile's own directory (SACGF/variantgrid_private#3954) """
        self.sample.name = "../../../escaped/SMP5008"
        self.sample.save()
        cgf = self._launch_export()
        task_grid_params = self._grid_params()
        task_grid_params.pop("version_id")
        with tempfile.TemporaryDirectory() as generated_dir:
            with override_settings(GENERATED_DIR=generated_dir):
                export_node_to_downloadable_file.apply(args=(self.node.pk, self.node.version, self.user.pk,
                                                             "csv", None, task_grid_params),
                                                       task_id=self.FAKE_TASK_ID)
                cgf.refresh_from_db()
                self.assertEqual(cgf.task_status, "SUCCESS")
                export_dir = os.path.join(generated_dir, "export_node_to_downloadable_file", str(cgf.pk))
                written = [os.path.join(export_dir, name) for name in os.listdir(export_dir)]
                self.assertEqual(written, [cgf.filename])

    def test_export_refuses_a_filename_outside_its_directory(self):
        """ Whatever text reaches the basename, nothing is written outside the CachedGeneratedFile's
            directory - the export fails instead (SACGF/variantgrid_private#3954) """
        cgf = self._launch_export()
        task_grid_params = self._grid_params()
        task_grid_params.pop("version_id")
        with tempfile.TemporaryDirectory() as generated_dir:
            with override_settings(GENERATED_DIR=generated_dir), \
                    mock.patch("analysis.tasks.analysis_grid_export_tasks.get_node_export_basename",
                          return_value="../../escaped"):
                export_node_to_downloadable_file.apply(args=(self.node.pk, self.node.version, self.user.pk,
                                                             "csv", None, task_grid_params),
                                                       task_id=self.FAKE_TASK_ID)
                cgf.refresh_from_db()
                self.assertEqual(cgf.task_status, "FAILURE")
                written = [name for _, _, names in os.walk(generated_dir) for name in names]
                self.assertEqual(written, [])

    def test_superseded_export_task_does_not_write(self):
        """ A stalled row relaunched under a new task - the original run, if it ever starts, must not also
            write the file """
        cgf = self._launch_export()
        task_grid_params = self._grid_params()
        task_grid_params.pop("version_id")
        export_node_to_downloadable_file.apply(args=(self.node.pk, self.node.version, self.user.pk,
                                                     "csv", None, task_grid_params),
                                               task_id="superseded-task-id")
        cgf.refresh_from_db()
        self.assertIsNone(cgf.filename)


class TestGeneLevelExport(GridExportTestCase):
    """ A fusion sits on the shared gene-level contig, which is not one of the build's own, so an
        export walking standard_contigs dropped it without saying so (#1558) """

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        for symbol in ["CD74", "ROS1"]:
            GeneSymbol.objects.get_or_create(symbol=symbol)
        cls.gene_fusion = create_gene_fusion("CD74", "ROS1")
        cgc = CohortGenotypeCollection.objects.get(cohort=cls.cohort, cohort_version=cls.cohort.version,
                                                  collection_type=CohortGenotypeCollectionType.UNCOMMON)
        cls._add_genotype(cgc, cls.gene_fusion.variant)

    def test_csv_export_includes_the_fusion(self):
        node = self._sample_node()
        _header, rows = self._export_csv(node)
        self.assertEqual(node.count, len(rows))
        alt = self.gene_fusion.variant.alt.seq
        self.assertTrue(any(alt in cell for row in rows for cell in row), alt)

    def test_fusion_exports_after_the_coordinates(self):
        """ It has no position to sort with, so it lands at the end rather than in the middle """
        node = self._sample_node()
        _header, rows = self._export_csv(node)
        alt = self.gene_fusion.variant.alt.seq
        self.assertIn(alt, rows[-1])

    def test_vcf_export_declares_the_gene_level_contig(self):
        """ Without the contig line the file we just wrote will not re-import """
        node = self._sample_node()
        lines = self._export_lines(node, export_type="vcf")
        header = [line for line in lines if line.startswith("##")]
        self.assertTrue(any(line.startswith(f"##contig=<ID={GENE_LEVEL_CONTIG_NAME},") for line in header),
                        header)
        records = [line for line in lines if not line.startswith("#")]
        fusion_records = [line for line in records if line.startswith(f"{GENE_LEVEL_CONTIG_NAME}\t")]
        self.assertEqual(1, len(fusion_records), records)
        _chrom, pos, _id, ref, alt = fusion_records[0].split("\t")[:5]
        self.assertEqual(str(self.gene_fusion.anchor_id), pos, "the anchor gene id stands in for a position")
        self.assertEqual("N", ref)
        self.assertEqual(self.gene_fusion.variant.alt.seq, alt)


class TestFusionCallsColumn(GridExportTestCase):
    """ One gene pair can be several caller rows, all merged onto the one Variant, so the
        breakpoints and read counts only exist in the INFO blob (#1558 §5.1) """

    OBSERVATIONS = [
        {"Caller": "DRAGEN", "Gene A Breakpoint": "chr8:128806980",
         "Gene B Breakpoint": "chr8:128750494", "Alt Split Dedup": "6", "Alt Pair Dedup": "1"},
        {"Caller": "SpliceGirl", "Gene A Breakpoint": "chr4:55133909",
         "Gene B Breakpoint": "chr4:55138560", "Alt Split": "40"},
    ]

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        for symbol in ["PVT1", "MYC"]:
            GeneSymbol.objects.get_or_create(symbol=symbol)
        cls.gene_fusion = create_gene_fusion("PVT1", "MYC")
        VCFInfo.objects.create(vcf=cls.vcf, identifier=FUSION_OBSERVATIONS_INFO, number="1",
                               data_type=VCFInfoTypes.STRING, description="Calls")
        encoded = percent_encode_info_value(json.dumps(cls.OBSERVATIONS))
        cgc = cls.cohort.cohort_genotype_collection
        cls._add_genotype(cgc, cls.gene_fusion.variant, sample_info={FUSION_OBSERVATIONS_INFO: encoded})

    def _node(self) -> CohortNode:
        node = CohortNode.objects.create(analysis=self.analysis, cohort=self.cohort,
                                         accordion_panel=CohortNode.COUNT)
        node.count = node.get_queryset().count()
        node.status = NodeStatus.READY
        node.save()
        return node

    @property
    def _column(self) -> str:
        cgc = self.cohort.cohort_genotype_collection
        return f"{cgc.cohortgenotype_alias}__info__{FUSION_OBSERVATIONS_INFO}"

    def _grid_columns(self) -> dict:
        grid = VariantGrid(FakeRequest(user=self.user), self._node())
        return {rc.name: rc for rc in grid.enabled_columns}

    def test_column_only_appears_for_a_vcf_carrying_fusion_calls(self):
        columns = self._grid_columns()
        self.assertIn(self._column, columns)
        self.assertEqual("VariantGridFormat.fusionCalls", columns[self._column].client_renderer)

        VCFInfo.objects.filter(vcf=self.vcf, identifier=FUSION_OBSERVATIONS_INFO).delete()
        self.assertNotIn(self._column, self._grid_columns())

    def test_calls_are_decoded_for_the_cell_and_the_csv(self):
        node = self._node()
        header, rows = self._export_csv(node)
        index = header.index("Fusion calls")
        by_variant = {int(row[0]): row[index] for row in rows}
        self.assertEqual("DRAGEN chr8:128806980→chr8:128750494 (7 reads); "
                         "SpliceGirl chr4:55133909→chr4:55138560 (40 reads)",
                         by_variant[self.gene_fusion.variant.pk])
        self.assertEqual("", by_variant[self.variants[0].pk], "blank on a row that isn't a fusion")


class TestAnnotatedExportColumns(GridExportTestCase):
    """ #2209 - a composite column draws its members client side, so it has nothing to write: the export
        carries the members under their own labels, never an empty column under the composite's """

    def _collection(self, column_ids: list[str]) -> CustomColumnsCollection:
        ccc = CustomColumnsCollection.objects.create(name="test annotated export", user=self.user)
        ccc.customcolumn_set.all().delete()
        for sort_order, column_id in enumerate(column_ids):
            CustomColumn.objects.create(custom_columns_collection=ccc, column_id=column_id, sort_order=sort_order)
        return ccc

    def test_composite_in_the_collection_exports_its_members_only(self):
        self.analysis.custom_columns_collection = self._collection(["variant", "consequence_impact", "Sample"])
        self.analysis.save()
        header, rows = self._export_csv(self._sample_node())
        self.assertEqual(1, header.count("Consequence"), header)
        self.assertIn("Impact", header)
        self.assertEqual(len(rows), self.node_count())

    def test_all_columns_export_carries_every_annotated_column(self):
        """ The annotated sample/cohort export takes every column the version annotates, not a collection """
        node = self._sample_node()
        _filename, file_iterator = node_grid_get_export_iterator(self._request(), node, "csv",
                                                                 grid_kwargs={"all_columns": True})
        rows = list(csv.reader("".join(file_iterator).splitlines()))
        header = rows[0]
        self.assertEqual(len(rows) - 1, node.count)
        spliceai = VariantGridColumn.objects.prefetch_related("composite_members__column").get(pk="spliceai")
        for member in spliceai.member_columns:
            self.assertIn(member.label, header)
        self.assertNotIn(spliceai.label, header)
        self.assertEqual("variant_id", header[0])
        self.assertEqual(len(header), len(set(header)), "every label once")

    def test_all_columns_vcf_export(self):
        node = self._sample_node()
        _filename, file_iterator = node_grid_get_export_iterator(self._request(), node, "vcf",
                                                                 grid_kwargs={"all_columns": True})
        records = [line for line in "".join(file_iterator).splitlines() if not line.startswith("#")]
        self.assertEqual(len(records), node.count)

    def node_count(self) -> int:
        return SampleNode.objects.get(analysis=self.analysis).count


AUTO_SAMPLE_TEMPLATE_NAME = "test auto sample export"


@override_settings(ANALYSIS_TEMPLATES_AUTO_SAMPLE=AUTO_SAMPLE_TEMPLATE_NAME,
                   ANALYSIS_TEMPLATES_AUTO_COHORT_EXPORT=AUTO_SAMPLE_TEMPLATE_NAME)
class TestAnnotatedSampleExport(GridExportTestCase):
    """ #2209 - the sample export is keyed on the build's annotation version: an annotation upgrade means a
        new auto analysis and a new file, and the one for the superseded version goes """

    GENERATOR = "export_sample_to_downloadable_file"
    FAKE_TASK_ID = "fake-sample-export-task-id"

    @classmethod
    def setUpTestData(cls):
        super().setUpTestData()
        template_analysis = Analysis(genome_build=cls.genome_build, template_type=AnalysisTemplateType.TEMPLATE)
        template_analysis.set_defaults_and_save(cls.user)
        node = SampleNode.objects.create(analysis=template_analysis, output_node=True)
        AnalysisVariable.objects.create(node=node, field="sample", class_name="snpdb.Sample")
        cls.template = AnalysisTemplate.objects.create(name=AUTO_SAMPLE_TEMPLATE_NAME, user=cls.user,
                                                       analysis=template_analysis)
        cls.template.new_version("%(template)s for %(input)s").activate()
        cls.annotation_version = AnnotationVersion.latest(cls.genome_build)

    def _superseded_annotation_version(self) -> AnnotationVersion:
        superseded = AnnotationVersion.objects.get(pk=self.annotation_version.pk)
        superseded.pk = None
        superseded.save()
        AnnotationVersion.objects.filter(pk=superseded.pk).update(annotation_date=datetime(2000, 1, 1, tzinfo=UTC))
        return superseded

    def _cgf(self, annotation_version, **kwargs) -> CachedGeneratedFile:
        params_hash = get_grid_downloadable_file_params_hash(self.sample.pk, "csv", annotation_version.pk)
        return CachedGeneratedFile.objects.create(generator=self.GENERATOR, params_hash=params_hash, **kwargs)

    def _ready_output_node(self, analysis) -> SampleNode:
        """ Nothing runs the node under test - make it ready the way the scheduler would """
        node = SampleNode.objects.get(analysis=analysis, output_node=True)
        node.count = node.get_queryset().count()
        node.status = NodeStatus.READY
        node.save()
        return node

    def test_export_task_writes_every_column_and_drops_the_superseded_file(self):
        superseded_cgf = self._cgf(self._superseded_annotation_version(), filename="/nowhere/old.csv")
        cgf = self._cgf(self.annotation_version, task_id=self.FAKE_TASK_ID)
        analysis = get_sample_analysis(self.sample, self.template, annotation_version=self.annotation_version)
        node = self._ready_output_node(analysis)

        with tempfile.TemporaryDirectory() as generated_dir:
            with override_settings(GENERATED_DIR=generated_dir):
                export_sample_to_downloadable_file.apply(args=(self.sample.pk, "csv", self.annotation_version.pk),
                                                         task_id=self.FAKE_TASK_ID)
                cgf.refresh_from_db()
                self.assertEqual(cgf.task_status, "SUCCESS", cgf.exception)
                self.assertIn(f"_annotated_v{self.annotation_version.pk}_", cgf.filename)
                self.assertTrue(cgf.filename.endswith(".csv"), "plain CSV, served gzipped by nginx #2368")
                with open(cgf.filename, encoding="utf-8") as f:
                    rows = list(csv.reader(f))
        self.assertEqual(len(rows) - 1, node.count)
        self.assertIn(VariantGridColumn.objects.get(pk="spliceai_max_ds").label, rows[0],
                      "every annotated column, whatever the template's collection holds")
        self.assertFalse(CachedGeneratedFile.objects.filter(pk=superseded_cgf.pk).exists())

    def test_annotated_download_files_follow_the_annotation_version(self):
        with tempfile.TemporaryDirectory() as media_root:
            filename = os.path.join(media_root, "annotated.csv")
            with open(filename, "w", encoding="utf-8") as f:
                f.write("x")
            cgf = self._cgf(self.annotation_version, filename=filename, task_status="SUCCESS")
            with override_settings(MEDIA_ROOT=media_root):
                self.assertEqual(cgf, get_annotated_download_files_cgf(self.GENERATOR, self.sample)["csv"])

                newer = AnnotationVersion.objects.get(pk=self.annotation_version.pk)
                newer.pk = None
                newer.save()  # annotation_date is auto_now, so this is now the build's latest
                self.assertIsNone(get_annotated_download_files_cgf(self.GENERATOR, self.sample)["csv"],
                                  "offered for generating against the new version, not served from the old")


@dataclass(frozen=True)
class _LabelledSample:
    name: str
    vcf: str


class SampleColumnLabelsTest(SimpleTestCase):
    """ One specimen in a small variant and a CNV VCF is two samples with one name #2209 """

    def test_shared_name_adds_the_vcf(self):
        dna = _LabelledSample("specimen_1", "specimen_1.hard-filtered.vcf")
        cnv = _LabelledSample("specimen_1", "specimen_1.cnv.vcf")
        other = _LabelledSample("specimen_2", "specimen_2.hard-filtered.vcf")
        self.assertEqual(VariantGrid._get_sample_labels([dna, cnv, other]),
                         {dna: "specimen_1 (specimen_1.hard-filtered.vcf)",
                          cnv: "specimen_1 (specimen_1.cnv.vcf)",
                          other: "specimen_2"})

    def test_formatter_labels_are_compared_not_names(self):
        a = _LabelledSample("a", "a.vcf")
        b = _LabelledSample("b", "b.vcf")
        self.assertEqual(VariantGrid._get_sample_labels([a, b], lambda _sample: "proband"),
                         {a: "proband (a.vcf)", b: "proband (b.vcf)"})
