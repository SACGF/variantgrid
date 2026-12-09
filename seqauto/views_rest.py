import json
import operator
from collections import defaultdict
from functools import reduce
from math import log10
from typing import Optional

import numpy as np
from django.conf import settings
from django.db.models.query_utils import Q
from django.utils.decorators import method_decorator
from django.views.decorators.cache import cache_page
from drf_spectacular.types import OpenApiTypes
from drf_spectacular.utils import OpenApiParameter, extend_schema, extend_schema_view
from rest_framework import status
from rest_framework.decorators import action
from rest_framework.generics import RetrieveAPIView, get_object_or_404
from rest_framework.parsers import MultiPartParser
from rest_framework.permissions import SAFE_METHODS, BasePermission, IsAuthenticated
from rest_framework.response import Response
from rest_framework.views import APIView
from rest_framework.viewsets import ModelViewSet

from eventlog.models import log_api_request_objects
from genes.models import GeneVersion
from genes.views.views_coverage import get_coverage_stats
from library.constants import WEEK_SECS
from library.utils import defaultdict_to_dict
from seqauto.enrichment_kit_setup import upload_gene_table
from seqauto.models import (
    EnrichmentKit,
    Experiment,
    FastQC,
    GoldCoverageSummary,
    IlluminaFlowcellQC,
    JointCalledVCF,
    QCExecSummary,
    QCGeneCoverage,
    QCGeneList,
    SampleSheet,
    Sequencer,
    SequencerModel,
    SequencingRun,
    SingleSampleVCF,
    VariantCaller,
)
from seqauto.seqauto_permissions import can_write_seqauto
from seqauto.serializers import (
    EnrichmentKitSerializer,
    EnrichmentKitSettingsSerializer,
    EnrichmentKitSummarySerializer,
    GeneTableUploadSerializer,
    GoldCoverageSummarySerializer,
)
from seqauto.serializers.seqauto_qc_serializers import (
    FastQCSerializer,
    IlluminaFlowcellQCSerializer,
    QCExecSummaryBulkCreateSerializer,
    QCExecSummarySerializer,
    QCGeneCoverageBulkCreateSerializer,
    QCGeneCoverageSerializer,
    QCGeneListBulkCreateSerializer,
    QCGeneListCreateSerializer,
    QCGeneListSerializer,
)
from seqauto.serializers.sequencing_serializers import (
    ExperimentSerializer,
    JointCalledVCFSerializer,
    SampleSheetSerializer,
    SequencerModelSerializer,
    SequencerSerializer,
    SequencingFilesBulkCreateSerializer,
    SequencingRunSerializer,
    SequencingSampleExtractionLinkSerializer,
    SequencingSampleExtractionLinksSerializer,
    SingleSampleVCFSerializer,
    VariantCallerSerializer,
)


class SeqAutoWritePermission(BasePermission):
    """ The sequencing pipeline creates and updates seqauto records - reads are open to any
        authenticated user, writes need a superuser or a member of SEQAUTO_API_WRITE_GROUP """
    message = f"Writing sequencing data requires membership of the '{settings.SEQAUTO_API_WRITE_GROUP}' group"

    def has_permission(self, request, view):
        if request.method in SAFE_METHODS:
            return True
        return can_write_seqauto(request.user)


class SeqAutoModelViewSet(ModelViewSet):
    permission_classes = (IsAuthenticated, SeqAutoWritePermission)


class SeqAutoWriteAPIView(APIView):
    permission_classes = (IsAuthenticated, SeqAutoWritePermission)


def _sequencing_run_pk(record) -> Optional[str]:
    if isinstance(record, SequencingRun):
        return record.pk
    if sequencing_run_id := getattr(record, "sequencing_run_id", None):
        return sequencing_run_id
    if qc := getattr(record, "qc", None):  # QCGeneCoverage is saved without its own sequencing_run
        return qc.sequencing_run_id
    return None


class SequencingRunApiLogMixin:
    """ Logs each API call against the SequencingRun of the records it reads or writes, so the
        run page can list them (ApiRequestLog.for_object) """
    api_log_model = SequencingRun

    def log_sequencing_runs(self, records):
        log_api_request_objects(self.request, *{_sequencing_run_pk(record) for record in records})


class SequencingRunModelViewSet(SequencingRunApiLogMixin, SeqAutoModelViewSet):
    def get_object(self):
        obj = super().get_object()
        self.log_sequencing_runs([obj])
        return obj

    def perform_create(self, serializer):
        super().perform_create(serializer)
        self.log_sequencing_runs([serializer.instance])

    def perform_update(self, serializer):
        super().perform_update(serializer)
        self.log_sequencing_runs([serializer.instance])


class SequencingRunWriteAPIView(SequencingRunApiLogMixin, SeqAutoWriteAPIView):
    pass


class EnrichmentKitSummaryView(RetrieveAPIView):
    """ Doesn't return gene list so is much faster """
    serializer_class = EnrichmentKitSummarySerializer
    lookup_field = 'pk'

    def get_queryset(self):
        return EnrichmentKit.objects.all()


class EnrichmentKitViewSet(SeqAutoModelViewSet):
    """ Reads return EnrichmentKitSerializer. Writes take the kit's settings (EnrichmentKitSettingsSerializer),
        and a GeneTable is uploaded against a kit at <pk>/gene_table """
    queryset = EnrichmentKit.objects.all()
    lookup_field = 'pk'

    def get_serializer_class(self):
        if self.action in ("create", "update", "partial_update"):
            return EnrichmentKitSettingsSerializer
        if self.action == "gene_table":
            return GeneTableUploadSerializer
        return EnrichmentKitSerializer

    @extend_schema(request={"multipart/form-data": GeneTableUploadSerializer}, responses=OpenApiTypes.OBJECT)
    @action(detail=True, methods=["post"], parser_classes=[MultiPartParser])
    def gene_table(self, request, pk=None):
        """ Imports a GeneTable as the kit's canonical transcripts (and optionally its gene list), returning
            how many rows matched this server's genes and transcripts """
        enrichment_kit = self.get_object()
        serializer = self.get_serializer(data=request.data)
        serializer.is_valid(raise_exception=True)
        gene_table = serializer.validated_data["gene_table"]
        try:
            upload = upload_gene_table(enrichment_kit, serializer.validated_data["genome_build"],
                                       gene_table.read(), gene_table.name,
                                       create_gene_list=serializer.validated_data["create_gene_list"])
        except ValueError as ve:
            return Response({"gene_table": [str(ve)]}, status=status.HTTP_400_BAD_REQUEST)
        data = upload.as_dict()
        data["enrichment_kit"] = EnrichmentKitSerializer(enrichment_kit, context=self.get_serializer_context()).data
        return Response(data)


class SequencerModelViewSet(SeqAutoModelViewSet):
    queryset = SequencerModel.objects.all()
    serializer_class = SequencerModelSerializer


class SequencerViewSet(SeqAutoModelViewSet):
    queryset = Sequencer.objects.all()
    serializer_class = SequencerSerializer


class ExperimentViewSet(SeqAutoModelViewSet):
    queryset = Experiment.objects.all()
    serializer_class = ExperimentSerializer


class VariantCallerViewSet(SeqAutoModelViewSet):
    queryset = VariantCaller.objects.all()
    serializer_class = VariantCallerSerializer


class SequencingRunViewSet(SequencingRunModelViewSet):
    queryset = SequencingRun.objects.filter(hidden=False)
    serializer_class = SequencingRunSerializer
    lookup_field = 'name'
    lookup_value_regex = '[^/]+'


class SampleSheetViewSet(SequencingRunModelViewSet):
    queryset = SampleSheet.objects.all()
    serializer_class = SampleSheetSerializer


class SingleSampleVCFViewSet(SequencingRunModelViewSet):
    queryset = SingleSampleVCF.objects.all()
    serializer_class = SingleSampleVCFSerializer


class JointCalledVCFViewSet(SequencingRunModelViewSet):
    queryset = JointCalledVCF.objects.all()
    serializer_class = JointCalledVCFSerializer


class FastQCViewSet(SequencingRunModelViewSet):
    queryset = FastQC.objects.all()
    serializer_class = FastQCSerializer


class IlluminaFlowcellQCViewSet(SequencingRunModelViewSet):
    queryset = IlluminaFlowcellQC.objects.all()
    serializer_class = IlluminaFlowcellQCSerializer


class SequencingFilesBulkCreateView(SequencingRunWriteAPIView):
    """ Bulk create sequencing file records (fastqs, BAM and VCF) for samples on a sample sheet """

    @extend_schema(
        summary="Bulk create sequencing file records (fastqs, BAM, VCF) for a sample sheet",
        request=SequencingFilesBulkCreateSerializer,
        responses=OpenApiTypes.OBJECT,
    )
    def post(self, request, *args, **kwargs):
        serializer = SequencingFilesBulkCreateSerializer(data=request.data)
        if serializer.is_valid():
            created = serializer.save()
            self.log_sequencing_runs([created["sample_sheet"]])
            return Response({"message": "Records created successfully"}, status=status.HTTP_201_CREATED)
        return Response(serializer.errors, status=status.HTTP_400_BAD_REQUEST)


def _extraction_link_response(sequencing_sample) -> dict:
    return {
        "sequencing_sample": str(sequencing_sample),
        "match_status": sequencing_sample.get_extraction_match_status_display(),
        "match_error": sequencing_sample.extraction_match_error,
        "extraction": str(sequencing_sample.extraction) if sequencing_sample.extraction else None,
    }

class SequencingSampleExtractionLinkView(SequencingRunWriteAPIView):
    """ Name the extraction a sequencing sample was made from.

        The sequencing sample is the anchor: without it there is nothing to park a claim on, so an
        unknown one is a 400. An extraction that hasn't been created yet is a 202 - it is parked on
        the row and re-resolved by reconcile_pending_extractions. """

    @extend_schema(
        summary="Link a sequencing sample to the extraction it was made from",
        request=SequencingSampleExtractionLinkSerializer,
        responses=OpenApiTypes.OBJECT,
    )
    def post(self, request, *args, **kwargs):
        serializer = SequencingSampleExtractionLinkSerializer(data=request.data)
        serializer.is_valid(raise_exception=True)
        sequencing_sample = serializer.save()
        self.log_sequencing_runs([sequencing_sample.sample_sheet])
        status_code = status.HTTP_200_OK if sequencing_sample.extraction else status.HTTP_202_ACCEPTED
        return Response(_extraction_link_response(sequencing_sample), status=status_code)


class SequencingSampleExtractionLinksView(SequencingRunWriteAPIView):
    """ Bulk SequencingSampleExtractionLinkView for one sample sheet: a 202 if any extraction is still pending """

    @extend_schema(
        summary="Link a sample sheet's sequencing samples to the extractions they were made from",
        request=SequencingSampleExtractionLinksSerializer,
        responses=OpenApiTypes.OBJECT,
    )
    def post(self, request, *args, **kwargs):
        serializer = SequencingSampleExtractionLinksSerializer(data=request.data)
        serializer.is_valid(raise_exception=True)
        sequencing_samples = serializer.save()
        self.log_sequencing_runs([serializer.validated_data["sample_sheet"]])
        all_matched = all(ss.extraction for ss in sequencing_samples)
        status_code = status.HTTP_200_OK if all_matched else status.HTTP_202_ACCEPTED
        return Response([_extraction_link_response(ss) for ss in sequencing_samples], status=status_code)


class QCGeneListViewSet(SequencingRunModelViewSet):
    queryset = QCGeneList.objects.all()

    def get_serializer_class(self):
        if self.request and self.request.method == 'POST':
            return QCGeneListCreateSerializer
        return QCGeneListSerializer


class QCGeneListBulkCreateView(SequencingRunWriteAPIView):
    """ Bulk create QC gene lists """

    @extend_schema(
        summary="Bulk create QC gene lists",
        request=QCGeneListBulkCreateSerializer,
        responses=OpenApiTypes.OBJECT,
    )
    def post(self, request, *args, **kwargs):
        serializer = QCGeneListBulkCreateSerializer(data=request.data)
        if serializer.is_valid():
            created = serializer.save()
            self.log_sequencing_runs(created["records"])
            return Response({"message": "Records created successfully"}, status=status.HTTP_201_CREATED)
        return Response(serializer.errors, status=status.HTTP_400_BAD_REQUEST)


class QCExecSummaryBulkCreateView(SequencingRunWriteAPIView):
    """ Bulk create QC exec summaries """

    @extend_schema(
        summary="Bulk create QC exec summaries",
        request=QCExecSummaryBulkCreateSerializer,
        responses=OpenApiTypes.OBJECT,
    )
    def post(self, request, *args, **kwargs):
        serializer = QCExecSummaryBulkCreateSerializer(data=request.data)
        if serializer.is_valid():
            created = serializer.save()
            self.log_sequencing_runs(created["records"])
            return Response({"message": "Records created successfully"}, status=status.HTTP_201_CREATED)
        return Response(serializer.errors, status=status.HTTP_400_BAD_REQUEST)


class QCGeneCoverageBulkCreateView(SequencingRunWriteAPIView):
    """ Bulk create QC gene coverage records """

    @extend_schema(
        summary="Bulk create QC gene coverage records",
        request=QCGeneCoverageBulkCreateSerializer,
        responses=OpenApiTypes.OBJECT,
    )
    def post(self, request, *args, **kwargs):
        serializer = QCGeneCoverageBulkCreateSerializer(data=request.data)
        if serializer.is_valid():
            created = serializer.save()
            self.log_sequencing_runs(created["records"])
            return Response({"message": "Records created successfully"}, status=status.HTTP_201_CREATED)
        return Response(serializer.errors, status=status.HTTP_400_BAD_REQUEST)


class QCGeneCoverageViewSet(SequencingRunModelViewSet):
    queryset = QCGeneCoverage.objects.all()
    serializer_class = QCGeneCoverageSerializer


class QCExecSummaryViewSet(SequencingRunModelViewSet):
    queryset = QCExecSummary.objects.all()
    serializer_class = QCExecSummarySerializer


class EnrichmentKitGeneCoverageView(APIView):
    """ Coverage stats (mean, percent_20x) for a gene symbol across samples sequenced with an enrichment kit """

    def get_coverage_q(self, enrichment_kit):
        return Q(gene_coverage_collection__qcgenecoverage__qc__sequencing_sample__enrichment_kit=enrichment_kit)

    @extend_schema(
        summary="Coverage stats (mean, percent_20x) for a gene symbol across samples for an enrichment kit",
        parameters=[OpenApiParameter("gene_symbol", OpenApiTypes.STR, OpenApiParameter.PATH,
                                     description="Gene symbol to retrieve coverage stats for")],
        responses=OpenApiTypes.OBJECT,
    )
    @method_decorator(cache_page(WEEK_SECS))
    def get(self, request, *args, **kwargs):
        enrichment_kit_id = self.kwargs['enrichment_kit_id']
        gene_symbol = self.kwargs['gene_symbol']

        enrichment_kit = get_object_or_404(EnrichmentKit, pk=enrichment_kit_id)

        FIELDS = ("mean", "percent_20x")
        field_enrichment_kit_genes = defaultdict(lambda: defaultdict(dict))
        all_gene_values = {}
        filter_q = self.get_coverage_q(enrichment_kit)

        for gene in GeneVersion.objects.filter(gene_symbol=gene_symbol):
            base_gene_coverage_qs = gene.genecoveragecanonicaltranscript_set.all()
            enrichment_kit_data = get_coverage_stats(base_gene_coverage_qs, filter_q, FIELDS)
            for field_name in FIELDS:
                field_data = enrichment_kit_data.get(field_name, [])
                field_enrichment_kit_genes[field_name][gene.pk] = field_data
                all_gene_values[field_name] = field_data

        means = defaultdict()
        for k, v in all_gene_values.items():
            mean_value = np.mean(v)
            if np.isnan(mean_value):
                mean_value = -1
            means[k] = mean_value

        # Need to convert each
        field_enrichment_kit_genes = defaultdict_to_dict(field_enrichment_kit_genes)
        data = {"fields": field_enrichment_kit_genes, "mean": means}
        return Response(data)


@extend_schema_view(
    get=extend_schema(
        summary="Coverage stats for a gene symbol restricted to gold standard runs for an enrichment kit",
        parameters=[OpenApiParameter("gene_symbol", OpenApiTypes.STR, OpenApiParameter.PATH,
                                     description="Gene symbol to retrieve coverage stats for")],
        responses=OpenApiTypes.OBJECT,
    )
)
class EnrichmentKitGeneGoldCoverageView(EnrichmentKitGeneCoverageView):
    """ Coverage stats for a gene symbol restricted to gold standard sequencing runs for an enrichment kit """

    def get_coverage_q(self, enrichment_kit):
        gold_q = Q(gene_coverage_collection__qcgenecoverage__qc__sequencing_sample__sample_sheet__sequencing_run__gold_standard=True)
        return reduce(operator.and_, [super().get_coverage_q(enrichment_kit), gold_q])


class GoldCoverageSummaryView(APIView):
    """ Gold standard coverage summary for a single gene symbol and enrichment kit """

    @extend_schema(
        summary="Gold standard coverage summary for a gene symbol and enrichment kit",
        parameters=[OpenApiParameter("gene_symbol", OpenApiTypes.STR, OpenApiParameter.PATH,
                                     description="Gene symbol to retrieve gold coverage summary for")],
        responses=GoldCoverageSummarySerializer,
    )
    def get(self, request, *args, **kwargs):
        enrichment_kit_id = self.kwargs['enrichment_kit_id']
        gene_symbol = self.kwargs['gene_symbol']

        enrichment_kit = get_object_or_404(EnrichmentKit, pk=enrichment_kit_id)
        # TODO: Handle multi-transcripts??
        try:
            gcs = GoldCoverageSummary.filter_for_kit_and_gene_symbols(enrichment_kit, [gene_symbol]).get()
            serializer = GoldCoverageSummarySerializer(gcs)
            data = serializer.data
        except GoldCoverageSummary.MultipleObjectsReturned:
            raise  # Should never happen!
        except Exception:
            data = {}  # No coverage
        return Response(data)


class BatchGoldCoverageSummaryView(APIView):
    """ Needs to be a post as we can send a large number of genes """

    @extend_schema(
        summary="Gold standard coverage summaries for a batch of gene symbols for an enrichment kit",
        request=OpenApiTypes.OBJECT,
        responses=GoldCoverageSummarySerializer(many=True),
    )
    def post(self, request, enrichment_kit_id):
        gene_symbols_json = request.data["gene_symbols_json"]
        gene_symbols = json.loads(gene_symbols_json)

        if settings.GENE_GRID_FAKE_GOLD_COVERAGE:
            data = []
            for gene_symbol in gene_symbols:
                seed = abs(hash(gene_symbol) % 100) + abs(hash(enrichment_kit_id) % 100)
                fake_value = log10(1 + seed) / 2
                if fake_value > .9:
                    fake_depth = 100
                else:
                    fake_depth = 100 - fake_value
                data.append({
                    "original_gene_symbol": gene_symbol,
                    "gene_symbol": {"symbol": gene_symbol},
                    "depth_20x_5th_percentile": fake_depth,
                })
        else:
            enrichment_kit = get_object_or_404(EnrichmentKit, pk=enrichment_kit_id)
            gcs_qs = GoldCoverageSummary.filter_for_kit_and_gene_symbols(enrichment_kit, gene_symbols)
            serializer = GoldCoverageSummarySerializer(gcs_qs, many=True)
            data = serializer.data
        return Response(data)
