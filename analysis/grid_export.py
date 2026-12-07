import operator
import os
import re
from collections import Counter
from collections.abc import Callable, Iterator
from itertools import batched
from typing import Optional

from analysis.grids import ExportVariantGrid
from analysis.models import AnalysisNode
from annotation.models import VariantTranscriptAnnotation
from genes.models import CanonicalTranscriptCollection
from library.django_utils import get_model_fields
from library.django_utils.grid_export import EXPORT_ROWS_PER_CHUNK, grid_export_csv
from library.genomics.vcf_writer import VCFWriter
from library.utils import StashFile
from patients.enums import Zygosity
from snpdb.models import Sample, VariantGridColumn
from snpdb.vcf_export_columns import COLUMN_VCF_INFO
from snpdb.vcf_export_utils import get_vcf_header_from_contigs

TRANSCRIPT_REPLACE_BATCH_SIZE = 1000


def node_grid_get_export_iterator(request, node, export_type, canonical_transcript_collection=None,
                                  variant_tags_dict=None, basename: Optional[str] = None,
                                  grid_kwargs: Optional[dict] = None,
                                  row_wrapper: Optional[Callable] = None) -> tuple[str, Iterator[str]]:
    """ row_wrapper: wraps the rows iterator, e.g. so a Celery task can report progress per row -
        the file iterator yields a chunk of rows at a time so is no use for counting """

    if grid_kwargs is None:
        grid_kwargs = {}
    else:
        grid_kwargs = grid_kwargs.copy()

    if export_type == 'vcf':
        # ExportVariantGrid emits genome build contig order, which is what the header declares
        grid_kwargs["af_show_in_percent"] = False

    extra_filters = request.GET.get("extra_filters")
    grid = ExportVariantGrid(request, node, extra_filters, **grid_kwargs)

    if basename is None:
        basename = get_node_export_basename(node)
    sample_ids = node.get_sample_ids_with_genotype()
    items = grid.iter_export_rows(grid.apply_filters(grid.get_initial_queryset()))

    if canonical_transcript_collection:
        basename += "_" + get_canonical_transcript_collection_filename_part(canonical_transcript_collection)
        items = _replace_transcripts_iterator(grid, canonical_transcript_collection, items)

    tag_stale_date = node.analysis.variant_tag_stale_date
    items = format_items_iterator(items, variant_tags_dict, tag_stale_date=tag_stale_date)
    if row_wrapper:
        items = row_wrapper(items)

    csv_columns = grid.csv_columns()

    if export_type == 'csv':
        file_iterator = grid_export_csv(csv_columns, items)
    elif export_type == 'vcf':
        genome_build = node.analysis.genome_build
        values_qs = Sample.objects.filter(id__in=sample_ids).values_list("id", "name")
        sample_names_by_id = dict(values_qs)
        file_iterator = _grid_export_vcf(genome_build, csv_columns, items, sample_ids, sample_names_by_id)
    else:
        raise ValueError(f"unknown export type: '{export_type}'")

    filename = f"{basename}.{export_type}"
    return filename, file_iterator


def _filename_part(text: str) -> str:
    return re.sub(r"\W+", "_", text).strip("_")


def get_canonical_transcript_collection_filename_part(ctc: CanonicalTranscriptCollection) -> str:
    """ 'canonical_<name>' so the file can't be mistaken for the plain export - name is the collection's
        description, else its source file without directory or extensions (eg 'MedEx.GeneTable.tsv' -> 'MedEx') """
    name = ctc.description or os.path.basename(ctc.filename).split(".", 1)[0]
    return "_".join(filter(None, ["canonical", _filename_part(name)]))


def get_node_export_basename(node: AnalysisNode) -> str:
    """ Short enough to survive Windows path limits once it lands in a downloads folder - the analysis pk,
        node pk and version keep it unique; the node name (or class when unnamed) says what it is.
        A live-data node's rows depend on data that changes under it, so each source's version is appended
        (eg 'vzcc1.42' for zygosity count collection 1 at data version 42) to say which state the file reflects """
    if node.name:
        label = _filename_part(node.name)
    else:
        label = node.get_node_class_label()
    name_parts = [label]
    if samples := node.get_samples():
        if len(samples) == 1:
            name_parts.append(_filename_part(samples[0].name))
    name_parts += [f"a{node.analysis.pk}", f"n{node.pk}", f"v{node.version}"]
    for source_key, data_version in sorted(node.live_data_sources.items()):
        source_label = re.sub(r"\W", "", source_key)
        name_parts.append(f"{source_label}.{data_version}")
    return "_".join(name_parts)


def _get_copy_number_formats(sample_ids) -> list[tuple[int, str]]:
    """ (sample id, the VCF key its copy number came from) for the exported samples that have one.
        The samples in one export can come from VCFs that disagree on the key, so every key present
        goes in FORMAT and a sample writes '.' under the ones that aren't its own """
    values_qs = Sample.objects.filter(id__in=sample_ids, vcf__copy_number_field__isnull=False) \
                              .values_list("id", "vcf__copy_number_field")
    return sorted(values_qs)


def _grid_export_vcf(genome_build, csv_columns, items, sample_ids, sample_names_by_id) -> Iterator[str]:
    samples = [sample_names_by_id[s_id] for s_id in sample_ids]

    use_accession = False
    info_dict = _get_vcf_info_dict(csv_columns)
    copy_number_formats = _get_copy_number_formats(sample_ids)
    copy_number_keys = sorted({field for _sample_id, field in copy_number_formats})
    # The export carries fusions (@see ExportVariantGrid.export_contigs), so declare the contig they
    # are written on or the file won't re-import
    header_lines = get_vcf_header_from_contigs(genome_build, info_dict, samples, use_accession=use_accession,
                                               include_gene_level=True,
                                               extra_formats=_copy_number_format_lines(copy_number_keys))

    pseudo_buffer = StashFile()
    writer = VCFWriter(pseudo_buffer, header_lines)
    yield pseudo_buffer.value  # header

    copy_number_by_sample = dict(copy_number_formats)
    for i, obj in enumerate(items, start=1):
        chrom, pos, vcf_id, ref, alt, info, fmt, sample_calls = \
            _grid_item_to_vcf_row(info_dict, obj, sample_ids, samples, use_accession=use_accession,
                                  copy_number_by_sample=copy_number_by_sample,
                                  copy_number_keys=copy_number_keys)
        writer.write_record(chrom, pos, ref, alt, vcf_id=vcf_id, info=info, fmt=fmt, sample_calls=sample_calls)
        if i % EXPORT_ROWS_PER_CHUNK == 0:
            yield pseudo_buffer.value
    if remaining := pseudo_buffer.value:
        yield remaining


def _get_column_vcf_info():
    columns = [c.column for c in COLUMN_VCF_INFO]
    variant_column_by_name = dict(
        VariantGridColumn.objects.filter(pk__in=columns).values_list("grid_column_name", "variant_column")
    )
    column_vcf_info = {}
    for c in COLUMN_VCF_INFO:
        if variant_column := variant_column_by_name.get(c.column):
            column_vcf_info[variant_column] = {
                "column__variant_column": variant_column,
                "info_id": c.info_id,
                "number": c.number,
                "type": c.type.label,
                "description": c.description,
            }
    return column_vcf_info


def _get_vcf_info_dict(csv_columns):
    column_vcf_info = _get_column_vcf_info()

    info_dict = {}
    for c in csv_columns:
        name = c['name']
        col_info = column_vcf_info.get(name)
        if col_info:
            if col_info['number'] is None:
                col_info['number'] = '.'

            info_id = col_info['info_id']
            info_dict[info_id] = col_info
    return info_dict


VCF_INFO_REPLACE = {
    ";": ",:",  # semi-colon used as INFO delimiter
    ",": "|",  # commas forbidden except as list
}

VCF_SAMPLE_FORMAT = ['GT', 'AD', 'AF', 'PL', 'DP', 'GQ']
COPY_NUMBER_FORMAT_DESCRIPTIONS = {
    "CN": "Copy number",
    "SM": "Linear copy ratio over the segment",
    "FC": "Fold change over the segment",
    "NDC": "Normalized depth of coverage",
}


def _copy_number_format_lines(copy_number_keys: list[str]) -> list[str]:
    return [f'##FORMAT=<ID={key},Number=1,Type=Float,'
            f'Description="{COPY_NUMBER_FORMAT_DESCRIPTIONS.get(key, key)}">'
            for key in copy_number_keys]


def _vcf_info_encode(val):
    if isinstance(val, str):
        for old, new in VCF_INFO_REPLACE.items():
            val = val.replace(old, new)
    return val


def _format_sample_value(value):
    """ Mirror how the value is rendered in a sample column ('.' for missing) """
    if value is None:
        return "."
    return str(value)


def _format_sample_call(gt, ad, af, pl, dp, gq, copy_numbers=()) -> str:
    # GT leads whenever present; the remaining fields follow VCF_SAMPLE_FORMAT order, then one value
    # per copy number key any exported sample uses
    parts = [gt] if gt else []
    parts.extend(_format_sample_value(v) for v in (ad, af, pl, dp, gq))
    parts.extend(_format_sample_value(v) for v in copy_numbers)
    return ":".join(parts)


def _grid_item_to_vcf_row(info_dict, obj, sample_ids, sample_names, use_accession=True,
                          copy_number_by_sample=None, copy_number_keys=()):
    if use_accession:
        chrom = obj.get("locus__contig__refseq_accession", ".")
    else:
        chrom = obj.get("locus__contig__name", ".")

    pos = obj.get("locus__position", ".")
    vcf_id = obj.get("variantannotation__dbsnp_rs_id")
    if vcf_id is None:
        vcf_id = "."
    ref = obj.get("locus__ref__seq", ".")
    alt = obj.get("alt__seq", ".")

    info = {}
    for info_id, data in info_dict.items():
        col = data['column__variant_column']
        if val := obj.get(col):
            info[info_id] = _vcf_info_encode(val)

    fmt = None
    sample_calls = None
    if sample_ids:
        fmt = ':'.join(list(VCF_SAMPLE_FORMAT) + list(copy_number_keys))
        copy_number_by_sample = copy_number_by_sample or {}
        sample_calls = []
        for sample_id in sample_ids:
            sample_prefix = f"sample_{sample_id}_samples"
            ad = obj[f"{sample_prefix}_allele_depth"]
            zygosity = obj[f"{sample_prefix}_zygosity"]
            gt = Zygosity.get_genotype_from_expanded_zygosity(zygosity)
            dp = obj[f"{sample_prefix}_read_depth"]
            af = obj[f"{sample_prefix}_allele_frequency"]
            # GQ/PL/FT are optional now
            pl = obj.get(f"{sample_prefix}_phred_likelihood", ".")
            gq = obj.get(f"{sample_prefix}_genotype_quality", ".")
            # A value only under this sample's own key, so a CNV VCF round-trips its copy number
            sample_key = copy_number_by_sample.get(sample_id)
            copy_numbers = [obj.get(f"{sample_prefix}_copy_number") if key == sample_key else None
                            for key in copy_number_keys]
            sample_calls.append(_format_sample_call(gt, ad, af, pl, dp, gq, copy_numbers))

    return chrom, pos, vcf_id, ref, alt, info or None, fmt, sample_calls


def _summarise_tags_global(tags_global: str, stale_cutoff: Optional[str]) -> str:
    """ tags_global entries are 'tag:date:resolved' - see get_variantgrid_extra_annotate. A tag id can
        itself contain a colon, so the two trailing fields come off the end.
        stale_cutoff: ISO date - events on/after it count as fresh (None = no fresh counts) """
    totals = Counter()
    fresh = Counter()
    resolved = Counter()
    for entry in tags_global.split("|"):
        entry, sep, resolved_marker = entry.rpartition(":")
        if not sep:  # rpartition puts a separator-less entry in the tail
            entry, resolved_marker = resolved_marker, ""
        tag, sep, entry_date = entry.rpartition(":")
        if not sep:
            tag, entry_date = entry_date, ""
        totals[tag] += 1
        if resolved_marker:
            resolved[tag] += 1
        if entry_date and (stale_cutoff is None or entry_date >= stale_cutoff):
            fresh[tag] += 1

    summarised_tags = []
    for tag, count in sorted(totals.items(), key=operator.itemgetter(1), reverse=True):
        summary = f"{tag} x {count}" if count > 1 else tag
        if stale_cutoff is not None and (count > 1 or fresh[tag] < count):
            summary += f" ({fresh[tag]} fresh)"
        if resolved[tag]:
            summary += f" ({resolved[tag]} resolved)"
        summarised_tags.append(summary)
    return ", ".join(summarised_tags)


def format_items_iterator(items, variant_tags_dict: Optional[dict] = None, tag_stale_date=None):
    """ A few things are done in JS formatters, e.g. tags
        We can't just add tags via node queryset (in monkey patch func above) as we'll get an issue with
        tacked on zygosity columns etc not being in GROUP BY or aggregate func. So, just patch items via iterator

        variant_tags_dict: key = variant_id, value = tags (for this analysis)
        tag_stale_date: the analysis' variant_tag_stale_date - when set, tags_global gains fresh counts,
                        e.g. 'Artefact x 5 (2 fresh)' """

    if variant_tags_dict is None:
        variant_tags_dict = {}

    stale_cutoff = tag_stale_date.date().isoformat() if tag_stale_date else None
    for item in items:
        # Either column is only here when the collection being exported shows it
        if tags_global := item.get("tags_global"):
            item["tags_global"] = _summarise_tags_global(tags_global, stale_cutoff)

        if tags := variant_tags_dict.get(item.get("id")):
            item["tags"] = tags
        yield item


def _replace_transcripts_iterator(grid, ctc: CanonicalTranscriptCollection, items):
    """ Overwrite the representative ('pick') variantannotation__ values with the canonical transcript ones.

        Transcript rows are looked up in batches of variant IDs taken off the streamed items, so we hit the
        (version, variant, transcript_version) index directly rather than re-running the node queryset as an
        'IN' subquery, and only hold one batch in RAM """

    variant_transcript_annotation_variant_id_field = "variant_id"

    # Work out what fields
    transcript_replace_fields = {variant_transcript_annotation_variant_id_field: "id"}

    transcript_fields = set(get_model_fields(VariantTranscriptAnnotation, ignore_fields=["id", "version", "variant"]))
    annotation_prefix = "variantannotation__"
    annotation_prefix_len = len(annotation_prefix)
    for rc in grid.export_columns():
        f = rc.name
        if f.startswith(annotation_prefix):
            suffix = f[annotation_prefix_len:]
            tf = suffix.split("__", 1)[0]
            if tf in transcript_fields:
                transcript_replace_fields[suffix] = f
    # The replaced values go through the same renderers the export rows they overwrite did
    replaced_columns = [rc for rc in grid.export_columns() if rc.name in set(transcript_replace_fields.values())]

    # We only need things from VariantTranscriptAnnotation - so join there directly
    version = grid.node.analysis.annotation_version.variant_annotation_version
    ct_qs = ctc.canonicaltranscript_set
    transcript_versions = ct_qs.values_list("transcript_version", flat=True)

    def _transcript_items_by_id(variant_ids: list[int]) -> dict[int, dict]:
        vta_qs = VariantTranscriptAnnotation.objects.filter(version=version, variant__in=variant_ids,
                                                           transcript_version__in=transcript_versions)

        def transcript_items():
            for transcript_data in vta_qs.values(*transcript_replace_fields.keys()):
                transcript_item = {}
                for before, after in transcript_replace_fields.items():
                    transcript_item[after] = transcript_data[before]
                yield transcript_item

        return {item["id"]: item
                for item in grid.render_export_rows(transcript_items(), columns=replaced_columns)}

    # Loop through items and changeroo
    for batch in batched(items, TRANSCRIPT_REPLACE_BATCH_SIZE):
        transcript_items_by_id = _transcript_items_by_id([item["id"] for item in batch])
        for item in batch:
            if transcript_data := transcript_items_by_id.get(item["id"]):
                item.update(transcript_data)
            yield item
