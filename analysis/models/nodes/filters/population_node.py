import operator
from functools import reduce
from typing import Optional

from auditlog.registry import auditlog
from cache_memoize import cache_memoize
from django.db import models
from django.db.models.deletion import CASCADE
from django.db.models.query_utils import Q

from analysis.enums import GroupOperation
from analysis.models.nodes.analysis_node import AnalysisNode
from analysis.models.nodes.node_audit_log_mixin import NodeAuditLogMixin
from analysis.models.nodes.node_display import NodeChip, NodeIcon
from annotation.enums import Pathogenicity
from annotation.models.models import VariantAnnotation
from classification.models.classification import Classification
from library.constants import MINUTE_SECS
from patients.enums import GnomADPopulation, SimpleZygosity
from snpdb.enums import ClinicalSignificance
from snpdb.models import VariantZygosityCountCollection


class PopulationNode(AnalysisNode):
    EVERYTHING = 100.0  # Percent
    percent = models.FloatField(default=EVERYTHING)
    group_operation = models.CharField(max_length=1, choices=GroupOperation.choices, default=GroupOperation.ANY)
    # highest in gnomAD - for diff groups see PopulationNodeGnomADPopulation below
    gnomad_af = models.BooleanField(default=True)
    gnomad_popmax_af = models.BooleanField(default=False)
    gnomad_fafmax_faf95_max = models.BooleanField(default=False)
    gnomad_fafmax_faf99_max = models.BooleanField(default=False)
    gnomad_ac_max = models.IntegerField(null=True, blank=True)
    gnomad_hom_alt_max = models.IntegerField(null=True, blank=True)
    gnomad_hemi_count_max = models.IntegerField(null=True, blank=True)
    show_gnomad_filtered = models.BooleanField(default=True)
    af_1kg = models.BooleanField(default=False)
    af_uk10k = models.BooleanField(default=False)
    topmed_af = models.BooleanField(default=False)
    zygosity = models.CharField(max_length=1, choices=SimpleZygosity.choices, default=SimpleZygosity.NON_REF_CALL)
    use_internal_counts = models.BooleanField(default=False)
    max_samples = models.IntegerField(null=True, blank=True)
    internal_percent = models.FloatField(default=EVERYTHING)
    keep_internally_classified_pathogenic = models.BooleanField(default=True)
    keep_clinvar_pathogenic = models.BooleanField(default=True)

    @property
    def keeps_pathogenic(self) -> bool:
        return self.keep_internally_classified_pathogenic or self.keep_clinvar_pathogenic

    @property
    def filtering_by_population(self):
        return self.percent != self.EVERYTHING

    @property
    def population_database_fields(self) -> list[str]:
        fields = ["gnomad_af", "gnomad_popmax_af", "af_1kg", "af_uk10k", "topmed_af"]
        if self.has_filtering_allele_frequency:
            fields += ["gnomad_fafmax_faf95_max", "gnomad_fafmax_faf99_max"]
        return fields

    @property
    def has_filtering_allele_frequency(self) -> bool:
        try:
            return self.analysis.annotation_version.variant_annotation_version.gnomad_major_version >= 4
        except AttributeError:
            return False

    # Max count field on the node -> VariantAnnotation column it caps (a variant gnomAD doesn't count is kept)
    GNOMAD_COUNT_MAX_FIELDS = {
        "gnomad_ac_max": "gnomad_ac",
        "gnomad_hom_alt_max": "gnomad_hom_alt",
        "gnomad_hemi_count_max": "gnomad_hemi_count",
    }
    GNOMAD_COUNT_LABELS = {
        "gnomad_ac_max": "gnomAD allele count",
        "gnomad_hom_alt_max": "gnomAD hom alt",
        "gnomad_hemi_count_max": "gnomAD hemizygous",
    }

    def _gnomad_count_maxes(self) -> dict[str, int]:
        return {field: value for field in self.GNOMAD_COUNT_MAX_FIELDS
                if (value := getattr(self, field)) is not None}

    def modifies_parents(self):
        return any([self.filtering_by_population, self.use_internal_counts,
                    self._gnomad_count_maxes(), not self.show_gnomad_filtered])

    def _filters_on_gnomad(self) -> bool:
        if self._gnomad_count_maxes():
            return True
        if not self.filtering_by_population:
            return False
        gnomad_fields = [f for f in self.population_database_fields if f.startswith("gnomad")]
        if any(getattr(self, f) for f in gnomad_fields):
            return True
        return bool(self.pk) and self.populationnodegnomadpopulation_set.exists()

    def get_warnings(self) -> list[str]:
        warnings = super().get_warnings()
        vav = self.analysis.annotation_version.variant_annotation_version
        if vav.gnomad_lacks_ref_swaps and self._filters_on_gnomad():
            if vav.backfilled_gnomad_ref_swaps:
                fix = "Annotation versions using gnomAD 4.1.t2t_liftover_ref_swaps have them."
            else:
                fix = "This annotation version gets them once an admin has run its gnomAD backfill."
            warnings.append(
                f"gnomAD on {vav.genome_build} ({vav.gnomad}) is lifted over from GRCh38, which drops sites "
                f"where the {vav.genome_build} reference carries a different allele from GRCh38. Variants there have "
                f"no gnomAD frequency, so this node keeps them as rare - though many are common. {fix}"
            )
        return warnings

    def _population_database_columns(self) -> list[str]:
        """ VariantAnnotation columns the frequency cutoff is applied to """
        columns = [field for field in self.population_database_fields if getattr(self, field)]
        if self.pk:
            for gnomad_pop in self.populationnodegnomadpopulation_set.all():
                columns.append(VariantAnnotation.get_gnomad_population_field(gnomad_pop.population))
        return columns

    def _has_common_variants(self) -> bool:
        """ The common partition only holds variants above 5% in gnomAD, which ANY removes. ALL keeps one that is
            missing or below the cutoff in another database, so it can only skip the partition with one database.
            What keep_internally_classified_pathogenic / keep_clinvar_pathogenic keep is never stored in it
            (@see snpdb.common_variants) """
        rare_only = (self.gnomad_af or self.gnomad_popmax_af) and self.percent <= 5
        if rare_only and self.group_operation != GroupOperation.ANY:
            rare_only = len(self._population_database_columns()) == 1
        return not rare_only

    def _get_kwargs_for_parent_annotation_kwargs(self, common_variants=None, **kwargs):
        node_kwargs = {}
        if not (common_variants or self._has_common_variants()):
            node_kwargs["common_variants"] = False
        return node_kwargs

    def _get_live_data_sources(self) -> dict[str, int]:
        """ The internal counts are the global zygosity collection, which every VCF import/delete rewrites.
            The gnomAD/annotation filters are pinned to the annotation version so contribute nothing """
        if self.use_internal_counts:
            vzcc = VariantZygosityCountCollection.get_global_germline_counts()
            return {vzcc.live_source_key: vzcc.data_version}
        return {}

    def get_live_data_notes(self) -> list[str]:
        notes = super().get_live_data_notes()
        if self.use_internal_counts:
            notes.append("Uses live internal frequency counts (updated with each VCF import)")
        return notes

    def _get_annotation_kwargs_for_node(self, **kwargs) -> dict:
        annotation_kwargs = super()._get_annotation_kwargs_for_node(**kwargs)
        if self.use_internal_counts:
            vzcc = VariantZygosityCountCollection.get_global_germline_counts()
            annotation_kwargs.update(vzcc.get_annotation_kwargs(**kwargs))
        return annotation_kwargs

    def _get_node_q(self) -> Optional[Q]:
        and_q = []
        if self.filtering_by_population:
            if population_databases := self._population_database_columns():
                # The group operation is backwards from what you may expect, as the widget takes MAX
                # but we are filtering for NULL or less than
                # ANY - remove if frequency is above cutoff in any database (much more strict).
                # ALL - Only remove if frequency is above cutoff in all databases.
                # Note: ALL retains variants with a missing entry from any database
                OPERATIONS = {  # These are opposite of normal GroupOperation
                    GroupOperation.ALL: operator.or_,
                    GroupOperation.ANY: operator.and_,
                }
                group_operation = OPERATIONS[GroupOperation(self.group_operation)]
                max_allele_frequency = self.percent / 100
                filters = []
                for field in population_databases:
                    q_isnull = Q(**{f"variantannotation__{field}__isnull": True})
                    q_max_value = Q(**{f"variantannotation__{field}__lte": max_allele_frequency})
                    filters.append(q_isnull | q_max_value)

                and_q.append(reduce(group_operation, filters))

        for field, max_count in self._gnomad_count_maxes().items():
            column = self.GNOMAD_COUNT_MAX_FIELDS[field]
            q_lte = Q(**{f"variantannotation__{column}__lte": max_count})
            q_null = Q(**{f"variantannotation__{column}__isnull": True})
            and_q.append(q_lte | q_null)

        if not self.show_gnomad_filtered:
            q_gnomad_filtered = Q(variantannotation__gnomad_filtered=False)
            q_gnomad_filtered_null = Q(variantannotation__gnomad_filtered__isnull=True)
            and_q.append(q_gnomad_filtered | q_gnomad_filtered_null)

        if and_q:
            q = reduce(operator.and_, and_q)
        else:
            q = None
        return q

    def _get_node_arg_q_dict(self) -> dict[Optional[str], dict[str, Q]]:
        node_arg_q_dict = {}

        and_q = []

        if self.use_internal_counts:
            # Internal count filters use filtered relations - so we ideally want to apply against them to reduce the
            # number of joins. However, if keeps_pathogenic we need to apply them with
            # an OR - so need to put into the standard node_arg_q_dict[None] later

            vzcc = VariantZygosityCountCollection.get_global_germline_counts()
            # Max germline can be applied either by percent or from max_samples and zygosity = NON_REF
            max_germline_list = []
            if self.max_samples is not None:
                if self.zygosity == SimpleZygosity.NON_REF_CALL:
                    max_germline_list.append(self.max_samples)
                else:
                    if self.zygosity == SimpleZygosity.ANY_CALL:
                        column = vzcc.any_call_counts_alias
                    elif self.zygosity == SimpleZygosity.HET:
                        column = vzcc.het_alias
                    elif self.zygosity == SimpleZygosity.HOM_ALT:
                        column = vzcc.hom_alias
                    else:
                        msg = f"Unknown SimpleZygosity {self.zygosity}"
                        raise ValueError(msg)

                    less_than = Q(**{column + "__lte": self.max_samples})
                    is_null = Q(**{column + "__isnull": True})

                    q = less_than | is_null
                    if self.keeps_pathogenic:
                        and_q.append(q)
                    else:
                        node_arg_q_dict[column] = {str(q): q}

            if self.internal_percent != self.EVERYTHING:
                max_samples_from_percent = int(self.num_samples_for_build * (self.internal_percent / 100))
                # Min of 1 - so don't filter out self if only copy!
                max_samples_from_percent = max(max_samples_from_percent, 1)
                max_germline_list.append(max_samples_from_percent)

            if max_germline_list:
                max_germline = min(max_germline_list)
                less_than = Q(**{vzcc.non_ref_call_alias + "__lte": max_germline})
                is_null = Q(**{vzcc.non_ref_call_alias + "__isnull": True})
                q = less_than | is_null
                if self.keeps_pathogenic:
                    and_q.append(q)
                else:
                    node_arg_q_dict[vzcc.non_ref_call_alias] = {str(q): q}

        if node_q := self._get_node_q():
            and_q.append(node_q)

        if and_q:
            or_q = [reduce(operator.and_, and_q)]
            if self.keep_internally_classified_pathogenic:
                parent = self.get_single_parent()
                classified_variant_ids = self._get_parent_classified_variant_ids(parent)
                or_q.append(Q(pk__in=classified_variant_ids))
            if self.keep_clinvar_pathogenic:
                or_q.append(Q(clinvar__highest_pathogenicity__gte=Pathogenicity.LIKELY_PATHOGENIC))

            q = reduce(operator.or_, or_q)
            node_arg_q_dict[None] = {str(q): q}

        return node_arg_q_dict

    @staticmethod
    @cache_memoize(5 * MINUTE_SECS, args_rewrite=lambda p: (p.pk, p.version))
    def _get_parent_classified_variant_ids(parent) -> list:
        """ Uses parent pk/version so can be shared with siblings. Doesn't use exclude as that ended up being slow """
        qs = parent.get_queryset()
        path_and_likely_path = [ClinicalSignificance.LIKELY_PATHOGENIC, ClinicalSignificance.PATHOGENIC]
        q_classified = Classification.objects.published_variant_q(parent.analysis.user, parent.analysis.genome_build,
                                                                    clinical_significance_list=path_and_likely_path)
        qs = qs.filter(q_classified)
        return list(qs.values_list("pk", flat=True))

    def _get_method_summary(self):
        if self.modifies_parents():
            filters = []
            max_allele_frequency = self.percent / 100
            for field in self.population_database_fields:
                if getattr(self, field):
                    filters.append(f'{field} <= {max_allele_frequency:g}')

            for gnomad_pop in self.populationnodegnomadpopulation_set.all():
                field = VariantAnnotation.get_gnomad_population_field(gnomad_pop.population)
                filters.append(f'{field} <= {max_allele_frequency:g}')

            for field, max_count in self._gnomad_count_maxes().items():
                filters.append(f"{self.GNOMAD_COUNT_MAX_FIELDS[field]} <= {max_count}")

            if not self.show_gnomad_filtered:
                filters.append("Removing gnomAD filtered")

            method_summary = ', '.join(filters)
        else:
            method_summary = "Set to 100% - No filtering applied"

        return method_summary

    def get_node_name(self):
        ops = []
        if self.filtering_by_population:
            ops.append(f"<= {self.percent:g}%")
        for field, max_count in self._gnomad_count_maxes().items():
            ops.append(f"<= {max_count} {self.GNOMAD_COUNT_LABELS[field]}")

        if self.use_internal_counts:
            internal_filter_ops = []
            if self.internal_percent != self.EVERYTHING:
                internal_filter_ops.append(f"{self.internal_percent:g}%")
            if self.max_samples is not None:
                zygosity = self.get_zygosity_display()
                max_samples_desc = f"<= {self.max_samples} samples ({zygosity})"
                internal_filter_ops.append(max_samples_desc)
            if internal_filter_ops:
                ops.append("Internal DB:")
                ops.extend(internal_filter_ops)

        if ops:
            name = '\n'.join(ops)
        else:
            name = ''
        return name

    POPULATION_DATABASE_SHORT_LABELS = {
        "gnomad_af": "gnomAD",
        "gnomad_popmax_af": "gnomAD popmax",
        "af_1kg": "1KG",
        "af_uk10k": "UK10K",
        "topmed_af": "TOPMed",
        "gnomad_fafmax_faf95_max": "gnomAD FAF95",
        "gnomad_fafmax_faf99_max": "gnomAD FAF99",
    }

    def get_node_chips(self) -> list[NodeChip]:
        """ Which frequencies the threshold in the name is applied to """
        chips = super().get_node_chips()
        if self.filtering_by_population:
            max_allele_frequency = self.percent / 100
            for field in self.population_database_fields:
                if getattr(self, field):
                    chips.append(NodeChip(text=self.POPULATION_DATABASE_SHORT_LABELS[field],
                                          title=f"{field} ≤ {max_allele_frequency:g}"))
            if self.pk:
                for gnomad_pop in self.populationnodegnomadpopulation_set.all():
                    population = gnomad_pop.get_population_display()
                    chips.append(NodeChip(text=gnomad_pop.population,
                                          title=f"gnomAD {population} ≤ {max_allele_frequency:g}"))
        if not self.show_gnomad_filtered:
            chips.append(NodeChip(text="no gnomAD filtered", title="Removing variants gnomAD flags as filtered"))
        return chips

    @staticmethod
    def get_help_text() -> str:
        return "Filter on population frequencies in public databases (gnomAD/1KG/UK10K/TopMed) " \
               "or number of samples in this database"

    def save_clone(self):
        gnomad_pops = list(self.populationnodegnomadpopulation_set.all())
        copy = super().save_clone()
        for g_pop in gnomad_pops:
            copy.populationnodegnomadpopulation_set.create(population=g_pop.population)
        return copy

    @staticmethod
    def get_node_class_label():
        return "Population"

    @classmethod
    def get_node_class_icon(cls) -> NodeIcon:
        return NodeIcon(symbol="node-icon-population")


class PopulationNodePreset(models.Model):
    """ A Population node editor preset (#2605). Frequency lines for PM2 are lab policy - they depend on mode of
        inheritance, penetrance and severity, and labs revise them - so they are rows seeded by migration and edited
        in Django admin, rather than published calibrations held in code like the Effect node's. """
    name = models.CharField(max_length=100, unique=True)  # the dropdown option, leading with the criterion
    description = models.TextField(blank=True)  # why these lines - shown with a summary of what the preset sets
    sort_order = models.IntegerField(default=0)
    enabled = models.BooleanField(default=True)
    percent = models.FloatField(default=PopulationNode.EVERYTHING)
    gnomad_af = models.BooleanField(default=False)
    gnomad_popmax_af = models.BooleanField(default=False)
    gnomad_fafmax_faf95_max = models.BooleanField(default=False, help_text="Only applied on gnomAD v4+")
    gnomad_fafmax_faf99_max = models.BooleanField(default=False, help_text="Only applied on gnomAD v4+")
    gnomad_ac_max = models.IntegerField(null=True, blank=True)
    gnomad_hom_alt_max = models.IntegerField(null=True, blank=True)
    gnomad_hemi_count_max = models.IntegerField(null=True, blank=True)
    keep_internally_classified_pathogenic = models.BooleanField(default=True)
    keep_clinvar_pathogenic = models.BooleanField(default=True)

    # The PopulationNode fields a preset sets - the gnomAD frequency lines a PM2 policy is written in. The rest of the
    # node (zygosity, internal counts, 1kg/UK10K/TOPMed) is deliberately not a preset's to decide. Each must be
    # declared the same way on both models; test_node_presets checks they haven't drifted.
    NODE_FIELDS = ("percent", "gnomad_af", "gnomad_popmax_af", "gnomad_fafmax_faf95_max", "gnomad_fafmax_faf99_max",
                   "gnomad_ac_max", "gnomad_hom_alt_max", "gnomad_hemi_count_max",
                   "keep_internally_classified_pathogenic", "keep_clinvar_pathogenic")

    class Meta:
        ordering = ("sort_order", "name")

    def __str__(self):
        return self.name


class PopulationNodeGnomADPopulation(NodeAuditLogMixin, models.Model):
    population_node = models.ForeignKey(PopulationNode, on_delete=CASCADE)
    population = models.CharField(max_length=3, choices=GnomADPopulation.choices)

    def _get_node(self):
        return self.population_node

    def __str__(self):
        return f"PopNode {self.population_node_id}: {self.get_population_display()}"


auditlog.register(PopulationNode)
auditlog.register(PopulationNodeGnomADPopulation)
