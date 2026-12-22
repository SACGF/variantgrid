"""
Cohorts and packed genotypes. Cohort orders a set of Samples (every VCF has one automatically; custom
cohorts pick across VCFs, sub-cohorts share a parent's packing); CohortSample carries the packed
index; CohortGenotypeCollection is one partition table per (cohort, version) - split into a common and
an uncommon side by CohortGenotypeCommonFilterVersion - and CohortGenotype is one row per variant
with every sample packed into arrays and the samples_zygosity string. Membership changes go through
Cohort.set_samples (one version bump); query genotypes with CohortGenotypeCollection.get_annotation_kwargs
and get_zygosity_q. The build task is snpdb/tasks/cohort_genotype_tasks.py; the named family
structures over a Cohort (Trio, Quad, Duo) are in models_family.py.
"""
import logging
from functools import cached_property
from typing import Optional, Union

import celery
from django.contrib.auth.models import Group, User
from django.contrib.postgres.fields.array import ArrayField
from django.core.exceptions import PermissionDenied
from django.db import models
from django.db.models import QuerySet
from django.db.models.deletion import CASCADE, DO_NOTHING, PROTECT
from django.db.models.expressions import F, Value
from django.db.models.query_utils import FilteredRelation, Q
from django.db.models.signals import post_delete, pre_delete
from django.dispatch.dispatcher import receiver
from django.shortcuts import get_object_or_404
from django.urls.base import reverse
from guardian.shortcuts import get_objects_for_user
from model_utils.models import TimeStampedModel

from library.django_utils import SortByPKMixin
from library.django_utils.data_archive_mixin import DataArchivedError, DataArchiveMixin
from library.django_utils.database_utils import get_active_backend_pids, signal_backends
from library.django_utils.django_partition import RelatedModelsPartitionModel
from library.django_utils.django_postgres import PostgresRealField
from library.django_utils.guardian_permissions_mixin import GuardianPermissionsAutoInitialSaveMixin
from library.guardian_utils import DjangoPermission
from library.preview_request import PreviewKeyValue, PreviewModelMixin
from library.unit_percent import convert_from_percent_to_unit
from library.utils import invert_dict
from library.utils.json_utils import canonical_filter_key
from patients.enums import Zygosity
from patients.models.has_phenotype_description_mixin import HasPhenotypeDescriptionMixin
from snpdb.enums import CohortGenotypeCollectionType, ImportStatus, ProcessingStatus
from snpdb.models.models_genome import GenomeBuild
from snpdb.models.models_variant import Variant, VariantCollection
from snpdb.models.models_vcf import VCF, Sample


class Cohort(GuardianPermissionsAutoInitialSaveMixin, PreviewModelMixin, SortByPKMixin,
             HasPhenotypeDescriptionMixin, TimeStampedModel):
    """ Cohort - a collection of samples

        We pack data from all of the samples (zygosity, allele_depth, read_depth, genotype_quality, phred_likelihood) into 1 row
        for quicker group level queries without joins to all of the sample table partitions.

        * We create cohort automatically for a VCF
        * You can also create a cohort from samples from different VCF files
            - This is done in SQL in snpdb.tasks.cohort_genotype_tasks.cohort_count_task

        Data is stored in CohortGenotype rows, which are partitioned by CohortGenotypeCollection """
    name = models.TextField()
    user = models.ForeignKey(User, null=True, on_delete=CASCADE)
    version = models.IntegerField(null=False, default=0)
    import_status = models.CharField(max_length=1, choices=ImportStatus.choices, default=ImportStatus.CREATED)
    genome_build = models.ForeignKey(GenomeBuild, on_delete=CASCADE)
    vcf = models.OneToOneField(VCF, null=True, on_delete=CASCADE)  # Will be NULL for custom Cohorts from multi-vcfs
    # Deal with parent_cohort delete in snpdb.signals.signal_handlers.pre_delete_cohort
    parent_cohort = models.ForeignKey("self", null=True, related_name="sub_cohort_set", on_delete=DO_NOTHING)
    sample_count = models.IntegerField(null=True)
    # The condition the cohort was assembled around, matched to OntologyTerms exactly as a Patient's is
    phenotype = models.TextField(null=True, blank=True)

    def save(self, *args, **kwargs):
        pheno_kwargs = HasPhenotypeDescriptionMixin.pop_kwargs(kwargs)
        super().save(*args, **kwargs)
        # Version-keyed caches (eg sub-cohort any-sample-called VariantCollection) FK to CohortVersion
        # with on_delete=CASCADE - ensure a row exists for the current version. increment_version()
        # calls save() so version bumps create new rows here too. @see issue #1551
        CohortVersion.objects.get_or_create(cohort=self, version=self.version)
        HasPhenotypeDescriptionMixin.save_phenotype(self, pheno_kwargs)

    def can_view(self, user_or_group: Union[User, Group]) -> bool:
        """ Also uses VCF permission """
        if self.vcf and self.vcf.can_view(user_or_group):
            return True
        return super().can_view(user_or_group)

    def can_write(self, user_or_group: Union[User, Group]) -> bool:
        """ Also uses VCF permission """
        if self.vcf and self.vcf.can_write(user_or_group):
            return True
        return super().can_write(user_or_group)

    @classmethod
    def filter_writable_for_user(cls, user, pks=None):
        """ Batch can_write - a cohort behind a VCF takes the VCF's permission """
        own = super().filter_writable_for_user(user, pks=pks)
        return cls._objects_for_pks(pks).filter(Q(vcf__in=VCF.filter_writable_for_user(user)) | Q(pk__in=own))

    @classmethod
    def preview_icon(cls) -> str:
        return "fa-solid fa-users"  # CohortNode wears this too - see get_node_class_icon

    @classmethod
    def preview_if_url_visible(cls) -> str:
        return "patients"

    @property
    def preview(self) -> 'PreviewData':
        extras = []
        if samples := PreviewKeyValue.count(Sample, self.sample_count):
            extras.append(samples)
        return self.preview_with(
            identifier=self.name,
            summary_extra=extras
        )

    @property
    def has_sample_columns(self) -> bool:
        if self.vcf:
            return self.vcf.has_sample_columns
        return True  # Created cohorts must contain genotype

    @property
    def has_genotype(self) -> bool:
        if self.vcf:
            return self.vcf.has_genotype
        return True

    @property
    def has_depth(self) -> bool:
        if self.vcf:
            return self.vcf.has_depth
        return True

    @property
    def data_archived(self) -> bool:
        """ True when underlying data is archived. Custom (multi-VCF) cohorts copy data
            into their own CGC at build time, so they aren't gated by parent VCF archive.
            Sub-cohorts inherit the archive state of their parent VCF cohort. """
        if self.vcf and self.vcf.data_archived:
            return True
        if self.parent_cohort and self.parent_cohort.data_archived:
            return True
        return False

    def increment_version(self):
        # Check if any samples not in parent cohort (can no longer be a sub cohort)
        if self.parent_cohort:
            my_samples = self.get_samples()
            parent_samples = self.parent_cohort.get_samples()
            if my_samples.exclude(pk__in=parent_samples).exists():
                self.parent_cohort = None  # No longer a sub cohort - needs genotype data of its own
                self.import_status = ImportStatus.CREATED

        self.version += 1
        self.sample_count = self.cohortsample_set.count()
        self.save()

        # Sub cohorts read the parent's CohortGenotype arrays, so keep the parent's indexes (#2155)
        if self.vcf is None and self.parent_cohort is None:
            self.set_sample_order_packed_indexes()

        self.delete_old_counts()

    def set_sample_order_packed_indexes(self):
        """ Custom cohorts pack their own genotypes in sample order (#325) """
        sample_ids = self.cohortsample_set.order_by("sample").values_list("sample_id", flat=True)
        self._set_packed_field_indexes({sample_id: i for i, sample_id in enumerate(sample_ids)})

    def set_parent_cohort(self, parent_cohort: 'Cohort'):
        """ Become a sub cohort - every sample must be in parent_cohort, whose genotype data this then reads """
        self.parent_cohort = parent_cohort
        self.import_status = parent_cohort.import_status
        self.save()
        self._set_packed_field_indexes(dict(parent_cohort.cohortsample_set.values_list(
            "sample_id", "cohort_genotype_packed_field_index")))

    def _set_packed_field_indexes(self, packed_index_by_sample_id: dict[int, int]) -> bool:
        """ Bulk update so it doesn't go through CohortSample.save() and bump the version again.
            Returns whether anything moved """
        cohort_samples = list(self.cohortsample_set.all())
        if all(cs.cohort_genotype_packed_field_index == packed_index_by_sample_id[cs.sample_id]
               for cs in cohort_samples):
            return False

        # packed fields are unique per cohort so need to move them sufficiently high to be able to rearrange
        highest_packed_index = max(cs.cohort_genotype_packed_field_index for cs in cohort_samples)
        highest_packed_index = max(highest_packed_index, *packed_index_by_sample_id.values())
        out_of_range = F("cohort_genotype_packed_field_index") + Value(highest_packed_index + 1)
        self.cohortsample_set.update(cohort_genotype_packed_field_index=out_of_range)
        for cs in cohort_samples:
            cs.cohort_genotype_packed_field_index = packed_index_by_sample_id[cs.sample_id]
        CohortSample.objects.bulk_update(cohort_samples, ["cohort_genotype_packed_field_index"])
        return True

    def delete_old_counts(self):
        qs = CohortGenotypeCollection.objects.filter(cohort=self, cohort_version__lt=self.version)
        building_qs = qs.filter(marked_for_deletion=False, celery_task__isnull=False,
                                collection_type=CohortGenotypeCollectionType.UNCOMMON)
        for cgc in building_qs:
            cgc.cancel_build()
        num_to_delete = qs.update(marked_for_deletion=True)
        if num_to_delete:
            task = delete_old_cohort_genotypes_task.si()
            task.apply_async()

    def add_sample(self, sample_id) -> 'CohortSample':
        if not self.cohortsample_set.filter(sample_id=sample_id).exists():
            sample_ids = list(self.get_cohort_samples().values_list("sample_id", flat=True))
            self.set_samples([*sample_ids, sample_id])
        return self.cohortsample_set.get(sample_id=sample_id)

    def set_samples(self, ordered_sample_ids: list[int]):
        """ Replace membership with ordered_sample_ids (in display order) under a single version bump.

            CohortGenotype packs every sample into fixed width arrays, so any membership change costs a
            full rebuild regardless of how many samples moved - edits are batched and committed in one go.
            Goes around CohortSample.save()/delete() as those bump the version per row. """
        sample_ids = list(dict.fromkeys(ordered_sample_ids))
        if not sample_ids:
            raise ValueError("A cohort needs at least one sample")
        sample_id_set = set(sample_ids)

        cohort_sample_by_sample_id = {cs.sample_id: cs for cs in self.cohortsample_set.all()}
        if removed_sample_ids := set(cohort_sample_by_sample_id) - sample_id_set:
            self.cohortsample_set.filter(sample_id__in=removed_sample_ids).delete()

        parent_packed_index = {}
        if self.parent_cohort:
            # Sub cohorts share the parent's packing so the parent's CohortGenotype rows stay usable
            parent_packed_index = dict(self.parent_cohort.cohortsample_set.values_list(
                "sample_id", "cohort_genotype_packed_field_index"))

        used_packed_indexes = {cs.cohort_genotype_packed_field_index
                               for sample_id, cs in cohort_sample_by_sample_id.items() if sample_id in sample_id_set}
        next_packed_index = max(used_packed_indexes, default=-1) + 1

        new_cohort_samples = []
        resorted_cohort_samples = []
        for sort_order, sample_id in enumerate(sample_ids):
            if cohort_sample := cohort_sample_by_sample_id.get(sample_id):
                if cohort_sample.sort_order != sort_order:
                    cohort_sample.sort_order = sort_order
                    resorted_cohort_samples.append(cohort_sample)
                continue

            packed_index = parent_packed_index.get(sample_id)
            if packed_index is None or packed_index in used_packed_indexes:
                while next_packed_index in used_packed_indexes:
                    next_packed_index += 1
                packed_index = next_packed_index
            used_packed_indexes.add(packed_index)
            new_cohort_samples.append(CohortSample(cohort=self, sample_id=sample_id,
                                                   cohort_genotype_packed_field_index=packed_index,
                                                   sort_order=sort_order))

        CohortSample.objects.bulk_create(new_cohort_samples)
        CohortSample.objects.bulk_update(resorted_cohort_samples, ["sort_order"])
        self.increment_version()

    def set_vcf_samples(self, vcf_samples: list[Sample]):
        """ A VCF cohort packs genotypes in VCF column order, so each sample's packed index and sort order is
            its column. A reload in place can add or reorder columns (#1191) - existing CohortSamples are
            updated rather than replaced, keeping the Trios/pedigrees/filters that point at them, and sub
            cohorts follow the new indexes as they read this cohort's genotype arrays (#2155).
            vcf_samples must include every sample already in the cohort. """
        packed_index_by_sample_id = {sample.pk: i for i, sample in enumerate(vcf_samples)}
        cohort_samples = list(self.cohortsample_set.all())
        if removed_sample_ids := {cs.sample_id for cs in cohort_samples} - set(packed_index_by_sample_id):
            raise ValueError(f"Cohort {self.pk}: existing sample ids {removed_sample_ids} missing from vcf_samples")

        # New samples are parked above every index in use, _set_packed_field_indexes then moves all to their column
        existing_sample_ids = {cs.sample_id for cs in cohort_samples}
        parked_index = len(vcf_samples) + max((cs.cohort_genotype_packed_field_index for cs in cohort_samples),
                                              default=0)
        new_cohort_samples = [CohortSample(cohort=self, sample_id=sample_id,
                                           cohort_genotype_packed_field_index=parked_index + i, sort_order=i)
                              for sample_id, i in packed_index_by_sample_id.items()
                              if sample_id not in existing_sample_ids]
        CohortSample.objects.bulk_create(new_cohort_samples)
        reindexed = self._set_packed_field_indexes(packed_index_by_sample_id)

        resorted_cohort_samples = [cs for cs in cohort_samples
                                   if cs.sort_order != packed_index_by_sample_id[cs.sample_id]]
        for cs in resorted_cohort_samples:
            cs.sort_order = packed_index_by_sample_id[cs.sample_id]
        CohortSample.objects.bulk_update(resorted_cohort_samples, ["sort_order"])

        if new_cohort_samples or reindexed or resorted_cohort_samples:
            for sub_cohort in self.sub_cohort_set.all():
                sub_cohort._set_packed_field_indexes(packed_index_by_sample_id)
            self.increment_version()

    def get_cohort_samples(self):
        return self.cohortsample_set.all().select_related("sample", "sample__vcf").order_by("sort_order")

    def get_samples(self) -> QuerySet[Sample]:
        """ In sample.pk order (consistent regardless of cohort samples order)
            This is different than get_samples_qs so that we have the option of caching it
        """
        return self.get_samples_qs()

    def get_samples_qs(self) -> QuerySet[Sample]:
        return Sample.objects.filter(cohortsample__cohort=self).order_by("pk")

    def get_sample_ids(self):
        return self.get_samples_qs().values_list("pk", flat=True)

    @property
    def is_sub_cohort(self):
        return self.parent_cohort is not None

    @cached_property
    def stats_filter_scope(self) -> dict:
        """ A sub cohort's CohortGenotype*Stats aggregate rows live on its parent's CGC, so their filter keys
            carry its samples - which also makes a changed sample set miss and recompute (#2311) """
        if self.is_sub_cohort:
            return {"sub_cohort_samples": list(self.get_sample_ids())}
        return {}

    def get_stats_filter_key(self) -> Optional[str]:
        """ The key of this cohort's raw aggregate stats row - None for a base cohort """
        return canonical_filter_key(self.stats_filter_scope)

    def get_base_cohort(self):
        """ Underlying cohort (ie deals with sub cohorts) """
        if self.is_sub_cohort:
            # recursion in case we ever decide to allow sub-sub cohorts
            cohort = self.parent_cohort.get_base_cohort()
        else:
            cohort = self
        return cohort

    @cached_property
    def cohort_genotype_collection(self):
        """ This is used to get the alias - which is either UNCOMMON if doing a rare filter, or BOTH common/uncommon
            if not doing rare pop filter.

            Raises DataArchivedError when the underlying VCF is archived (the
            CohortGenotype partition has been dropped). Sub-cohorts inherit
            the parent VCF via get_base_cohort() so this also covers them.
        """
        cohort = self.get_base_cohort()
        if cohort.vcf and cohort.vcf.data_archived:
            raise DataArchivedError(cohort.vcf)
        cgc = CohortGenotypeCollection.objects.get(cohort=cohort,
                                                   cohort_version=cohort.version,
                                                   collection_type=CohortGenotypeCollectionType.UNCOMMON)
        if cgc.data_archived:
            raise DataArchivedError(cgc)
        return cgc

    def get_any_sample_called_variant_collection(self) -> Optional[VariantCollection]:
        """ Pre-computed VariantCollection of variants where at least one sub-cohort sample is
            called (non-missing), used to turn the analysis EXCLUDE filter into a hash join instead of a
            regex seq-scan against samples_zygosity. Returns the SUCCESS-status collection built
            for the current (cohort version, parent CGC); else None so callers fall back to the
            runtime regex. @see snpdb build_sub_cohort_any_sample_called_vc_task / issue #1551 """
        if not self.is_sub_cohort:
            return None
        try:
            cgc = self.cohort_genotype_collection
        except (CohortGenotypeCollection.DoesNotExist, DataArchivedError):
            return None
        link = (SubCohortVariantCollection.objects
                .filter(cohort_version__cohort=self,
                        cohort_version__version=self.version,
                        parent_cohort_genotype_collection=cgc,
                        variant_collection__status=ProcessingStatus.SUCCESS)
                .select_related("variant_collection")
                .first())
        return link.variant_collection if link else None

    def get_vcf(self):
        return self.get_base_cohort().vcf

    def contains_all_samples(self, sample_ids):
        sample_set = set(sample_ids)
        cohort_sample_set = set(self.get_sample_ids())
        return not sample_set - cohort_sample_set

    def get_absolute_url(self):
        return reverse('view_cohort', kwargs={"cohort_id": self.pk})

    @classmethod
    def get_listing_url(cls):
        return reverse('cohorts')

    def create_sub_cohort(self, user, sample_list):
        sub_cohort_name = f"{self.name} sub cohort"
        sub_cohort = Cohort.objects.create(name=sub_cohort_name,
                                           user=user,
                                           parent_cohort=self,
                                           import_status=self.import_status,
                                           genome_build=self.genome_build)

        sample_index = {cs.sample: cs.cohort_genotype_packed_field_index for cs in self.cohortsample_set.all()}
        for i, sample in enumerate(sample_list):
            field_index = sample_index[sample]
            CohortSample.objects.create(cohort=sub_cohort, sample=sample,
                                        cohort_genotype_packed_field_index=field_index, sort_order=i)
        # One-shot finalisation - pre-compute the any-sample-called VariantCollection (issue #1551).
        # Inline import breaks the models <-> snpdb.tasks circular dependency.
        from snpdb.tasks.sub_cohort_tasks import enqueue_sub_cohort_any_sample_called_vc
        enqueue_sub_cohort_any_sample_called_vc(sub_cohort)
        return sub_cohort

    @classmethod
    def get_for_user(cls, user, pk, write=False):
        cohort = get_object_or_404(Cohort, pk=pk)
        if write:
            dp = DjangoPermission.WRITE
        else:
            dp = DjangoPermission.READ

        if cohort.vcf:
            perm = DjangoPermission.perm(cohort.vcf, dp)
            if user.has_perm(perm, cohort.vcf):
                return cohort
        else:
            perm = DjangoPermission.perm(cohort, dp)
            if user.has_perm(perm, cohort):
                return cohort

        raise PermissionDenied(f"You do not have permissions to access cohort id {cohort.pk}")

    @classmethod
    def filter_for_user(cls, user, queryset=None, group_data=True, success_status_only=True, **kwargs):
        """ queryset: only check these cohorts """
        cohort_qs = get_objects_for_user(user, 'snpdb.view_cohort', accept_global_perms=False)

        # Also ones we have access to vcfs
        vcfs_qs = VCF.filter_for_user(user, group_data=group_data)
        vcf_cohorts = Cohort.objects.filter(pk__in=vcfs_qs.values_list("cohort__pk", flat=True))
        permitted_qs = cohort_qs | vcf_cohorts
        if queryset is None:
            queryset = permitted_qs
        else:
            queryset = queryset.filter(pk__in=permitted_qs.values("pk"))

        if success_status_only:
            queryset = queryset.filter(import_status=ImportStatus.SUCCESS)
        return queryset

    @staticmethod
    def get_cohort_containing_all_samples(sample_ids, extra_cohort_filter_kwargs=None,
                                          extra_q=None):
        """ Returns cohort if exists, or None """

        cohort_filter_kwargs = {'import_status': ImportStatus.SUCCESS,
                                'cohortsample__sample_id__in': sample_ids}
        if extra_cohort_filter_kwargs:
            cohort_filter_kwargs.update(extra_cohort_filter_kwargs)
        q = Q(**cohort_filter_kwargs)
        if extra_q:
            q &= extra_q

        for cohort in Cohort.objects.filter(q):
            if cohort.contains_all_samples(sample_ids):
                return cohort

        return None

    def __str__(self):
        return f"{self.name} ({self.sample_count} samples)"


@receiver(pre_delete, sender=Cohort)
def pre_delete_cohort(sender, instance, **kwargs):  # pylint: disable=unused-argument
    # Make sub cohorts not depend on this one (they'll have to be regenerated)
    for sub_cohort in instance.sub_cohort_set.all():
        # logging.info("Updating sub cohorts: %s", sub_cohort)
        sub_cohort.parent_cohort = None
        sub_cohort.import_status = ImportStatus.CREATED
        sub_cohort.save()
        sub_cohort.set_sample_order_packed_indexes()


@receiver(pre_delete, sender=Sample)
def pre_delete_sample(sender, instance, **kwargs):  # pylint: disable=unused-argument
    """ The CASCADE from Sample deletes CohortSamples in bulk, skipping CohortSample.delete(), so the cohort
        version (and everything keyed by it) would stay as it was. A VCF cohort keeps its version: its genotype
        data is the VCF's and is only rebuilt by a reload, so a bump would orphan it. Its aggregate stats
        counted the deleted sample, so they're cleared, to recompute on their next read """
    for cohort_sample in instance.cohortsample_set.select_related("cohort"):
        if cohort_sample.cohort.vcf_id:
            for cgc in CohortGenotypeCollection.objects.filter(cohort=cohort_sample.cohort):
                for stats in (cgc.genotype_stats, cgc.variant_annotation_stats,
                              cgc.gene_annotation_stats, cgc.clinvar_annotation_stats):
                    stats.filter(sample__isnull=True).delete()
        else:
            cohort_sample.delete()


class CohortSample(models.Model):
    cohort = models.ForeignKey(Cohort, on_delete=CASCADE)
    sample = models.ForeignKey(Sample, on_delete=CASCADE)
    cohort_genotype_packed_field_index = models.IntegerField()
    sort_order = models.IntegerField()

    class Meta:
        unique_together = ('cohort', 'cohort_genotype_packed_field_index')

    def save(self, *args, **kwargs):
        super().save(*args, **kwargs)
        self.cohort.increment_version()

    def delete(self, *args, **kwargs):
        super().delete(*args, **kwargs)
        self.cohort.increment_version()

    @staticmethod
    def get_for_user(user, cohort_sample_id):
        cohort_sample = get_object_or_404(CohortSample, pk=cohort_sample_id)
        Cohort.get_for_user(user, cohort_sample.cohort.pk)  # Check cohort for permissions
        return cohort_sample

    @staticmethod
    def filter_for_user(user):
        cohort_ids = Cohort.filter_for_user(user).values_list("pk", flat=True)
        return CohortSample.objects.filter(cohort__in=cohort_ids)

    @property
    def name(self):
        return self.sample.name

    @property
    def cohort_genotype_sql_index(self):
        return self.cohort_genotype_packed_field_index + 1

    def __str__(self):
        return self.name


class CohortGenotypeTaskVersion(TimeStampedModel):
    """ Used to track what version of snpdb.tasks.cohort_genotype_tasks.cohort_genotype_task was run """

    name = models.TextField(unique=True)

    def __str__(self):
        return self.name


class CohortGenotypeCommonFilterVersion(TimeStampedModel):
    """
        We split a VCF up into 2 partitions based on how common the variants are (also classification / ClinVar)

        @see https://github.com/SACGF/variantgrid/wiki/Cohort-Genotype-Common-Filters

        For utilities on this method, see "common_variants.py" """
    gnomad_version = models.TextField()
    # Extra gnomAD versions (beyond gnomad_version) this partition is also valid for. This is provenance of the
    # data on disk - fixed when the partition is built/migrated - not config, so it can't be derived from settings.
    additional_gnomad_versions = ArrayField(models.TextField(), default=list, blank=True)
    gnomad_af_min = models.FloatField()
    # A snpdb.enums.ClinicalSignificance value
    clinical_significance_max = models.CharField(max_length=1, null=True)
    genome_build = models.ForeignKey(GenomeBuild, on_delete=CASCADE)

    @property
    def gnomad_versions(self) -> set[str]:
        """ Every gnomAD version this common filter is valid for. A variant only lives in the 'common' partition
            if it is AF > gnomad_af_min in ALL of these versions (intersection), so the common partition can be
            safely skipped when filtering for rare variants under any of them. @see issue #1582 """
        return {self.gnomad_version, *self.additional_gnomad_versions}

    def __str__(self):
        description = f"gnomAD: {'/'.join(sorted(self.gnomad_versions))} AF>{self.gnomad_af_min}"
        if self.clinical_significance_max:
            description += f" and classification <= {self.clinical_significance_max}"
        return description


class CommonVariantClassified(TimeStampedModel):
    """ A variant whose genotypes are kept in the uncommon partition however common it is, as it was classified or is
        P/LP in ClinVar (snpdb.common_variants). Once there's a row, the common partitions have none of its genotypes
        and VCF imports won't add any """
    variant = models.ForeignKey(Variant, on_delete=CASCADE)
    common_filter = models.ForeignKey(CohortGenotypeCommonFilterVersion, on_delete=CASCADE)

    class Meta:
        unique_together = ('variant', 'common_filter')


class CohortGenotypeCollection(DataArchiveMixin, RelatedModelsPartitionModel):
    """ A collection of Multiple-genotype records for a set of variants, for fast multi-sample zygosity queries.
        Storing genotypes individually per sample requires lots of joins when doing trios/cohorts

        We pack together genotype info into a single row (CohortGenotype) similar to Gemini:
        @see https://gemini.readthedocs.io/en/latest/content/database_schema.html#genotype-information

        These records are created via:
            * VCF import (in which case cohort.vcf will be set)
            * cohort_genotype_task (joining samples from diff VCFs together into a cohort)

        A VCF can be split into 2 CGCs (2 partitions) based on common / uncommon
        see CohortGenotypeCommonFilterVersion above
    """

    RECORDS_BASE_TABLE_NAMES = ["snpdb_cohortgenotype"]
    RECORDS_FK_FIELD_TO_THIS_MODEL = "collection_id"
    PARTITION_LABEL_TEXT = "collection"
    DEFAULT_COMBINED_COUNT_COLUMN = "vc_zygosity_count"

    name = models.TextField(null=True)
    cohort = models.ForeignKey(Cohort, on_delete=CASCADE)
    cohort_version = models.IntegerField()
    num_samples = models.IntegerField()  # Number of elements in CohortGenotype arrays (samples may be deleted)
    # task fields only populated when created via cohort_genotype_task
    celery_task = models.CharField(max_length=36, null=True)
    task_version = models.ForeignKey(CohortGenotypeTaskVersion, null=True, on_delete=CASCADE)
    marked_for_deletion = models.BooleanField(null=False, default=False)
    collection_type = models.CharField(max_length=1, choices=CohortGenotypeCollectionType.choices,
                                       default=CohortGenotypeCollectionType.UNCOMMON)
    # common_collection will be set on the 'uncommon' (interesting/rare) CGC
    common_collection = models.OneToOneField('self', null=True, related_name="uncommon", on_delete=CASCADE)
    # common filter will be set on the 'common' CGC
    common_filter = models.ForeignKey(CohortGenotypeCommonFilterVersion, null=True, on_delete=PROTECT)

    class Meta:
        unique_together = ('cohort', 'cohort_version', 'collection_type')

    def __str__(self) -> str:
        parts = [f"CohortGenotypeCollection: {self.cohort}"]
        if self.cohort_version != self.cohort.version:
            parts.append(f"(v.{self.cohort.version} != {self.cohort_version})")
        if self.common_filter:
            parts.append(str(self.common_filter))
        return " ".join(parts)

    def cancel_build(self):
        """ Stop cohort_genotype_task building this collection: revoke it if still queued, and cancel a running
            INSERT into its partitions so delete_old_cohort_genotypes_task's DROP doesn't wait for it """
        celery.current_app.control.revoke(self.celery_task)

        partition_tables = [self.get_partition_table()]
        if self.common_collection:
            partition_tables.append(self.common_collection.get_partition_table())
        insert_regex = rf"^\s*insert into ({'|'.join(partition_tables)})\s"
        signal_backends(get_active_backend_pids(insert_regex))

    def get_common_filter_info(self) -> str:
        default_or_rare = self.cohortgenotype_set.count()
        if cc := self.common_collection:
            common = self.common_collection.cohortgenotype_set.count()
            total = default_or_rare + common
            if total:
                common_percent = 100 * common / (default_or_rare + common)
                common_percent = f"{common_percent:.1f}%"
            else:
                common_percent = "n/a"

            common_filter_info = [
                str(cc.common_filter),
                f"default/rare: {default_or_rare:,}",
                f"common: {common:,} ({common_percent})",
            ]
        else:
            common_filter_info = [
                "No filter applied",
                f"total: {default_or_rare:,}",
            ]
        return " ".join(common_filter_info)

    @property
    def cohortgenotype_alias(self):
        return f"cohortgenotype_{self.pk}"

    def get_packed_column_alias(self, column) -> str:
        return f"{self.cohortgenotype_alias}_packed_{column}"

    def get_partition_table(self, base_table_name=None):
        if base_table_name == "common":
            partition_table = self.common_collection.get_partition_table()
        else:
            partition_table = super().get_partition_table()
        return partition_table

    def sql_partition_transformer(self, sql):
        # No need to do anything as we're joining to Variant
        return sql

    def get_annotation_kwargs(self, **kwargs) -> dict:
        """ For Variant.objects.annotate """
        annotation_kwargs = {}
        already_set = self.cohortgenotype_alias in kwargs.get("existing_annotation_kwargs", set())
        if not (already_set and kwargs.get("override") is False):
            collections = [self.pk]
            if self.common_collection_id is not None:
                include_common = kwargs.get("common_variants", True)
                if not include_common:
                    # The common partition optimization (skipping common variants) is only valid when
                    # the analysis annotation's gnomAD version is one the partition was built for.
                    # If it isn't, we must include all variants and let the AF filter handle it.
                    # @see https://github.com/SACGF/variantgrid/issues/1119
                    # @see https://github.com/SACGF/variantgrid/issues/1582 (multiple versions)
                    annotation_gnomad_version = kwargs.get("annotation_gnomad_version")
                    if annotation_gnomad_version:
                        common_filter = self.common_collection.common_filter
                        if common_filter and annotation_gnomad_version not in common_filter.gnomad_versions:
                            include_common = True
                if include_common:
                    collections.append(self.common_collection_id)
            cgc_condition = Q(cohortgenotype__collection__in=collections)
            annotation_kwargs[self.cohortgenotype_alias] = FilteredRelation('cohortgenotype', condition=cgc_condition)
        return annotation_kwargs

    def get_sample_genotype(self, sample: Sample, variant: Variant) -> Optional['SampleGenotype']:
        collections = [self]
        if self.common_collection:
            collections.append(self.common_collection)
        try:
            cg = CohortGenotype.objects.filter(collection__in=collections).get(variant=variant)
        except CohortGenotype.DoesNotExist:
            return None
        return cg.get_sample_genotype(sample)

    def get_sample_zygosity_regex(self, sample_zygosities: dict, sample_zygosity_requirements: dict):
        """ sample_zygosities = {sample : zygosities_set}, sample_zygosity_requirements = {sample : ZygosityRequirement} """

        zygosity_sample_matches = ["."] * self.num_samples

        for cs in self.cohort.get_cohort_samples():
            sample_zyg = sample_zygosities.get(cs.sample)
            requirement = sample_zygosity_requirements.get(cs.sample)
            regex_match = Zygosity.get_regex_match(sample_zyg, requirement)
            zygosity_sample_matches[cs.cohort_genotype_packed_field_index] = regex_match

        regex_string = ''.join(zygosity_sample_matches)
        return regex_string

    @cached_property
    def get_packed_index_by_sample_id(self):
        return dict(self.cohort.cohortsample_set.values_list("sample_id", "cohort_genotype_packed_field_index"))

    def get_sql_index_for_sample_id(self, sample_id):
        return self.get_packed_index_by_sample_id[sample_id] + 1  # 1 based

    def get_array_index_for_sample_id(self, sample_id):
        # For https://docs.djangoproject.com/en/2.1/ref/contrib/postgres/fields/#index-transforms
        return self.get_packed_index_by_sample_id[sample_id]  # 0 based

    def get_zygosity_q(self, sample_zygosities: dict, sample_zygosity_requirements: dict = None, exclude=False) -> Q:
        """ sample_zygosities = {sample : zygosities_set}
            sample_zygosity_requirements = {sample : ZygosityRequirement} - defaults to CALL_REQUIRED
            exclude - invert query (not equals)

        Uses regex on samples_zygosity. Benchmarking showed SUBSTRING+IN is faster for
        small numbers of constrained samples but regex wins for larger cohorts (PG
        planning time on substring predicates grows ~quadratically). Sample-level uses
        substring (Sample.get_annotation_kwargs); cohort-level stays on regex. The
        threshold-based dispatch (substring for trios, regex for wider) is tracked in
        #1494; the structural GIN-indexed-int[] fix is #1546.
        """
        if all(not v for v in sample_zygosities.values()):
            # nothing selected
            q_none = Q(pk__isnull=True)
            return q_none

        if sample_zygosity_requirements is None:
            sample_zygosity_requirements = {}

        regex_string = self.get_sample_zygosity_regex(sample_zygosities, sample_zygosity_requirements)
        if exclude:
            # Inverting a query via ~Q() leads to extremely slow queries so inverting regex.
            # Use ! (negative lookahead) only works where regex is anchored at start of line
            regex_string = f"^((?!{regex_string}))"

        # If regex string is all "." (ie everything) then can optimise away
        non_wildcard = regex_string.replace(".", "")
        if not non_wildcard:
            # Show everything in cohort
            q = Q(**{f"{self.cohortgenotype_alias}__isnull": False})
        else:
            q = Q(**{f"{self.cohortgenotype_alias}__samples_zygosity__regex": regex_string})
        return q

    @staticmethod
    def annotate_all_counts(qs, column_name=DEFAULT_COMBINED_COUNT_COLUMN):
        """ returns annotated_qs, column_name """
        both = F("cohortgenotype__het_count") + F("cohortgenotype__hom_count")
        return qs.annotate(**{column_name: both}), column_name


@receiver(pre_delete, sender=CohortGenotypeCollection)
def cohort_genotype_collection_pre_delete_handler(sender, instance, **kwargs):  # pylint: disable=unused-argument
    try:
        instance.delete_related_objects()
    except Exception:
        pass

@receiver(post_delete, sender=CohortGenotypeCollection)
def cohort_genotype_collection_post_delete_handler(sender, instance, **kwargs):  # pylint: disable=unused-argument
    # Handled in post_delete as common_collection has on_delete=CASCADE which would delete instance...
    try:
        if instance.common_collection:
            instance.common_collection.delete()
    except CohortGenotypeCollection.DoesNotExist:
        pass


class CohortVersion(TimeStampedModel):
    """ One row per (cohort, version). Version-specific caches FK here with on_delete=CASCADE, so
        cleanup happens by deleting stale version rows (delete_old_cohort_versions), not by matching
        tuples at query time. Mirrors analysis.models.NodeVersion. @see issue #1551 """
    cohort = models.ForeignKey(Cohort, on_delete=CASCADE)
    version = models.IntegerField(null=False)

    class Meta:
        unique_together = ("cohort", "version")

    @staticmethod
    def get(cohort: 'Cohort') -> 'CohortVersion':
        return CohortVersion.objects.get(cohort=cohort, version=cohort.version)

    def __str__(self):
        return f"CohortVersion({self.cohort_id} v{self.version})"


class SubCohortVariantCollection(models.Model):
    """ Cached any-sample-called VariantCollection for a sub-cohort.

        Two staleness axes, each handled by CASCADE:
          - cohort_version: deletes when the sub-cohort version row is GC'd (increment_version()
            creates a new CohortVersion; delete_old_cohort_versions drops superseded rows).
          - parent_cohort_genotype_collection: deletes when the parent CGC is dropped (parent VCF
            re-import / parent cohort delete).
        @see issue #1551 """
    cohort_version = models.OneToOneField(CohortVersion, on_delete=CASCADE,
                                          related_name="sub_cohort_variant_collection")
    parent_cohort_genotype_collection = models.ForeignKey(CohortGenotypeCollection, on_delete=CASCADE)
    variant_collection = models.OneToOneField(VariantCollection, on_delete=CASCADE)

    def __str__(self):
        return f"SubCohortVariantCollection({self.cohort_version}: {self.variant_collection})"


@receiver(post_delete, sender=SubCohortVariantCollection)
def post_delete_sub_cohort_variant_collection(sender, instance, **kwargs):  # pylint: disable=unused-argument
    """ Drop the orphaned VariantCollection partition when a link row is removed (directly or via
        CASCADE from either staleness axis). Mirrors analysis.models.post_delete_node_cache. """
    try:
        if instance.variant_collection:
            instance.variant_collection.delete_related_objects()
            instance.variant_collection.delete()
    except VariantCollection.DoesNotExist:
        pass


class SampleGenotype:
    """ CohortGenotype for a sample """
    def __init__(self, cohort_genotype: 'CohortGenotype', sample: Sample, sample_index: int):
        self._cohort_genotype = cohort_genotype
        self.variant = cohort_genotype.variant
        self.sample = sample
        self.sample_index = sample_index
        self.zygosity = self._get_sample_value("samples_zygosity", sample_index)
        self.allele_depth = self._get_sample_value("samples_allele_depth", sample_index)
        allele_frequency = self._get_sample_value("samples_allele_frequency", sample_index)
        if sample.vcf.allele_frequency_percent:
            allele_frequency = convert_from_percent_to_unit(allele_frequency, missing_value=CohortGenotype.MISSING_NUMBER_VALUE)
        self.allele_frequency = allele_frequency
        self.read_depth = self._get_sample_value("samples_read_depth", sample_index)
        self.genotype_quality = self._get_sample_value("samples_genotype_quality", sample_index)
        self.phred_likelihood = self._get_sample_value("samples_phred_likelihood", sample_index)

    def _get_sample_value(self, cg_field_name, sample_index):
        (_, empty_value) = CohortGenotype.COLUMN_IS_ARRAY_EMPTY_VALUE[cg_field_name]
        array = getattr(self._cohort_genotype, cg_field_name)
        if array is None:
            value = empty_value
        else:
            value = array[sample_index]
        return value

    @property
    def copy_number_value(self) -> Optional[float]:
        """ The caller's copy number or copy ratio, read out of the stored CohortGenotype JSON: this
            sample's dict in the per-sample FORMAT list then the field's one-element array, falling
            back to INFO for the single-sample VCFs that put it there. None when the VCF declares no
            such field, or the record carries no value. Which quantity it is depends on the field -
            @see VCF.copy_number_field and VCFConstant.COPY_NUMBER_FIELD_IS_RATIO.
            The ORM twin of snpdb.grid_columns.grid_sample_columns.get_copy_number_annotation """
        field = self.sample.vcf.copy_number_field
        if not field:
            return None

        value = None
        sample_formats = self._cohort_genotype.format
        if sample_formats and self.sample_index < len(sample_formats):
            value = sample_formats[self.sample_index].get(field)
            if isinstance(value, list):
                value = value[0] if value else None
        if value is None:
            value = self._cohort_genotype.info.get(field)

        try:
            return float(value)
        except (TypeError, ValueError):
            return None

    def get_vcf_filters(self) -> list:
        """ List of VCF Filters (string), sorted so the same filters always give the same list """
        vcf_filters = ["."]  # May be missing (if not VCFLocusFilter)
        filter_lookup = invert_dict(self.sample.vcf.get_filter_dict())
        if self._cohort_genotype.filters:
            vcf_filters = sorted({filter_lookup[f] for f in self._cohort_genotype.filters})
        else:
            vcf_filters = ["PASS"]
        return vcf_filters

    def __str__(self):
        return f"{self.variant} ({self.sample})"


class CohortGenotype(models.Model):
    """ Genotype information for multiple samples in a single database row. """
    MISSING_NUMBER_VALUE = -1
    MISSING_FT_VALUE = "NULL"  # This can't be '.' as that could be a code....

    COLUMN_IS_ARRAY_EMPTY_VALUE = {
        "samples_zygosity": (False, "."),
        "samples_allele_depth": (True, MISSING_NUMBER_VALUE),
        "samples_allele_frequency": (True, MISSING_NUMBER_VALUE),
        "samples_read_depth": (True, MISSING_NUMBER_VALUE),
        "samples_genotype_quality": (True, MISSING_NUMBER_VALUE),
        "samples_phred_likelihood": (True, MISSING_NUMBER_VALUE),
        "samples_filters": (True, MISSING_FT_VALUE),
    }

    collection = models.ForeignKey(CohortGenotypeCollection, on_delete=DO_NOTHING)  # handled via drop partition
    variant = models.ForeignKey(Variant, on_delete=CASCADE)
    ref_count = models.IntegerField(default=0)
    het_count = models.IntegerField(default=0)
    hom_count = models.IntegerField(default=0)  # hom_alt
    unk_count = models.IntegerField(default=0)  # Unknown (ie ./.)
    filters = models.TextField(null=True)
    # samples_ fields below packed in sorted order of CohortSample.cohort_genotype_packed_field_index
    samples_zygosity = models.TextField()  # 1 character per sample of Zygosity
    samples_allele_depth = ArrayField(models.IntegerField(), null=True)
    samples_allele_frequency = ArrayField(PostgresRealField(), null=True)
    samples_read_depth = ArrayField(models.IntegerField(), null=True)
    samples_genotype_quality = ArrayField(models.IntegerField(), null=True)
    samples_phred_likelihood = ArrayField(models.IntegerField(), null=True)
    # Same codes as filters, at sample level. None for no entry, PASS = ""
    samples_filters = ArrayField(models.TextField(), null=True)
    # This stores array of format fields (array of dicts - 1 per sample)
    format = models.JSONField(null=False, blank=True, default=list)
    # This stores any remaining INFO fields from VCF record not used in fields above
    info = models.JSONField(null=False, blank=True, default=dict)

    def get_sample_genotype(self, sample: Sample) -> SampleGenotype:
        sample_index = self.collection.get_array_index_for_sample_id(sample.pk)
        return SampleGenotype(self, sample, sample_index)

    def get_sample_genotypes(self) -> list[SampleGenotype]:
        sample_genotypes = []
        for i, sample in enumerate(self.collection.cohort.get_samples()):
            sample_genotypes.append(SampleGenotype(self, sample, i))
        return sample_genotypes

    class Meta:
        unique_together = ("collection", "variant")


# This has to be in this file so we don't end up with circular references
@celery.shared_task(ignore_result=False)
def delete_old_cohort_genotypes_task():
    logging.debug("About to delete old CohortGenotypeCollection")

    for cc in CohortGenotypeCollection.objects.filter(marked_for_deletion=True):
        cc.delete()
    logging.debug("Finished deleting old cohort counts")
