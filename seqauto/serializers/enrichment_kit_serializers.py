from django.db import transaction
from rest_framework import serializers

from genes.models import CanonicalTranscriptCollection, GeneList
from genes.serializers import GeneListSerializer
from library.django_utils.change_tracking import get_or_create_recorded, update_or_create_if_changed
from library.django_utils.django_rest_utils import TextChoicesField
from seqauto.enrichment_kit_setup import (
    reload_coverage_for_canonical_transcripts,
    set_gene_list_from_canonical_transcripts,
)
from seqauto.enums import EnrichmentKitType
from seqauto.models import EnrichmentKit
from snpdb.enums import VariantOrigin
from snpdb.models import Manufacturer


class EnrichmentKitSerializer(serializers.ModelSerializer):
    gene_list = GeneListSerializer(read_only=True)
    enrichment_kit_type = serializers.SerializerMethodField(read_only=True)
    manufacturer = serializers.StringRelatedField(read_only=True)
    __str__ = serializers.SerializerMethodField(read_only=True)

    class Meta:
        model = EnrichmentKit
        fields = ('pk', 'name', 'version', 'enrichment_kit_type', 'manufacturer', 'gene_list',
                  'canonical_transcript_collection', 'min_coverage', 'sample_variants_type', 'obsolete', '__str__')
        read_only_fields = ('canonical_transcript_collection', 'min_coverage', 'sample_variants_type', 'obsolete')

    def to_internal_value(self, data):
        # When POSTing, you can pass just name/version as a shortcut
        name = data.get('name')
        version = data.get('version')
        if enrichment_kit := EnrichmentKit.objects.filter(name=name, version=version).first():
            data = self.to_representation(enrichment_kit)
        return super().to_internal_value(data)

    def create(self, validated_data):
        name = validated_data.get('name')
        version = validated_data.get('version')
        instance, _outcome = get_or_create_recorded(
            EnrichmentKit,
            name=name,
            version=version,
            defaults=validated_data
        )
        return instance

    @staticmethod
    def get_from_data(data):
        """ The kit must already have been created (api/v1/enrichment_kit) """
        name, version = data["name"], data["version"]
        try:
            return EnrichmentKit.objects.get(name=name, version=version)
        except EnrichmentKit.DoesNotExist as exc:
            raise serializers.ValidationError(
                f"EnrichmentKit '{name}' version {version} not found - create it at api/v1/enrichment_kit first") from exc

    def get_enrichment_kit_type(self, obj) -> str:
        return obj.get_enrichment_kit_type_display()

    def get___str__(self, obj) -> str:
        return str(obj)


class EnrichmentKitSummarySerializer(serializers.ModelSerializer):
    """ Doesn't return genes (much faster)  """
    enrichment_kit_type = serializers.SerializerMethodField()
    manufacturer = serializers.StringRelatedField()
    __str__ = serializers.SerializerMethodField(read_only=True)

    class Meta:
        model = EnrichmentKit
        fields = ('pk', 'name', 'version', 'enrichment_kit_type', 'manufacturer', '__str__')

    def get_enrichment_kit_type(self, obj) -> str:
        return obj.get_enrichment_kit_type_display()

    def get___str__(self, obj) -> str:
        return str(obj)


class ManufacturerNameField(serializers.CharField):
    """ A manufacturer by name, created if this server doesn't have it yet """

    def to_internal_value(self, data):
        name = super().to_internal_value(data)
        return get_or_create_recorded(Manufacturer, name=name)[0]

    def to_representation(self, value):
        return str(value)


class EnrichmentKitSettingsSerializer(serializers.ModelSerializer):
    """ Writes a kit's settings on api/v1/enrichment_kit: a POST of an existing name/version updates the
        settings it sends. gene_list_from_canonical_transcripts replaces the gene list with a new one of the
        canonical transcripts' genes. Responds as EnrichmentKitSerializer, plus how many of the canonical
        transcripts' rows matched this server's genes and transcripts """
    enrichment_kit_type = TextChoicesField(EnrichmentKitType, required=False, allow_null=True)
    manufacturer = ManufacturerNameField(required=False, allow_null=True)
    gene_list = serializers.PrimaryKeyRelatedField(queryset=GeneList.objects.all(), required=False, allow_null=True)
    canonical_transcript_collection = serializers.PrimaryKeyRelatedField(
        queryset=CanonicalTranscriptCollection.objects.all(), required=False, allow_null=True)
    sample_variants_type = TextChoicesField(VariantOrigin, required=False)
    gene_list_from_canonical_transcripts = serializers.BooleanField(write_only=True, required=False)

    class Meta:
        model = EnrichmentKit
        fields = ('name', 'version', 'enrichment_kit_type', 'manufacturer', 'gene_list',
                  'canonical_transcript_collection', 'min_coverage', 'sample_variants_type', 'obsolete',
                  'gene_list_from_canonical_transcripts')
        validators = []  # name/version is the lookup, not a uniqueness error

    def validate_gene_list(self, gene_list):
        if gene_list and not GeneList.filter_for_user(self.context["request"].user).filter(pk=gene_list.pk).exists():
            raise serializers.ValidationError(f"You don't have permission to read gene list {gene_list.pk}")
        return gene_list

    def validate_canonical_transcript_collection(self, collection):
        if collection and not collection.can_view(self.context["request"].user):
            raise serializers.ValidationError(f"You don't have permission to read canonical transcripts {collection.pk}")
        return collection

    def validate(self, attrs):
        if attrs.get("gene_list_from_canonical_transcripts") and attrs.get("gene_list"):
            raise serializers.ValidationError("Send 'gene_list' or 'gene_list_from_canonical_transcripts', not both")
        return attrs

    @staticmethod
    def _after_save(instance, old_collection_id, gene_list_from_canonical_transcripts: bool):
        if gene_list_from_canonical_transcripts:
            try:
                set_gene_list_from_canonical_transcripts(instance)
            except ValueError as ve:
                raise serializers.ValidationError({"gene_list_from_canonical_transcripts": [str(ve)]}) from ve
        reload_coverage_for_canonical_transcripts(instance, old_collection_id)

    @transaction.atomic
    def create(self, validated_data):
        gene_list_from_canonical_transcripts = validated_data.pop("gene_list_from_canonical_transcripts", False)
        name = validated_data.pop('name')
        version = validated_data.pop('version', 1)
        old_collection_ids = EnrichmentKit.objects.filter(name=name, version=version).values_list(
            "canonical_transcript_collection", flat=True)
        old_collection_id = next(iter(old_collection_ids), None)
        instance, _outcome = update_or_create_if_changed(EnrichmentKit, name=name, version=version,
                                                         defaults=validated_data)
        self._after_save(instance, old_collection_id, gene_list_from_canonical_transcripts)
        return instance

    @transaction.atomic
    def update(self, instance, validated_data):
        gene_list_from_canonical_transcripts = validated_data.pop("gene_list_from_canonical_transcripts", False)
        old_collection_id = instance.canonical_transcript_collection_id
        instance = super().update(instance, validated_data)
        self._after_save(instance, old_collection_id, gene_list_from_canonical_transcripts)
        return instance

    def to_representation(self, instance):
        data = EnrichmentKitSerializer(instance, context=self.context).data
        collection = instance.canonical_transcript_collection
        data["canonical_transcripts_matched"] = collection.get_match_counts().as_dict() if collection else None
        return data
