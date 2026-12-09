from rest_framework import serializers

from genes.models import CanonicalTranscriptCollection, GeneList
from genes.serializers import GeneListSerializer
from library.django_utils.change_tracking import get_or_create_recorded, update_or_create_if_changed
from seqauto.enrichment_kit_setup import reload_coverage_for_canonical_transcripts
from seqauto.enums import EnrichmentKitType
from seqauto.models import EnrichmentKit
from snpdb.enums import VariantOrigin
from snpdb.models import GenomeBuild, Manufacturer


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


class TextChoicesField(serializers.ChoiceField):
    """ Takes a TextChoices member's value, label or name (any case), returns the label """

    def __init__(self, text_choices, **kwargs):
        self.text_choices = text_choices
        super().__init__(choices=text_choices.choices, **kwargs)

    def to_internal_value(self, data):
        wanted = str(data).casefold()
        for member in self.text_choices:
            if wanted in (member.value.casefold(), member.label.casefold(), member.name.casefold()):
                return member.value
        return super().to_internal_value(data)

    def to_representation(self, value):
        return self.text_choices(value).label


class ManufacturerNameField(serializers.CharField):
    """ A manufacturer by name, created if this server doesn't have it yet """

    def to_internal_value(self, data):
        name = super().to_internal_value(data)
        if manufacturer := Manufacturer.objects.filter(name=name).order_by("pk").first():
            return manufacturer
        return Manufacturer.objects.create(name=name)

    def to_representation(self, value):
        return str(value)


class EnrichmentKitSettingsSerializer(serializers.ModelSerializer):
    """ Writes a kit's settings on api/v1/enrichment_kit: a POST of an existing name/version updates the
        settings it sends. Responds as EnrichmentKitSerializer """
    enrichment_kit_type = TextChoicesField(EnrichmentKitType, required=False, allow_null=True)
    manufacturer = ManufacturerNameField(required=False, allow_null=True)
    gene_list = serializers.PrimaryKeyRelatedField(queryset=GeneList.objects.all(), required=False, allow_null=True)
    canonical_transcript_collection = serializers.PrimaryKeyRelatedField(
        queryset=CanonicalTranscriptCollection.objects.all(), required=False, allow_null=True)
    sample_variants_type = TextChoicesField(VariantOrigin, required=False)

    class Meta:
        model = EnrichmentKit
        fields = ('name', 'version', 'enrichment_kit_type', 'manufacturer', 'gene_list',
                  'canonical_transcript_collection', 'min_coverage', 'sample_variants_type', 'obsolete')
        validators = []  # name/version is the lookup, not a uniqueness error

    def validate_gene_list(self, gene_list):
        if gene_list and not GeneList.filter_for_user(self.context["request"].user).filter(pk=gene_list.pk).exists():
            raise serializers.ValidationError(f"You don't have permission to read gene list {gene_list.pk}")
        return gene_list

    def create(self, validated_data):
        name = validated_data.pop('name')
        version = validated_data.pop('version', 1)
        old_collection_ids = EnrichmentKit.objects.filter(name=name, version=version).values_list(
            "canonical_transcript_collection", flat=True)
        old_collection_id = next(iter(old_collection_ids), None)
        instance, _outcome = update_or_create_if_changed(EnrichmentKit, name=name, version=version,
                                                         defaults=validated_data)
        reload_coverage_for_canonical_transcripts(instance, old_collection_id)
        return instance

    def update(self, instance, validated_data):
        old_collection_id = instance.canonical_transcript_collection_id
        instance = super().update(instance, validated_data)
        reload_coverage_for_canonical_transcripts(instance, old_collection_id)
        return instance

    def to_representation(self, instance):
        return EnrichmentKitSerializer(instance, context=self.context).data


class GeneTableUploadSerializer(serializers.Serializer):
    gene_table = serializers.FileField()
    genome_build = serializers.CharField()

    def validate_genome_build(self, value):
        try:
            return GenomeBuild.get_name_or_alias(value)
        except GenomeBuild.DoesNotExist as exc:
            raise serializers.ValidationError(f"Unknown genome build '{value}'") from exc
    create_gene_list = serializers.BooleanField(required=False, allow_null=True, default=None,
                                                help_text="Default: when the kit has no gene list")
