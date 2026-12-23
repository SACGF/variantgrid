from typing import Optional

from rest_framework import serializers

from annotation.models import AnnotationStatus
from annotation.models.models import VariantAnnotation
from annotation.models.models_manual_variant import ManualVariantEntryCollection
from annotation.models.models_version import VariantAnnotationVersion
from snpdb.serializers import TimestampField, VariantSerializer


class VariantAnnotationVersionSerializer(serializers.ModelSerializer):

    class Meta:
        model = VariantAnnotationVersion
        fields = ('pk', 'annotation_date')


class VariantAnnotationSerializer(serializers.ModelSerializer):
    version = VariantAnnotationVersionSerializer()
    variant = VariantSerializer()

    class Meta:
        model = VariantAnnotation
        exclude = ('annotation_run',)


class ManualVariantEntryCollectionSerializer(serializers.ModelSerializer):
    first_entry_text = serializers.SerializerMethodField()
    first_entry_error = serializers.SerializerMethodField()
    first_variant_id = serializers.SerializerMethodField()
    first_variant_annotation_status = serializers.SerializerMethodField()
    created = TimestampField()
    is_ready = serializers.SerializerMethodField()
    sample = serializers.SerializerMethodField()

    class Meta:
        model = ManualVariantEntryCollection
        fields = '__all__'

    def get_first_entry_text(self, obj: ManualVariantEntryCollection) -> Optional[str]:
        entry_text = None
        if mve := obj.first_entry:
            entry_text = mve.entry_text
        return entry_text

    def get_first_entry_error(self, obj: ManualVariantEntryCollection) -> Optional[str]:
        if mve := obj.first_entry:
            return mve.error_message
        return None

    def get_first_variant_id(self, obj: ManualVariantEntryCollection) -> Optional[int]:
        variant_id = None
        if variant := obj.first_variant:
            variant_id = variant.pk
        return variant_id

    def get_first_variant_annotation_status(self, obj: ManualVariantEntryCollection) -> str:
        annotation_status = "Creating Variant"
        if obj.first_variant:
            annotation_status = "Variant Created"

        if ar := obj.first_variant_annotation_run():
            annotation_status = ar.get_status_display()
        return annotation_status

    def get_sample(self, obj: ManualVariantEntryCollection) -> Optional[dict]:
        """ Only for a collection created as a sample, once its VCF has been made """
        if sample := obj.sample:
            return {"id": sample.pk,
                    "name": sample.name,
                    "import_status": sample.import_status,
                    "import_status_display": sample.get_import_status_display()}
        return None

    def get_is_ready(self, obj: ManualVariantEntryCollection) -> bool:
        ready = False
        if variant := obj.first_variant:
            if variant.is_reference:
                ready = True  # Won't be annotated

        if ar := obj.first_variant_annotation_run():
            ready = ar.status == AnnotationStatus.FINISHED
        return ready
