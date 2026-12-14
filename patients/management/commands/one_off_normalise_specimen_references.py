"""
Puts the Specimen / Extraction rows saved before PATIENT_SPECIMEN_REFERENCE_NORMALIZER was switched on into their
canonical form (SACGF/variantgrid_sapath#464).

save() normalises reference_id from then on, but older rows keep whatever form they arrived in, so a link in either
form no longer finds them, a re-post makes a canonical twin beside them, and any later save of the old row collides
with that twin. Each old row is renamed, or - where the twin exists - folded into it: everything pointing at it moves
to the twin, fields set only on the old row are copied, and the old row is deleted. Specimens go first, so their
extractions land under the canonical specimen before extractions are folded. A row whose fields disagree with its
twin's is reported and left alone. Pending extraction / specimen claims are re-resolved afterwards.
--dry-run reports what would happen. Registered as a deploy-time ManualOperation
(patients/migrations/0006_one_off_normalise_specimen_references.py).
"""
from django.conf import settings
from django.core.management.base import BaseCommand
from django.db import transaction
from django.db.models import Model

from patients.enums import PatientRecordOriginType
from patients.external_references import normalize_specimen_reference
from patients.models import Extraction, PatientModification, Specimen, SpecimenMeasure
from patients.tasks.extraction_matching_tasks import reconcile_pending_extractions

IDENTITY_FIELDS = {"id", "created", "modified", "reference_id", "patient", "specimen"}


def _unnormalised(model) -> list[tuple[int, str]]:
    """ (pk, canonical reference_id) of rows the normaliser would change. A blank Extraction reference also
        changes on save (to NULL, unnamed), but isn't this command's to touch, nor can it have a twin """
    rows = []
    for pk, reference_id in model.objects.exclude(reference_id__isnull=True).exclude(reference_id__regex=r"^\s*$") \
            .values_list("pk", "reference_id"):
        if (normalised := normalize_specimen_reference(reference_id)) != reference_id:
            rows.append((pk, normalised))
    return rows


def _set_values(obj: Model) -> dict:
    """ attname -> value for each field that has been set (not empty, not its default) """
    values = {}
    for field in obj._meta.concrete_fields:
        if field.name in IDENTITY_FIELDS:
            continue
        value = getattr(obj, field.attname)
        if value in (None, "") or (field.has_default() and value == field.get_default()):
            continue
        values[field.attname] = value
    return values


def _field_conflicts(old: Model, keep: Model) -> list[str]:
    old_values = _set_values(old)
    keep_values = _set_values(keep)
    return [f"{attname} {old_values[attname]!r} vs {keep_values[attname]!r}"
            for attname in sorted(old_values.keys() & keep_values.keys())
            if old_values[attname] != keep_values[attname]]


def _fold(old: Model, keep: Model, handled_relations: set):
    """ Repoints everything at old to keep, copies fields set only on old, and deletes old """
    for rel in old._meta.related_objects:
        if rel.one_to_many and rel.related_model not in handled_relations:
            rel.related_model._base_manager.filter(**{rel.field.name: old}).update(**{rel.field.name: keep})
    keep_values = _set_values(keep)
    copied = {attname: value for attname, value in _set_values(old).items() if attname not in keep_values}
    old.delete()  # before copying, as external_pk is unique
    if copied:
        for attname, value in copied.items():
            setattr(keep, attname, value)
        keep.save(update_fields=list(copied))


class Command(BaseCommand):
    help = "Rename or merge Specimen / Extraction rows saved before PATIENT_SPECIMEN_REFERENCE_NORMALIZER was set"
    category = "one-off"

    def add_arguments(self, parser):
        parser.add_argument('--dry-run', action='store_true', help="Report what would change, change nothing")

    def handle(self, *args, **options):
        if not settings.PATIENT_SPECIMEN_REFERENCE_NORMALIZER:
            self.stdout.write("PATIENT_SPECIMEN_REFERENCE_NORMALIZER is not set - nothing to normalise")
            return

        dry_run = options["dry_run"]
        self.counts = {"renamed": 0, "merged": 0, "left": 0}
        with transaction.atomic():
            for pk, reference_id in _unnormalised(Specimen):
                self._normalise_specimen(Specimen.objects.get(pk=pk), reference_id)
            for pk, reference_id in _unnormalised(Extraction):
                self._normalise_extraction(Extraction.objects.get(pk=pk), reference_id)
            if dry_run:
                transaction.set_rollback(True)

        if not dry_run:
            self.stdout.write(f"Re-resolving pending claims: {reconcile_pending_extractions()}")
        summary = ", ".join(f"{count} {action}" for action, count in self.counts.items())
        self.stdout.write(f"{summary}{' (dry run)' if dry_run else ''}")

    def _report(self, action: str, message: str):
        self.counts[action] += 1
        self.stdout.write(message)

    def _normalise_specimen(self, specimen: Specimen, reference_id: str):
        description = f"Specimen {specimen.reference_id!r} ({specimen.pk}) of patient {specimen.patient_id}"
        twin = Specimen.objects.filter(patient=specimen.patient_id, reference_id=reference_id).first()
        if twin is None:
            specimen.save()
            self._report("renamed", f"{description}: renamed {reference_id!r}")
            return
        if conflicts := _field_conflicts(specimen, twin):
            self._report("left", f"{description}: differs from {reference_id!r} ({twin.pk}) - {', '.join(conflicts)}")
            return

        extraction_twins = []
        own_references = set()
        for extraction in specimen.extraction_set.all():
            twin_extraction = None
            if extraction_reference_id := Extraction.normalize_reference_id(extraction.reference_id):
                if extraction_reference_id in own_references:
                    self._report("left", f"{description}: has 2 extractions that are both {extraction_reference_id!r}")
                    return
                own_references.add(extraction_reference_id)
                twin_extraction = twin.extraction_set.filter(reference_id=extraction_reference_id).first()
            if twin_extraction and (conflicts := _field_conflicts(extraction, twin_extraction)):
                # Merging the specimen would delete an extraction that can't be folded
                self._report("left", f"{description}: its extraction {extraction.reference_id!r} differs from "
                                     f"{extraction_reference_id!r} ({twin_extraction.pk}) - {', '.join(conflicts)}")
                return
            extraction_twins.append((extraction, extraction_reference_id, twin_extraction))

        for extraction, extraction_reference_id, twin_extraction in extraction_twins:
            if twin_extraction is None:
                extraction.specimen = twin
                extraction.save()
            else:
                self._normalise_extraction(extraction, extraction_reference_id, twin_extraction)

        # SpecimenMeasure is one current value per measure_type: a resend replaces, so the newer one stands
        for measure in specimen.specimenmeasure_set.all():
            twin_measure = twin.specimenmeasure_set.filter(measure_type=measure.measure_type).first()
            if twin_measure is None:
                measure.specimen = twin
                measure.save()
            elif measure.modified > twin_measure.modified:
                twin_measure.delete()
                measure.specimen = twin
                measure.save()

        old_description = f"{specimen.reference_id}({specimen.pk})"
        _fold(specimen, twin, {Extraction, SpecimenMeasure})
        PatientModification.objects.create(patient_id=twin.patient_id, origin=PatientRecordOriginType.INTERNAL_VG,
                                           description=f"Merged specimen {old_description} into {twin}: same reference "
                                                       f"once normalised")
        self._report("merged", f"{description}: merged into {reference_id!r} ({twin.pk})")

    def _normalise_extraction(self, extraction: Extraction, reference_id: str, twin: Extraction = None):
        description = f"Extraction {extraction.reference_id!r} ({extraction.pk}) of specimen {extraction.specimen_id}"
        if twin is None:
            twin = Extraction.objects.filter(specimen=extraction.specimen_id, reference_id=reference_id).first()
        if twin is None:
            extraction.save()
            self._report("renamed", f"{description}: renamed {reference_id!r}")
            return
        if conflicts := _field_conflicts(extraction, twin):
            self._report("left", f"{description}: differs from {reference_id!r} ({twin.pk}) - {', '.join(conflicts)}")
            return
        _fold(extraction, twin, set())
        self._report("merged", f"{description}: merged into {reference_id!r} ({twin.pk})")
