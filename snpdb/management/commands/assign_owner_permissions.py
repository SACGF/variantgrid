"""
Gives the owner of each of a model's records, and the groups their settings share new data with (their labs), the
permission a newly saved record gets (library/guardian_utils.py:assign_permission_to_user_and_groups).

For a model that has just been given an owner and permissions (a migration registers it as a deploy-time
ManualOperation, eg genes/migrations/0009_canonical_transcript_collection_owner_permissions.py), or to restore
what a change of sharing settings or a lost permission left out. Existing permissions are kept.
"""
from django.apps import apps
from django.core.management.base import BaseCommand, CommandError

from library.django_utils.guardian_permissions_mixin import GuardianPermissionsMixin
from library.guardian_utils import assign_permission_to_user_and_groups


class Command(BaseCommand):
    help = "Give each record's owner and their groups permission on it, for one model"
    category = "maintenance"

    def add_arguments(self, parser):
        parser.add_argument('model', help="app_label.ModelName, eg genes.CanonicalTranscriptCollection")

    def handle(self, *args, **options):
        model = self._get_owned_model(options["model"])
        num_records = 0
        for record in model.objects.filter(user__isnull=False).select_related("user").iterator(chunk_size=1000):
            assign_permission_to_user_and_groups(record.user, record)
            num_records += 1
        self.stdout.write(f"Assigned owner permissions on {num_records} {model._meta.verbose_name_plural}")

    @staticmethod
    def _get_owned_model(model_label: str):
        try:
            model = apps.get_model(model_label)
        except (LookupError, ValueError) as e:
            raise CommandError(f"'{model_label}' is not a model (app_label.ModelName): {e}") from e
        if not issubclass(model, GuardianPermissionsMixin):
            raise CommandError(f"{model_label} does not have object permissions (GuardianPermissionsMixin)")
        if "user" not in {field.name for field in model._meta.get_fields()}:
            raise CommandError(f"{model_label} has no 'user' field to take the owner from")
        return model
