"""
Gives each CanonicalTranscriptCollection's owner and the owner's groups permission on it (#3005).

Collections had no owner and anyone could read them. genes/migrations/0008_canonicaltranscriptcollection_user.py
made the existing ones the seqauto user's, and this grants what saving a new collection grants its owner: read and
write to the user and to the groups their settings share new data with (their labs).
Registered as a deploy-time ManualOperation
(genes/migrations/0009_one_off_canonical_transcript_collection_permissions.py).
"""
from django.core.management.base import BaseCommand

from genes.models.models_gene_coverage import CanonicalTranscriptCollection
from library.guardian_utils import assign_permission_to_user_and_groups


class Command(BaseCommand):
    help = "Give each canonical transcript collection's owner and their groups permission on it"
    category = "one-off"

    def handle(self, *args, **options):
        num_collections = 0
        for collection in CanonicalTranscriptCollection.objects.select_related("user"):
            assign_permission_to_user_and_groups(collection.user, collection)
            num_collections += 1
        self.stdout.write(f"Assigned permissions on {num_collections} canonical transcript collections")
