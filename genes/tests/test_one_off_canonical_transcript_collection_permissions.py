from django.contrib.auth.models import User
from django.core.management import call_command
from django.test import TestCase

from genes.enums import AnnotationConsortium
from genes.models.models_gene_coverage import CanonicalTranscriptCollection
from snpdb.models import GenomeBuild


class OneOffCanonicalTranscriptCollectionPermissionsTest(TestCase):

    def test_owner_can_read(self):
        """ A collection from before collections had owners: the migration set its user, nothing granted access """
        owner = User.objects.create_user(username="agent_test_ctc_owner")
        outsider = User.objects.create_user(username="agent_test_ctc_outsider")
        collection = CanonicalTranscriptCollection(user=owner, genome_build=GenomeBuild.grch38(),
                                                   annotation_consortium=AnnotationConsortium.ENSEMBL)
        collection.save(assign_permissions=False)
        self.assertFalse(collection.can_view(owner))

        call_command("one_off_canonical_transcript_collection_permissions")

        self.assertTrue(collection.can_view(owner))
        self.assertFalse(collection.can_view(outsider))
