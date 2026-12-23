from django.contrib.auth.models import User
from django.core.management import CommandError, call_command
from django.test import TestCase

from genes.enums import AnnotationConsortium
from genes.models.models_gene_coverage import CanonicalTranscriptCollection
from snpdb.models import GenomeBuild


class AssignOwnerPermissionsTest(TestCase):

    def test_owner_can_write(self):
        """ A record from before its model had owners: a migration set its user, nothing granted access """
        owner = User.objects.create_user(username="agent_test_owner")
        outsider = User.objects.create_user(username="agent_test_outsider")
        collection = CanonicalTranscriptCollection(user=owner, genome_build=GenomeBuild.grch38(),
                                                   annotation_consortium=AnnotationConsortium.ENSEMBL)
        collection.save(assign_permissions=False)
        self.assertFalse(collection.can_write(owner))

        call_command("assign_owner_permissions", "genes.CanonicalTranscriptCollection")

        self.assertTrue(collection.can_write(owner))
        self.assertFalse(collection.can_write(outsider))

    def test_refuses_a_model_without_owner_permissions(self):
        for model_label in ["snpdb.GenomeBuild", "auth.User", "not_a_model"]:
            with self.assertRaises(CommandError, msg=model_label):
                call_command("assign_owner_permissions", model_label)
