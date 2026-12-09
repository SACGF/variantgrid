#!/usr/bin/env python3

import logging
import os

from django.core.management.base import BaseCommand

from genes.canonical_transcripts.create_canonical_transcripts import import_gene_table
from genes.enums import AnnotationConsortium
from library.utils import invert_dict
from snpdb.models import GenomeBuild


class Command(BaseCommand):
    """ Imports a GeneTable as a CanonicalTranscriptCollection. An enrichment kit's GeneTable can also be
        uploaded from the kit's page or api/v1/enrichment_kit/<pk>/gene_table, which links it to the kit """
    category = "import"

    def add_arguments(self, parser):
        consortia = [ac[1] for ac in AnnotationConsortium.choices]
        builds = [gb.name for gb in GenomeBuild.builds_with_annotation()]

        parser.add_argument('--genome-build', choices=builds, required=True)
        parser.add_argument('--annotation-consortium', choices=consortia,
                            help="Default: read from the transcript accessions")
        parser.add_argument('filename')

    def handle(self, *args, **options):
        genome_build = GenomeBuild.get_name_or_alias(options["genome_build"])
        annotation_consortium = None
        if annotation_consortium_name := options["annotation_consortium"]:
            annotation_consortium = invert_dict(dict(AnnotationConsortium.choices))[annotation_consortium_name]
        filename = options['filename']

        with open(filename, "rb") as f:
            data = f.read()
        collection, created = import_gene_table(genome_build, data, os.path.basename(filename),
                                                annotation_consortium=annotation_consortium)
        if created:
            logging.info("Created CanonicalTranscriptCollection %s", collection.pk)
        else:
            logging.info("File already imported as CanonicalTranscriptCollection %s", collection.pk)
        logging.info("%s", collection.get_match_counts())
