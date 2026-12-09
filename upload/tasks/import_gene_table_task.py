""" Imports an uploaded GeneTable as the uploader's CanonicalTranscriptCollection (genes/canonical_transcripts/
    create_canonical_transcripts.py:import_gene_table), which an enrichment kit or analysis is then pointed at. """

from genes.canonical_transcripts.create_canonical_transcripts import import_gene_table
from library.utils.file_utils import open_handle_gzip
from snpdb.models.models_genome import GenomeBuild
from upload.models.models import FileUpload, UploadUserError
from upload.models.models_uploaded_files import UploadedGeneTable
from upload.tasks.import_task import ImportTask
from upload.upload_metadata import GENOME_BUILD, get_metadata_genome_build
from variantgrid.celery import app


class ImportGeneTableTask(ImportTask):

    def process_items(self, file_upload):
        genome_build = self._get_genome_build(file_upload)
        uploaded_gene_table, _ = UploadedGeneTable.objects.get_or_create(file_upload=file_upload)
        with open_handle_gzip(file_upload.get_filename(), "rb") as f:
            data = f.read()
        try:
            collection, _created = import_gene_table(file_upload.user, genome_build, data, file_upload.name)
        except ValueError as ve:
            raise UploadUserError(str(ve)) from ve

        uploaded_gene_table.canonical_transcript_collection = collection
        uploaded_gene_table.save()
        return collection.canonicaltranscript_set.count()

    @staticmethod
    def _get_genome_build(file_upload: FileUpload) -> GenomeBuild:
        """ A GeneTable doesn't declare its build: the upload's metadata, then the file name, then the server's
            only build """
        if genome_build := get_metadata_genome_build(file_upload):
            return genome_build
        if genome_build := GenomeBuild.detect_from_filename(file_upload.name):
            return genome_build
        genome_builds = list(GenomeBuild.builds_with_annotation())
        if len(genome_builds) == 1:
            return genome_builds[0]
        build_names = ", ".join(genome_build.name for genome_build in genome_builds)
        raise UploadUserError(f"Couldn't determine the GeneTable's genome build ({build_names}) - put it in the "
                              f"file name (eg 'my_kit_{genome_builds[0].name}.tsv'), or send '{GENOME_BUILD}' "
                              f"with an API upload", summary="Unknown genome build")


ImportGeneTableTask = app.register_task(ImportGeneTableTask())  # @UndefinedVariable
