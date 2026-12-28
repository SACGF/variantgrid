import logging

import celery

from annotation.common_variants import launch_move_clinvar_pathogenic_to_uncommon
from snpdb.models import GenomeBuild


# Named for where it used to live, so one queued before an upgrade still runs after it
@celery.shared_task(name="snpdb.tasks.cohort_genotype_tasks.move_clinvar_pathogenic_to_uncommon_task")
def move_clinvar_pathogenic_to_uncommon_task(genome_build_name: str):
    num_launched = launch_move_clinvar_pathogenic_to_uncommon(GenomeBuild.get_name_or_alias(genome_build_name))
    logging.info("%s: moving %d ClinVar P/LP variants to the uncommon partition", genome_build_name, num_launched)
