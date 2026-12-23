"""
Sample files (BAM/CRAM etc, SampleFilePath) beyond the per-sample formset: examples of the user's own for the
IGV Integration page to preview its path prefixes on, and bulk creation for every sample in a VCF from a
%-style pattern (#647).

Entry points: get_example_alignment_file_paths, validate_sample_file_path_pattern, resolve_sample_file_paths,
create_sample_file_paths
"""
import os
from dataclasses import dataclass
from typing import Optional

from django.contrib.auth.models import User
from django.db.models import QuerySet

from snpdb.enums import SampleFileType
from snpdb.models.models_vcf import VCF, Sample, SampleFilePath

# Keys of Sample._get_sample_formatter_params - the same placeholders as the grid sample label template
PATTERN_KEYS = ("sample_id", "sample", "vcf_sample_name", "patient_id", "patient_code", "patient",
                "specimen_id", "specimen")

# Examples are for recognising a directory, so a bounded look at the newest files is enough
_EXAMPLE_RECENT_FILES = 200


def get_example_alignment_file_paths(user, max_examples: int = 5) -> list[str]:
    """ A BAM/CRAM from each of the directories the user's most recent sample files are in """
    recent_file_paths = SampleFilePath.objects.filter(
        sample__in=Sample.filter_for_user(user), file_type__in=SampleFileType.ALIGNMENT_TYPES,
    ).order_by("-pk").values_list("file_path", flat=True)[:_EXAMPLE_RECENT_FILES]

    example_by_directory = {}
    for file_path in recent_file_paths:
        example_by_directory.setdefault(os.path.dirname(file_path), file_path)
    return list(example_by_directory.values())[:max_examples]


@dataclass
class SampleFilePathResolution:
    sample: Sample
    file_path: Optional[str]  # None when the pattern could not be resolved for this sample
    error: Optional[str]  # eg "No patient_code" - shown in the preview, sample skipped on save
    already_exists: bool  # a SampleFilePath with this sample/file_type/file_path is already stored

    @property
    def is_new(self) -> bool:
        return self.file_path is not None and not self.already_exists


class _KeyRecordingDict(dict):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.used_keys = set()

    def __getitem__(self, key):
        self.used_keys.add(key)
        return super().__getitem__(key)


def validate_sample_file_path_pattern(pattern: str):
    """ Raises ValueError if the pattern can't give each sample its own path """
    trial_params = _KeyRecordingDict({k: 1 if k.endswith("_id") else k for k in PATTERN_KEYS})
    try:
        pattern % trial_params
    except KeyError as e:
        raise ValueError(f"Unknown placeholder {e}, valid placeholders are: {', '.join(PATTERN_KEYS)}") from e
    except (ValueError, TypeError) as e:
        raise ValueError(f"Invalid pattern ({e}) - placeholders are written %(name)s and a literal '%' as %%") from e
    if not trial_params.used_keys:
        raise ValueError("Pattern needs at least one placeholder, eg %(vcf_sample_name)s, "
                         "otherwise every sample would get the same file")


def get_vcf_samples_with_files(vcf: VCF) -> QuerySet[Sample]:
    """ In VCF column order, with what the pattern placeholders and existing files table read """
    return vcf.sample_set.select_related(
        "patient__external_pk", "extraction__specimen",
    ).prefetch_related("samplefilepath_set").order_by("pk")


def _resolve_sample_file_path(sample: Sample, pattern: str, user: User) -> tuple[Optional[str], Optional[str]]:
    """ returns (file_path, error) """
    params = {k: v for k, v in sample._get_sample_formatter_params(user).items() if v not in (None, "")}
    try:
        return pattern % params, None
    except KeyError as e:
        return None, f"No {e.args[0]}"
    except (ValueError, TypeError) as e:
        return None, str(e)


def resolve_sample_file_paths(vcf: VCF, pattern: str, file_type: SampleFileType,
                              user: User) -> list[SampleFilePathResolution]:
    """ The paths are shown to user, so a placeholder for a patient they can't view has no value """
    resolutions = []
    for sample in get_vcf_samples_with_files(vcf):
        file_path, error = _resolve_sample_file_path(sample, pattern, user)
        already_exists = any(sfp.file_type == file_type and sfp.file_path == file_path
                             for sfp in sample.samplefilepath_set.all())
        resolutions.append(SampleFilePathResolution(sample=sample, file_path=file_path, error=error,
                                                    already_exists=already_exists))
    return resolutions


def create_sample_file_paths(resolutions: list[SampleFilePathResolution], file_type: SampleFileType,
                             label: Optional[str]) -> list[SampleFilePath]:
    """ Additive only - errored and already present samples are skipped, existing rows are left alone.
        SampleFilePath has no unique constraint (databases already hold duplicates) so already_exists is the dedupe """
    new_sample_file_paths = [
        SampleFilePath(sample=r.sample, file_type=file_type, label=label or None, file_path=r.file_path)
        for r in resolutions if r.is_new
    ]
    return SampleFilePath.objects.bulk_create(new_sample_file_paths)
