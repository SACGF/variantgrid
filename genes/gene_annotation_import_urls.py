"""
Canonical form for GeneAnnotationImport.url, and what the URL says about the release it's from

The URL is how GeneAnnotationImportManager decides whether it has already seen a GTF/GFF,
so the same underlying annotation recorded under a different scheme or file format
produces a second GeneAnnotationImport row. Reducing URLs to a canonical form lets those
be recognised as the same import.

RefSeq and Ensembl name the release in the URL, which is what release_name_from_url and
release_name_date read. GeneAnnotationRelease.version is a hand-typed label, so can't be parsed.
"""
import re
from datetime import date
from typing import Optional

from django.utils.dateformat import format as date_format

# The release is a directory, eg '/9606/110/', '/9606/GCF_000001405.40-RS_2025_08/', '/ANNOTATION_RELEASE.105/',
# '/release-116/', '/geneset/2022_06/'
_RELEASE_NAME_PATTERNS = [
    re.compile(r"/annotation_releases/\d+/(?:GCF_\d+\.\d+-)?([^/]+)/"),
    re.compile(r"/ANNOTATION_RELEASE\.([^/]+)/"),
    re.compile(r"/release-(\d+)/"),
    re.compile(r"/geneset/([^/]+)/"),
]
_DAY_PATTERN = re.compile(r"\.(\d{4})(\d{2})(\d{2})$")  # '105.20220307'
_MONTH_PATTERN = re.compile(r"(?:^|_)(\d{4})_(\d{2})$")  # 'RS_2025_08', '2022_06'


def canonical_import_url(url: str) -> str:
    """ https, and Ensembl GTF rather than GFF3 - the form cdot records """
    scheme, separator, rest = url.partition("://")
    # UTA imports are a database connection, not a file - leave them exactly as they are
    if not separator or scheme == "postgresql":
        return url

    # Ensembl publish the same release as both GFF3 and GTF in sibling directories, and cdot reads
    # the GTF. Keyed on the directory rather than the extension because RefSeq archive files are
    # also named '.gff3.gz' but have no GTF equivalent.
    if "/gff3/" in rest:
        rest = rest.replace("/gff3/", "/gtf/").replace(".gff3.gz", ".gtf.gz")
    return "https://" + rest


def release_name_from_url(url: str) -> Optional[str]:
    """ What RefSeq/Ensembl call the release, eg 'RS_2025_08', '105.20220307', '116'. None if the URL doesn't say """
    for pattern in _RELEASE_NAME_PATTERNS:
        if m := pattern.search(url):
            return m.group(1)
    return None


def release_name_date(release_name: str) -> Optional[str]:
    """ The date in a release's name, only as precise as the name: '7 March 2022' or 'August 2025'. None for a plain
        number ('110', Ensembl '116'). RefSeq's is the day its transcripts were current, days before publication """
    try:
        if m := _DAY_PATTERN.search(release_name):
            return date_format(date(*map(int, m.groups())), "j F Y")
        if m := _MONTH_PATTERN.search(release_name):
            return date_format(date(*map(int, m.groups()), 1), "F Y")
    except ValueError:  # Digits that aren't a date
        pass
    return None
