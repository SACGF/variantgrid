"""
Third-party code, fonts, images and services VariantGrid ships or relies on, for the credits page.

Entry points: `load_third_party()` reads `variantgrid/third_party.toml` (vendored static files, front-end code bundled
in Python packages, icon and image credits); `python_packages()` lists the direct dependencies in `requirements.in`
with their installed version, licence and homepage. Annotation data sources are `annotation/source_terms.py`.
"""
import importlib.metadata
import re
import tomllib
from dataclasses import dataclass
from functools import cache
from pathlib import Path

from django.conf import settings

THIRD_PARTY_MANIFEST = Path(settings.BASE_DIR) / "variantgrid" / "third_party.toml"
REQUIREMENTS_IN = Path(settings.BASE_DIR) / "requirements.in"
DEFAULT_STATIC_DIR = Path(settings.BASE_DIR) / "variantgrid" / "static_files" / "default_static"


@dataclass(frozen=True)
class PythonPackage:
    name: str
    version: str
    licence: str
    url: str


@cache
def load_third_party() -> dict:
    with open(THIRD_PARTY_MANIFEST, "rb") as f:
        return tomllib.load(f)


def requirement_names() -> list[str]:
    names = []
    for line in REQUIREMENTS_IN.read_text().splitlines():
        if re.match(r"[A-Za-z]", line):
            names.append(re.split(r"[\s<>=!~;\[]", line, maxsplit=1)[0])
    return names


def _metadata_licence(metadata) -> str:
    if licence := metadata.get("License-Expression"):
        return licence
    classifiers = [c.rsplit(" :: ", 1)[-1] for c in metadata.get_all("Classifier") or [] if c.startswith("License ::")]
    if classifiers:
        return "; ".join(classifiers)
    licence = (metadata.get("License") or "").strip()
    if licence and licence != "UNKNOWN" and "\n" not in licence:
        return licence
    return ""


def _metadata_url(metadata) -> str:
    if url := metadata.get("Home-page"):
        return url
    project_urls = [u.split(",", 1)[1].strip() for u in metadata.get_all("Project-URL") or [] if "," in u]
    return project_urls[0] if project_urls else ""


@cache
def python_packages() -> list[PythonPackage]:
    """ Read once per process: installed versions change only with a restart """
    overrides = load_third_party().get("python_licence_overrides", {})
    packages = []
    for name in requirement_names():
        metadata = importlib.metadata.metadata(name)
        licence = overrides.get(name) or _metadata_licence(metadata)
        packages.append(PythonPackage(name=metadata["Name"], version=metadata["Version"], licence=licence,
                                      url=_metadata_url(metadata)))
    return sorted(packages, key=lambda p: p.name.lower())
