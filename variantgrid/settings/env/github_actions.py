"""
Settings for running the unit test suite on GitHub Actions (.github/workflows/django-tests.yml).

The workflow sets DJANGO_SETTINGS_MODULE=variantgrid.settings.env.github_actions explicitly,
as hostname-based settings detection can't work on ephemeral CI runners.

Database credentials deliberately match the defaults in secret_settings.py (snpdb/snpdb@localhost),
which is what the workflow's postgres service container provides - so no settings_config.json
is needed on the runner.
"""
from variantgrid.settings.components.annotation_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.celery_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.default_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.seqauto_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import

WEB_HOSTNAME = 'localhost'
WEB_IP = '127.0.0.1'

ALLOWED_HOSTS = ["localhost", WEB_HOSTNAME, WEB_IP]

# Sign in with Google / GitHub (#3034) is on so its tests run
USE_SOCIAL_LOGIN = True
INSTALLED_APPS += SOCIAL_LOGIN_APPS
MIDDLEWARE = (*MIDDLEWARE[:-1], SOCIAL_LOGIN_MIDDLEWARE, MIDDLEWARE[-1])  # axes stays last
AUTHENTICATION_BACKENDS += (SOCIAL_LOGIN_AUTHENTICATION_BACKEND,)

ANNOTATION[BUILD_GRCH37].update({
    "annotation_consortium": "RefSeq",
})
ANNOTATION[BUILD_GRCH38].update({
    "annotation_consortium": "RefSeq",
    "enabled": True,
})

ANNOTATION[BUILD_T2TV2]["enabled"] = True

# Sparse test fastas: real contig names/lengths but almost all N - real sequence only in
# the regions the unit tests fetch. See variantgrid/data/reference/sparse_test_fastas/README.md
_SPARSE_TEST_FASTA_DIR = os.path.join(VARIANTGRID_REPO_REFERENCE_DIR, "sparse_test_fastas")
for _build in [BUILD_GRCH37, BUILD_GRCH38, BUILD_T2TV2]:
    _fasta_basename = os.path.basename(ANNOTATION[_build]["reference_fasta"])
    ANNOTATION[_build]["reference_fasta"] = os.path.join(_SPARSE_TEST_FASTA_DIR, _fasta_basename)
