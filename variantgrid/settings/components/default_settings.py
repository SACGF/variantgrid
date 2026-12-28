"""

Global settings - these are loaded then overwritten in hostname specific files

See __init__.py in this dir for details

"""

import os
import re
import socket
import sys
import tempfile
from collections import defaultdict

from library.django_utils.django_secret_key import get_or_create_django_secret_key
from library.genomics.vcf_enums import VCFSymbolicAllele
from library.git import Git

# if certain user settings are not relevant for the environment, list the columns in this
from variantgrid.settings.components.secret_settings import get_secret, get_secrets
from variantgrid.settings.components.settings_paths import (
    ANNOTATION_BASE_DIR,
    BASE_DIR,
    PRIVATE_DATA_ROOT,
    SETTINGS_DIR,
)
from variantgrid.settings.components.social_login_settings import *  # noqa: F403 # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.tso500_settings import *  # noqa: F403 # pylint: disable=wildcard-import, unused-wildcard-import

# Some settings are read only by third-party packages, so a grep of VariantGrid code finding nothing doesn't make
# one unused - check site-packages before removing it. Known ones, set here or in env files:
#   axes: AXES_*                                   termsandconditions: ACCEPT_TERMS_PATH, DEFAULT_TERMS_SLUG, TERMS_*
#   django-registration-redux: ACCOUNT_ACTIVATION_DAYS, REGISTRATION_FORM    django-avatar: AVATAR_THUMB_FORMAT
#   django-crispy-forms: CRISPY_*    django-compressor: COMPRESS_ENABLED    django-amazon-ses: AWS_SES_*
#   django-js-reverse: JS_REVERSE_OUTPUT_PATH      drf-spectacular: SPECTACULAR_SETTINGS
#   django-storages: AWS_S3_ACCESS_KEY_ID, AWS_S3_SECRET_ACCESS_KEY (from get_s3_secrets), AWS_DEFAULT_ACL
#   mozilla-django-oidc: LOGIN_REDIRECT_URL_FAILURE

CSRF_FAILURE_VIEW = 'variantgrid.views.csrf_error'

# used by
# python3 manage.py collectstatic_js_reverse
# after you need to refer to a JavaScript file, please checkin the resulting reverse.js
JS_REVERSE_OUTPUT_PATH = './variantgrid/static_files/default_static/django_js_reverse'

UPLOAD_RELATIVE_PATH = "data/uploads"  # Needed for FileSystemStorage
UPLOAD_DIR = os.path.join(BASE_DIR, UPLOAD_RELATIVE_PATH)
UPLOAD_ENABLED = True  # This disables uploading files or creating variants (eg if out of disk)
# A running UploadStep holds a lease its worker renews every UPLOAD_STEP_LEASE_HEARTBEAT_SECONDS
# (UploadStepLeaseHeartbeat); one whose lease has lapsed had its worker killed and is marked TIMED_OUT (#2188)
UPLOAD_STEP_LEASE_SECONDS = 600
UPLOAD_STEP_LEASE_HEARTBEAT_SECONDS = 60
# Request body / upload size is bounded by nginx (client_max_body_size); no Django-side cap needed.

# Absolute filesystem path to the directory that will hold GLOBALLY VISIBLE user-uploaded files.
# Example: "/var/www/example.com/media/"
MEDIA_ROOT = os.path.join(BASE_DIR, 'media_root')
MEDIA_URL = '/media/'

PYTHON_COMMAND = sys.executable
MANAGE_COMMAND = [PYTHON_COMMAND, os.path.join(BASE_DIR, "manage.py")]

# Need 5x as many as largest cohort for CohortNode zygosity query
DATA_UPLOAD_MAX_NUMBER_FIELDS = 5000

# if None, discordance emails wont be sent
DISCORDANCE_EMAIL = None

# if None, Emails to admins wont be sent, is the FROM email for emails sent form this server to admins
ADMIN_EMAIL_NOTIFICATION = None
# Enable to have contact us functionality
CONTACT_US_ENABLED = False

# "Forgot your password?" on the login page, emailing a link to set a new one from DEFAULT_FROM_EMAIL. For deployments
# whose accounts have a password here (not OIDC or LDAP) and that can send email - needs SEND_EMAILS
LOGIN_PASSWORD_RESET_LINK = False

# Public "Data & privacy" page (#2852), linked from the login page. None hides the link and the page 404s.
# A dict of plain text for this deployment, every key optional:
#   "hosting": where the server and its data are, "backups": what is backed up and for how long,
#   "intended_use": what data the server is for, "shared_data": data shared with every user (eg demo VCFs),
#   "outside_eu": True adds the GDPR transfer warning for data from EU patients
DATA_PRIVACY = None

ACCOUNTS_EMAIL = None
# If you change this value you should run 'recalc' for all ClinicalContexts in admin
DISCORDANCE_ENABLED = False
# Only applies when DISCORDANCE_ENABLED is True. When False, classifications from
# labs flagged as research (LabClassificationSettings.research) do not participate in discordance detection.
DISCORDANCE_RESEARCH_ENABLED = True

# What this deployment is used for. Annotation data whose licence rules a use out
# (annotation/vep_config.py:LICENCE_RESTRICTED_VEP_CONFIG_KEYS, eg AlphaGenome merged splicing - non-commercial,
# not for diagnostic procedures) is never passed to VEP, pinned or shown, even when its file is configured.
# A research deployment sets DEPLOYMENT_DIAGNOSTIC_USE = False
DEPLOYMENT_COMMERCIAL_USE = False
DEPLOYMENT_DIAGNOSTIC_USE = True

ALLELE_ORIGIN_NOT_PROVIDED_BUCKET = "U"
# If allele origin isn't provided, what bucket do we group it in
# "U" for Unknown, "G" for Germline, and "S" for Somatic

UNIT_TEST = sys.argv[1:2] == ['test']
DEBUG = False  # Development environments opt-in via their env_developers settings file
# If SEND_EMAILS is False, all emails that would go through EmailLog will still be record but wont be sent
# Good for test environments where you don't want to spam test accounts
SEND_EMAILS = False
# Email the recipient of each new inbox message (e.g. "VCF import complete"), as well as showing it in the inbox
USER_MESSAGES_EMAIL_NOTIFY = False
# Hosts/domain names that are valid for this site; required if DEBUG is False
# See https://docs.djangoproject.com/en/1.5/ref/settings/#allowed-hosts
ALLOWED_HOSTS = ["localhost"]

ADMINS = (
    # ('Your Name', 'your_email@example.com'),
)

AVATAR_PROVIDERS = (
    'avatar.providers.PrimaryAvatarProvider',
    'library.django_utils.avatar.SpaceThemedAvatarProvider',
)
AVATAR_THUMB_FORMAT = "PNG"

MANAGERS = ADMINS

DEFAULT_AUTO_FIELD = "django.db.models.AutoField"

DATABASES = {
    'default': {
        'ENGINE': 'psqlextra.backend',
        'NAME': get_secret('DB.name'),
        'USER': get_secret('DB.user'),
        'PASSWORD': get_secret('DB.password'),
        'HOST': get_secret('DB.host'),
        # Empty for localhost through domain sockets or '127.0.0.1' for localhost through TCP.
        'PORT': get_secret('DB.port'),  # Set to empty string for default.
        'CONN_MAX_AGE': 60,  # Reuse DB connections
        # Reused connections can be closed server side (restart, pg_terminate_backend) - ping and
        # reconnect rather than handing a dead socket to the next request
        'CONN_HEALTH_CHECKS': True,
        # Postgres compiles any query whose estimated cost is over jit_above_cost, and ours (grids joining dozens
        # of tables for the user's columns) take seconds to compile and milliseconds to run. Long scans run no
        # faster with it (#3111). A query that does benefit can use pg_settings(jit="on")
        'OPTIONS': {'options': '-c jit=off'},
    }
}

TEST_RUNNER = "variantgrid.test_runner.VariantGridTestRunner"

# DB load / DOS protection - see variantgrid_private #1502
# Global statement_timeout applied to every connection (see variantgrid/wsgi.py)
DATABASE_STATEMENT_TIMEOUT_SECONDS = 10 * 60
# "Major operations" are expensive requests (eg analysis node grids). We cap how many a single
# user can run concurrently, and bound each one's DB query time, to stop accidental/malicious DOS.
MAJOR_OPERATION_LIMITS_ENABLED = True
MAJOR_OPERATION_MAX_CONCURRENT_PER_USER = 20
MAJOR_OPERATION_STATEMENT_TIMEOUT_SECONDS = 5 * 60
MAJOR_OPERATION_SLOT_EXPIRE_SECONDS = 10 * 60  # Safety TTL so a crashed request frees its slot

CACHE_HOURS = 48
TIMEOUT = 60 * 60 * CACHE_HOURS
REDIS_PORT = 6379
CACHE_VERSION = 59  # increment to flush caches (eg if invalid due to upgrade)
if UNIT_TEST:
    # In-process cache, so tests don't read/write the dev Redis (state leaking between runs)
    CACHES = {
        'default': {
            "BACKEND": "django.core.cache.backends.locmem.LocMemCache",
            "LOCATION": "default",
        },
        'debug-panel': {
            "BACKEND": "django.core.cache.backends.locmem.LocMemCache",
            "LOCATION": "debug-panel",
        },
    }
    # Django's PBKDF2 is ~1s per hash (1.5M iterations) and the suite creates ~75 users. Nothing
    # asserts on the hash format, and client.login() works because the same hasher verifies.
    PASSWORD_HASHERS = ["django.contrib.auth.hashers.MD5PasswordHasher"]
else:
    CACHES = {
        'default': {
            "BACKEND": "library.django_utils.redis_cache.UnpickleTolerantRedisCache",
            "LOCATION": "redis://127.0.0.1:%d/1" % REDIS_PORT,
            'TIMEOUT': TIMEOUT,
            'VERSION': CACHE_VERSION,
        },
        'debug-panel': {
            "BACKEND": "library.django_utils.redis_cache.UnpickleTolerantRedisCache",
            "LOCATION": "redis://127.0.0.1:%d/1" % REDIS_PORT,
            'TIMEOUT': TIMEOUT,
            'OPTIONS': {
                'MAX_ENTRIES': 200
            }
        },
    }

# Local time zone for this installation. Choices can be found here:
# http://en.wikipedia.org/wiki/List_of_tz_zones_by_name
TIME_ZONE = 'Australia/Adelaide'
DATE_FORMAT = "%-d/%-m/%y"

AVAILABLE_TZS = [
    "Australia/ACT",
    "Australia/Adelaide",
    "Australia/Brisbane",
    "Australia/Broken_Hill",
    "Australia/Canberra",
    "Australia/Currie",
    "Australia/Darwin",
    "Australia/Eucla",
    "Australia/Hobart",
    "Australia/LHI",
    "Australia/Lindeman",
    "Australia/Lord_Howe",
    "Australia/Melbourne",
    "Australia/NSW",
    "Australia/North",
    "Australia/Perth",
    "Australia/Queensland",
    "Australia/South",
    "Australia/Sydney",
    "Australia/Tasmania",
    "Australia/Victoria",
    "Australia/West",
    "Australia/Yancowinna"
]

# Language code for this installation. All choices can be found here:
# http://www.i18nguy.com/unicode/language-identifiers.html
LANGUAGE_CODE = 'en-us'

# If you set this to False, Django will make some optimizations so as not
# to load the internationalization machinery.
USE_I18N = False

# If you set this to False, Django will not use timezone-aware datetimes.
USE_TZ = True

# If you set this to True (and setup everything else required) the app
# will do auth through OIDC
USE_OIDC = False
MAINTENANCE_MODE = get_secret("SECURITY.maintenance_mode")  # If true, only non-bot admin users will be able to login, currently only works for ODIC
OIDC_REQUIRED_GROUP = None
# DRF bearer tokens must be issued to OIDC_RP_CLIENT_ID (azp) or name it in aud. List any other Keycloak clients
# (eg a separate API/CLI client) whose access tokens the API should accept - not another environment's client
OIDC_API_EXTRA_CLIENT_IDS = []
OIDC_USER_SERVICES = None

VARIANTGRID_APP_DIR = os.path.join(BASE_DIR, "variantgrid")
_VARIANTGRID_REPO_REFERENCE_DIR = os.path.join(VARIANTGRID_APP_DIR, "data", "reference")

MUTATIONAL_SIGNATURE_CALCULATOR = "Mutational Signature Calculator"
MUTATIONAL_SIGNATURE_ITERATIONS = 100
MUTATIONAL_SIGNATURE_SAMPLING_FRACTION = 0.8
MUTATIONAL_SIGNATURE_DATA_DIR = os.path.join(_VARIANTGRID_REPO_REFERENCE_DIR, "mutational_signatures")
MUTATIONAL_SIGNATURE_DATA_FILE = os.path.join(MUTATIONAL_SIGNATURE_DATA_DIR, "signatures_probabilities.sorted.txt")
MUTATIONAL_SIGNATURE_INFO_FILE = os.path.join(MUTATIONAL_SIGNATURE_DATA_DIR, "signature_analysis_data.formatted.txt")

VARIANT_ANNOTATION_VALIDATE = True  # only turn off in dev environments
VARIANT_ANNOTATION_TRANSCRIPT_PREFERENCES = ['lrg_identifier', 'refseq_transcript_accession', 'ensembl_transcript_accession']
# Use highest TranscriptVersion canonical, set False to use representative transcript (ie VEP pick = variant annotation)
VARIANT_TRANSCRIPT_USE_TRANSCRIPT_CANONICAL = True
# When a variant has more than this many annotated transcripts, only show the top ones (by importance) on
# the variant details transcript selection table, collapsing the rest behind a toggle. Set None to show all.
# Important transcripts (selected/representative/canonical/tagged) are always shown regardless of this limit.
VARIANT_TRANSCRIPT_SELECT_MAX_SHOWN = 8

VARIANT_ZYGOSITY_GLOBAL_COLLECTION = "global"
# Skip samples from variant zygosity counts when their vcf_sample_name matches this regex (e.g. "^VALIDATION_")
VARIANT_ZYGOSITY_COUNT_EXCLUDE_SAMPLE_NAME_REGEX = None

PREFER_ALLELE_LINKS = False

# ClinGen Allele Registry paper - https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6519371/
# A cohort of this many samples from more than one VCF gets a size warning on the membership save bar: the
# genotype rebuild is one long database INSERT. The joint-call advice is shown for any multi-VCF cohort (#404)
COHORT_GENOTYPE_REBUILD_LARGE_SAMPLES = 50

CLINGEN_ALLELE_REGISTRY_DOMAIN = "https://reg.genome.network"
CLINGEN_ALLELE_REGISTRY_BATCH_SIZE = 1000
CLINGEN_ALLELE_REGISTRY_MAX_RECORDS = 2000
# From paper: The maximal nucleotide (transcript or genomic) allele size is 10,000 bp
CLINGEN_ALLELE_REGISTRY_LOGIN = get_secret("CLINGEN_ALLELE_REGISTRY.login")
CLINGEN_ALLELE_REGISTRY_PASSWORD = get_secret("CLINGEN_ALLELE_REGISTRY.password")
CLINGEN_ALLELE_REGISTRY_MAX_MANUAL_REQUESTS = 10_000  # On nodes and VCFs
CLINGEN_ALLELE_REGISTRY_REQUIRE_REF_ALLELE = True
CLINGEN_ALLELE_REGISTRY_REATTEMPT_WITH_ACTUAL_REF = True
CLINGEN_ALLELE_REGISTRY_MAX_CACHE_DAYS = 180  # Set to None to last forever. 180 = ~6 months

# External service clients. Tests use implementations serving recorded data, so they neither depend on the services
# being up nor take the latency of calling them. Each mock raises when asked for something its recordings don't cover,
# naming the fixture to add. Settings rather than the test runner, so parallel test workers get them too
CLINGEN_ALLELE_REGISTRY_API_CLASS = "snpdb.clingen_allele_api.ClinGenAlleleRegistryAPI"
TRANSCRIPT_SEQUENCE_FETCHER_CLASS = "genes.transcript_sequence_retrieval.TranscriptSequenceFetcher"
if UNIT_TEST:
    CLINGEN_ALLELE_REGISTRY_API_CLASS = "snpdb.tests.utils.mock_clingen_api.MockClinGenAlleleRegistryAPI"
    TRANSCRIPT_SEQUENCE_FETCHER_CLASS = "genes.tests.utils.mock_transcript_sequence_retrieval.MockTranscriptSequenceFetcher"

# --- MatchMaker Exchange -------------------------------------------------
# Patient-centric, phenotype-aware rare-disease matching federation (GA4GH mme-apis v1.1).
# Disabled by default; enable per-deployment - needs incoming connections (ie on internet)
MME_ENABLED = False

# Are we a test instance? Sets `"test": true` on outbound patient profiles and reports
# `production: false` on /heartbeat, so a peer sees the same answer either way. Set False
# only after certifying against a target node's test instance.
MME_TEST = True

# Our own contact details, sent as the `contact` block on every outbound patient.
# Public info, not secret. Blank by default - each deployment that enables MME fills these
# in via its per-host env settings file (see vgaws.py). Required to submit.
MME_CONTACT = {
    "name": "",
    "href": "",         # e.g. "mailto:mme@example.org"
    "institution": "",
    "email": "",        # preferred over a mailto: href since v1.1
}

# Remote nodes we can submit to: public base_url + api_version as plain config; the
# token THEY issued to us is the only secret, pulled via get_secret(). Peers issue these
# after approval, so this stays empty here and is filled in per-deployment.
# disclaimer/terms are the node's published baseline, transcribed from
# https://github.com/ga4gh/mme-apis/tree/master/disclaimers - a live /match response wins.
MME_NODES = {
    # api_version is what THAT node speaks - see https://github.com/ga4gh/mme-apis/wiki/Endpoints
    # (most of the federation is v1.0 only; GeneMatcher also offers v1.1). Defaults to 1.0.
    # "decipher": {"base_url": "https://www.deciphergenomics.org/mmapi/v1", "api_version": "1.0",
    #              "token": get_secret("MME.decipher_token", mandatory=False),
    #              "disclaimer": "", "terms": ""},
    # "genematcher": {"base_url": "https://genematcher.org/mmapi", "api_version": "1.1",
    #                 "token": get_secret("MME.genematcher_token", mandatory=False),
    #                 "disclaimer": "", "terms": ""},
}

# Tokens WE issue to peer nodes to call OUR inbound endpoints, keyed by the peer's node id
# (same keys as MME_NODES). One per peer so inbound queries can be attributed and a single
# peer revoked. mandatory=False so deployments without the MME secret block still load.
MME_INBOUND_TOKENS = {
    # "genematcher": get_secret("MME.inbound_token_genematcher", mandatory=False),
    # "decipher": get_secret("MME.inbound_token_decipher", mandatory=False),
}

# Which identifier form goes in the outbound `genomicFeatures[].gene.id`. Ensembl id,
# Entrez id and HGNC symbol have all been legal since v1.0, but v1.1 puts Ensembl first and
# 2.0 makes it mandatory - so default there, carrying the symbol and Entrez id alongside as
# `_geneName`/`_entrezGeneID` for peers that key on those. "symbol" publishes the bare
# symbol as we did before v1.1, for a deployment with no Ensembl gene annotation loaded.
# Inbound matching resolves every form either way, so this is an outbound choice only.
MME_GENE_ID_PREFERENCE = "ensembl"

# Follow EXACT OntologyTermRelations to alias each condition term into the ontology
# form MME expects (e.g. a MONDO diagnosis -> its EXACT-equivalent OMIM for `disorders`).
# These are lossless, same-concept aliases. On by default; labs that curate in MONDO
# need this to produce any `disorders`. Off = send only terms already in MME's ontology.
MME_ONTOLOGY_SNAKE_EXACT = True

# Expand a curated disease term to its *typical* HPO phenotypes (disease -> phenotype is
# NOT an equivalence, so this is approximate and not "observed" in the patient). Off by
# default; turn on to widen the phenotype match surface, accepting looser matches.
MME_ONTOLOGY_PHENOTYPE_EXPANSION = False

# Standing disclaimer sent as the request-level `disclaimer`, so receiving curators
# know some phenotype terms may be ontology-derived and matches may be approximate.
MME_DISCLAIMER = (
    "Some phenotype (HPO) terms may be derived from the curated diagnosis via ontology "
    "cross-references and were not necessarily directly observed; terms carry a "
    "`_derivedFrom` field where so derived. Please contact us to confirm before acting "
    "on a match."
)

# Our own terms of use, sent alongside MME_DISCLAIMER on outbound requests and returned
# on our inbound /match and /metrics responses.
MME_TERMS = ""

# From-address for match notifications. Required (with SEND_EMAILS) when MME_ENABLED -
# email sending is silently a no-op without it (system check variantgrid.E007).
MME_FROM_EMAIL = None

# --- Beacon v2 ------------------------------------------------------------
# GA4GH Beacon v2 genomic data-sharing endpoint (#1661). Variant-centric discovery:
# "does this database contain an allele at chrom:pos ref>alt on assembly?", tiered
# (boolean -> count -> record) by requester permission.
# Off everywhere by default; only vgaws.py (prod) and vgtest2.py (test) turn it on.
BEACON_ENABLED = False
BEACON_CONFIG = {
    # Static metadata served by the framework endpoints (/info, /service-info, /map).
    # Placeholders - a deployment that enables Beacon overrides these in its env file.
    "beacon_id": "org.variantgrid.beacon",       # reverse-DNS id; override per deployment
    "name": "VariantGrid Beacon",
    "api_version": "v2.0.0",
    "environment": "prod",                        # prod | test | dev | staging
    "organization": {
        "id": "",
        "name": "",
        "welcome_url": "",
        "contact_url": "",                        # e.g. "mailto:..."
    },
    "default_granularity": "boolean",             # tier for anonymous requests
    "max_granularity": "record",                  # ceiling; per-request clamped by auth
}

# Small-count anonymity floor for the observations dataset: exact counts below this are
# suppressed (the resultSet drops to boolean presence) to limit membership-inference
# risk. Behind a setting so a later security pass can tune it. The classification
# dataset is exempt (each record is already a deliberate public share).
BEACON_MIN_REPORTABLE_COUNT = 5

# Outbound: query external Beacons from the variant page. On by default - each node is gated
# (see beacon/query_targets.py) so a variant only fans out to the servers whose domain it
# matches, and a slow or dead node degrades to an error row rather than blocking the page.
# A deployment can set this False to drop the panel entirely.
BEACON_OUTBOUND_ENABLED = True
BEACON_QUERY_TIMEOUT = 5          # per-node seconds; keep small - remote Beacons vary wildly
BEACON_QUERY_CACHE_DAYS = 7       # cache each (variant, node) result; live-refresh on expiry
# Remote nodes we can query. Each entry: public base_url + api_version, a `type` selecting the
# query target/gate (see beacon/query_targets.py - "cnv" for copy-number Beacons, "snv" for
# sequence Beacons), an optional `assemblies` allow-list, and an optional `token` (the only
# secret, via get_secret(mandatory=False)) for nodes whose count/record tier requires one.
# Only openly-queryable v2 servers that answer an exact coordinate query belong here: most
# public Beacons are unreachable or auth-gated, and a node that cannot answer is worse than
# no node at all - it renders as a negative.
BEACON_QUERY_NODES = {
    # Germline sequence variants: gnomAD v4.1 (GRCh38), gnomAD v2.1.1 exomes + GCAT (GRCh37).
    # The "-demo" host is the real service: its /info reports environment "prod" - don't "fix"
    # this URL. The two cleaner-looking alternatives are both dead ends: af-beacon.ega-archive.org
    # is only the browser UI (not an API), and beacon.ega-archive.org (advertised as this node's
    # own /info "alternativeUrl") completes TLS but never answers - it hangs until timeout.
    "ega_af": {"base_url": "https://af-ega-beacon-demo.ega-archive.org/api", "api_version": "v2.2.0",
               "type": "snv", "assemblies": ["GRCh37", "GRCh38"]},
    # Somatic copy-number (bycon/progenetix family) - symbolic <DEL>/<DUP>, GRCh38 only.
    "progenetix": {"base_url": "https://progenetix.org/beacon", "api_version": "v2.0.0",
                   "type": "cnv", "assemblies": ["GRCh38"]},
    "cancercelllines": {"base_url": "https://cancercelllines.org/beacon", "api_version": "v2.0.0",
                        "type": "cnv", "assemblies": ["GRCh38"]},
}

NO_DNA_CONTROL_REGEX = "(^|[^a-zA-Z])NDC([^a-zA-Z]|$)"  # No DNA Control - e.g. _NDC_ or -NDC_

VCF_DOWNLOAD_ADMIN_ONLY = False
VCF_IMPORT_NO_DNA_CONTROL_SAMPLE_REGEX = None
VCF_IMPORT_FILE_SPLIT_ROWS = 50000
# Uploaded VCFs have their first SNVs' REF bases checked against the build they're imported as (#2030). A wrong
# build mismatches ~75% (chance). Over WARN the import carries an error to accept, over FAIL it stops.
VCF_IMPORT_REF_CHECK_SNVS = 1000
VCF_IMPORT_REF_MISMATCH_WARN_FRACTION = 0.05
VCF_IMPORT_REF_MISMATCH_FAIL_FRACTION = 0.5
# The INFO keys a CNV caller names the gene of a whole-gene call in - DRAGEN's TSO500 CNV output
# writes SEGID. A VCF declaring one is imported as gene-level copy number events rather than
# coordinates (@see snpdb.gene_level_variants), so this decides what claims the file at upload, the
# way VCFConstant.COPY_NUMBER_FIELDS decides which key the copy ratio is read from
VCF_GENE_LEVEL_SEGMENT_FIELDS = ("SEGID",)
VCF_IMPORT_SKIP_RECORD_REGEX = {
    "Fusion": "VARTYPE=fusion",
}

VCF_IMPORT_COMMON_FILTER_INFO = "VG_GNOMAD_AF"
VCF_IMPORT_COMMON_FILTERS = {
    # If the filenames don't start with "/" they're relative to ANNOTATION_VEP_BASE_DIR
    "GRCh37": {
        "gnomad_af_filename": "annotation_data/GRCh37/gnomad_GRCh37_af_greater_than_5.contigs.vcf.bgz",
        "gnomad_version": "2.1.1",
        "gnomad_af_min": 0.05,
        "clinical_significance_max": "3",
    },
    "GRCh38": {
        # Intersection of gnomAD 4.0 and 4.1 AF>5 so the common partition is valid (skippable) under either
        # version - @see issue #1582. "additional_gnomad_versions" lists the extra versions beyond "gnomad_version".
        "gnomad_af_filename": "annotation_data/GRCh38/gnomad4.0_and_4.1_GRCh38_af_greater_than_5.intersection.stripped.vcf.gz",
        "gnomad_version": "4.1",
        "additional_gnomad_versions": ["4.0"],
        "gnomad_af_min": 0.05,
        "clinical_significance_max": "3",
    },
    "T2T-CHM13v2.0": {
        "gnomad_af_filename": "annotation_data/T2T-CHM13v2.0/gnomad4.1.t2t_liftover_ref_swaps_T2T-CHM13v2.0_af_greater_than_5.stripped.vcf.gz",
        "gnomad_version": "4.1.t2t_liftover_ref_swaps",
        "gnomad_af_min": 0.05,
        "clinical_significance_max": "3",
    }
}


COMPANY = None  # Used for gene list categories

GENERATED_DIR = os.path.join(MEDIA_ROOT, 'generated')

# A del/dup/delins reference sequence longer than this is omitted whole, not truncated: 0 always gives "del",
# 10 gives "delC" and plain "del" for 11 bases or more
HGVS_MAX_REF_ALLELE_LENGTH = 0
HGVS_VALIDATE_REFSEQ_TRANSCRIPT_LENGTH = True
HGVS_MAX_SEQUENCE_LENGTH = 50_000
HGVS_MAX_SEQUENCE_LENGTH_REPRESENTATIVE_TRANSCRIPT = 200_000
HGVS_RETRIEVE_TRANSCRIPT_SEQUENCE = False  # Biocommons only - attempt to retrieve transcript sequence (slower)

PATIENTS_READ_ONLY_SHOW_AGE_NOT_DOB = False
# If set, patient phenotype text containing this string is treated as unreviewed:
# matched ontology terms will not be persisted to the DB (PhenotypeDescription / TextPhenotypeMatch).
# Users can still see live preview matches on the patient page along with a warning.
# Set to None / empty to disable.
PATIENT_PHENOTYPE_EXCLUDE_STRING = "----needs human review"
# How long a parked extraction reference stays Pending before it needs a human - past this it is a
# real mismatch rather than feeds arriving out of order. Same window Mocha settled on
PATIENT_EXTRACTION_MATCH_PENDING_DAYS = 3
# Deployments with no tracking system to quote identifiers: a regex read against a VCF sample name,
# whose 'extraction' named group is the extraction's reference_id. Only consulted where nothing was
# posted, so it can never override a client. The group names only the extraction, and reference_id is
# unique per specimen rather than globally, so a match under two specimens parks as Needs attention
PATIENT_EXTRACTION_SAMPLE_NAME_REGEX = None  # eg r"(?P<extraction>\d{10}[A-Z])$"
# Dotted path to a str -> str function giving Specimen / Extraction reference_ids one canonical form
PATIENT_SPECIMEN_REFERENCE_NORMALIZER = None
# An external_manager the API doesn't recognise is a typo on an intranet deployment, where the set of
# tracking systems is known - so only a superuser creates one via the API. A public server taking
# records from systems it has never seen would set this False
PATIENTS_API_EXTERNAL_MANAGER_CREATE_ADMIN_ONLY = True
IMPORT_PROCESSING_DIR = os.path.join(PRIVATE_DATA_ROOT, 'import_processing')
IMPORT_PROCESSING_DELETE_TEMP_FILES_ON_SUCCESS = True
if UNIT_TEST:
    # A test that builds an UploadPipeline writes pipeline_<test-db pk> wherever this points, and test-db
    # pks collide with the dev database's - so keep the suite out of the real tree entirely (#928).
    # VariantGridTestRunner.teardown_test_environment removes this
    IMPORT_PROCESSING_DIR = os.path.join(tempfile.gettempdir(), "variantgrid_unit_test_import_processing")

# Where partition dump files are written when an archivable model (VAV, ClinVarVersion, CohortGenotypeCollection, ...)
# is archived via the pre-drop archival pipeline (#1537).
PARTITION_ARCHIVE_DIR = "/data/database/partition_dumps/"

# @see https://github.com/SACGF/variantgrid/wiki/Liftover
LIFTOVER_CLASSIFICATIONS = True
LIFTOVER_TO_CHROMOSOMES_ONLY = True  # False = Liftover to alt/patches
LIFTOVER_DBSNP_ENABLED = False  # Default=False - doesn't work so well due to dbSNP IDs being for loci
# Alleles per liftover pipeline. Everything for a batch (alleles, variant coordinates, AlleleLiftover
# records) is held in memory while the VCF is written, so a whole-database liftover needs to be split up
LIFTOVER_BATCH_SIZE = 10_000

LIFTOVER_BCFTOOLS_ENABLED = True
# bcftools lifts a symbolic variant's POS only and keeps its length (freeseek/score#27), so a long one's END
# can be off - see snpdb/bcftools_liftover.py:check_bcftools_coordinate_limits
LIFTOVER_BCFTOOLS_SYMBOLIC = False
# Also lets a symbolic del/dup/inv shorter than this through, lifted over as its explicit sequence (#1358)
LIFTOVER_BCFTOOLS_MAX_LENGTH = 1000
LIFTOVER_BCFTOOLS_PLUGIN_DIR = "/usr/share/bcftools/plugins"
# When False (default), BCFTools liftover SWAP=1 variants are rejected and the AlleleLiftover
# is marked ERROR rather than inserting the swapped variant. VariantGrid lifts variants (not
# genotypes), so a SWAP=1 record means the sample allele is already reference in the destination
# build — storing it as a novel variant would be wrong.
# Set True only to restore the legacy behavior (swap REF/ALT and insert). See SACGF/variantgrid_private#3763
LIFTOVER_BCFTOOLS_ALLOW_SWAP = False

BCFTOOLS_COMMAND = "bcftools"  # if not absolute, needs to be in path

# Pfam protein domains are fetched per-gene from the InterPro API the first time a gene's graph is
# viewed, then cached in PfamDomains - @see https://github.com/SACGF/variantgrid/issues/1554
PFAM_INTERPRO_LAZY_DOMAINS = True
PFAM_INTERPRO_API_URL = "https://www.ebi.ac.uk/interpro/api"
PFAM_INTERPRO_TIMEOUT_SECONDS = 30
PFAM_INTERPRO_MAX_WORKERS = 8
# Genes with a lot of UniProt sequences would otherwise stall a page - whatever hasn't come back by
# then is left unstamped, and picked up by the next view
PFAM_INTERPRO_DEADLINE_SECONDS = 20

PANEL_APP_CACHE_DAYS = 7  # Automatically re-check after this time
GENE_RELATION_PANEL_APP_LIVE_UPDATE = False  # Use GenCC cached result if False, poll panel app if True

# "PanelApp Australia"

# Non-authenticated (no login) sample gene matrix - the 'public_global_sample_gene_matrix' URL, off by default
PUBLIC_SAMPLE_GENE_MATRIX_GENOME_BUILD = None  # Must be set if system has multiple genome builds
PUBLIC_SAMPLE_GENE_MATRIX_GENE_LIST_ID = None  # Sample gene matrix of these genes
PUBLIC_SAMPLE_GENE_MATRIX_SHOW_PRIVATE_SAMPLES = False  # True = show all samples
PUBLIC_SAMPLE_GENE_MATRIX_TYPE = 'Damage'
PUBLIC_SAMPLE_GENE_MATRIX_HIGHLIGHT_GENE_SYMBOLS = []

PROCESSED_BED_FILES_DIR = os.path.join(PRIVATE_DATA_ROOT, 'processed_bed_files')
INTERSECT_BED_SCRIPT = os.path.join(BASE_DIR, 'scripts', 'intersect_bed_and_upload_variant_collection.sh')

PUBLIC_GROUP_NAME = "public"
LOGGED_IN_USERS_GROUP_NAME = "logged_in_users"

# key/value = Organization.group_name : lab group name pattern. Both are created if missing; the lab pattern is
# filled with User values. A pattern with user values gives each user a private lab in a holding organisation, whose
# group they don't join, and lets them request their institution's lab (snpdb/models/models_lab_request.py).
# Not for OIDC deployments, where Keycloak owns group membership (system check variantgrid.E003)
USER_CREATE_ORG_LABS = {
    # "test_organization": "test_lab",
    # "test_organization": "user_group_%(username)s",
}

LAB_HEAD_MANAGE_MEMBERS = True

# key/value = Lab.group_name : why membership of this lab is managed outside VariantGrid. Shown on the
# lab Members page, and removal is disabled for these labs. Name whatever the lab head has to quote to
# whoever does own it.
LAB_EXTERNAL_MEMBERSHIP = {
}


# To use SeqAuto, your settings need to have:
# "from variantgrid.settings.defaults.seqauto_default_settings import *"
# after including this file
SEQAUTO_ENABLED = False

# Occasionally turn off if it helps with testing
# (Server Status page will freeze up if this is true and celery is not on)
CELERY_ENABLED = True

GENE_GRID_DEFAULT_ENRICHMENT_KITS = []
# Fields must be from GoldCoverageSummary and COLUMNS + LABELS must line up!
GENE_GRID_ENRICHMENT_KIT_COLUMNS = ['mean', 'min_mean', 'depth_20x_5th_percentile']
GENE_GRID_ENRICHMENT_KIT_COLUMN_TOOL_TIPS = ["original_transcript"] * len(GENE_GRID_ENRICHMENT_KIT_COLUMNS)
GENE_GRID_ENRICHMENT_KIT_COLUMN_LABELS = ["Mean", "Min Mean", "Depth 20x (5th percentile)"]
GENE_GRID_ENRICHMENT_KIT_COLUMN_LABEL_TOOL_TIPS = [None, None, None]
GENE_GRID_FAKE_GOLD_COVERAGE = False  # For user testing

GENES_DEFAULT_CANONICAL_TRANSCRIPT_COLLECTION_ID = None
VIEW_GENE_SYMBOL_SHOW_GENE_COVERAGE = False
VIEW_TRANSCRIPT_SHOW_CLASSIFICATIONS = True
VIEW_TRANSCRIPT_VERSION_SHOW_CLASSIFICATIONS = False

DEFAULT_COLUMNS_NAME = 'Default columns'

ANALYSIS_DUAL_SCREEN_MODE_FEATURE_ENABLED = False  # Currently broken
ANALYSIS_TEMPLATES_AUTO_SAMPLE = "Sample tab auto analysis"
ANALYSIS_TEMPLATES_AUTO_COHORT_EXPORT = "Cohort VCF Export auto analysis"
ANALYSIS_WARN_IF_NO_QC_GENE_LIST_MESSAGE = None  # disabled by default
# Which Patient -> Specimen -> Extraction -> Sample levels a SampleNode can be pointed at in its
# editor. A deployment with no patient data trims this down to just the sample
ANALYSIS_SAMPLE_NODE_LEVELS = ["S", "E", "P", "T"]
ANALYSIS_NODE_CACHE_Q = True
# Node dispatch throttles (see analysis.tasks.analysis_update_tasks). A single dispatch leases at
# most this many nodes for one analysis - a node finishing re-triggers the dispatcher, so a wide
# graph flows through in waves rather than flooding analysis_workers in one go
ANALYSIS_NODE_DISPATCH_MAX_NODES_PER_ANALYSIS = 50
# Backlog drain target: the periodic sweep tops the number of nodes actively being worked up to
# this, and does nothing while live work already fills it, so a big backlog (eg nodes bulk-set to
# DIRTY) never competes with analyses people are waiting on. 1 = only drain when completely idle
ANALYSIS_NODE_DISPATCH_BACKLOG_IN_FLIGHT_TARGET = 10
# How many backlog analyses one sweep will look at (each is a lease query, so bound the tick)
ANALYSIS_NODE_DISPATCH_BACKLOG_MAX_ANALYSES = 20
# #546: when a parent node's count is <= this, substitute its contribution to a child/sibling's
# query with a literal Q(pk__in=[...]) instead of re-running its full filter chain. Applies to all
# single-parent nodes and MergeNode inputs. 0 disables the substitution.
ANALYSIS_NODE_STORE_ID_SIZE_MAX = 1000
# A load taking longer than this logs a warning with its per-phase timings (which Rollbar picks up),
# so a slow load on a deployment arrives with the phase that took the time named. None disables it.
ANALYSIS_NODE_SLOW_LOAD_SECONDS = 30
ANALYSIS_RELATED_DOWNLOAD_OUTPUT_NODES = True  # Have download links on sample/vcf pages
# Fallback when no Global/Org/Lab/User override is set. None = always auto-load.
# Analysis nodes with at least this many variants don't auto-load their grid - the user clicks
# "Load variants" to run the row query.
ANALYSIS_NODE_GRID_AUTO_LOAD_MAX_VARIANTS = 50_000
# Analysis node grids sort in-DB via ORDER BY. Sorting by joined/unindexed columns (e.g. OMIM) on a
# large result set forces a full sort that blows the statement_timeout. At/above this row count we
# disable sorting entirely and fall back to ORDER BY -pk (indexed). Users filter down to re-enable.
ANALYSIS_GRID_SORT_MAX_ROWS = 10_000
# Analysis node Variant queries (grid pages, exports, loads, tag recounts) join 50+ relations once the
# grid's columns are selected. Past Postgres's join_collapse_limit (server default 8) the planner keeps
# the SQL's join order, starting from the whole variant table, and a selective filter such as a gene's
# overlap subquery is applied last - a 421 variant gene search grid took 2+ minutes and blew the
# statement_timeout. Node queries run under this limit instead (@see node_query_planner_settings); it
# is not set server-wide as the extra planning time regressed unrelated queries. None = server default.
ANALYSIS_NODE_QUERY_JOIN_COLLAPSE_LIMIT = 32
# pg_cancel_backend only signals the backend, so after cancelling a node's load we poll
# pg_stat_activity for up to this long waiting for those queries to actually stop - a caller that
# cancelled so it could drop partitions (analysis delete, version bump) would otherwise queue
# behind the locks it just asked to be released
ANALYSIS_NODE_CANCEL_WAIT_SECONDS = 5
# Node exports are cached per (node, version, user, filter set, export type) so accumulate much faster
# than the cohort/sample ones - a beat task drops the CachedGeneratedFile rows (and files) older than this
ANALYSIS_NODE_EXPORT_CACHE_DAYS = 7


VARIANT_ALLELE_FREQUENCY_CLIENT_SIDE_PERCENT = True  # For analysis Grid/CSV export. VCF export is always unit
VARIANT_SHOW_CANONICAL_HGVS = True

# The variant grid's sample cell marks the call's genotype quality rather than spelling it out - the
# numbers are on hover. GQ is a minimum (at or under 'bad' is red, under 'marginal' amber); PL is the
# phred likelihood of the called genotype, so it reads the other way (at or over 'bad' is red)
VARIANT_GRID_GENOTYPE_QUALITY_THRESHOLDS = {
    "gq": {"bad": 20, "marginal": 30},
    "pl": {"bad": 50, "marginal": 20},
}

# if True, CR_lab_id will be used in all instances
CLASSIFICATION_ID_OVERRIDE_PREFIX = False
CLASSIFICATION_OMNI_IMPORTER_APP_DIR = None  # location of OmniImporter (if present) to map imported classifications
CLASSIFICATION_OMNI_IMPORTER_DATA_DIR = os.path.join(PRIVATE_DATA_ROOT, "lab_classification_files")  # location of directory for saving and mapping files to send to OmniImporter (can by any directory with write access)
CLASSIFICATION_OMNI_IMPORTER_PUBLISH_LEVEL = "lab"  # change this to logged_in_users for prod environments
CLASSIFICATION_OMNI_IMPORTER_INCLUDE_SOURCE = False  # change this to True for dev environments (too dangerous to set to True by default)
CLASSIFICATION_OMNI_IMPORTER_PYTHON_COMMAND = PYTHON_COMMAND
CLASSIFICATION_OMNI_IMPORTER_PARSERS = ["vg_tags", "curio"]

CLASSIFICATION_SUPPORTED_TRANSCRIPTS = {"NR", "NM", "NC", "ENST", "LRG_", "XR"}
CLASSIFICATION_MATCH_VARIANTS = True  # exists only so we can turn it off during testing
CLASSIFICATION_REQUIRE_OVERWRITE_NOTE = True
CLASSIFICATION_AUTOFUZZ_AGE = False

CLASSIFICATION_RECLASSIFICATION_EMAIL = True
CLASSIFICATION_RECLASSIFICATION_ANALYTICS_INTERNAL_ONLY = False  # Reclassification analytics only counts internal labs (Lab.external=False)
CLASSIFICATION_RECLASSIFICATION_ANALYTICS_NON_ADMIN = False  # Every user can view reclassification analytics, not only admins
CLASSIFICATION_ID_FILTER = True
CLASSIFICATION_GRID_SHOW_USERNAME = True

CLASSIFICATION_STATS_USE_SHARED = False  # False=Use visible to user. True = Shared
CLASSIFICATION_GRID_SHOW_PHGVS = True
CLASSIFICATION_GRID_SHOW_SAMPLE = True
CLASSIFICATION_GRID_MULTI_LAB_FILTER = False
CLASSIFICATION_GRID_EXTERNAL_LAB_FILTER = True  # Toggle to show only internal/external (e.g. synced from Shariant) labs
CLASSIFICATION_GRID_FADE_NON_SHARED = False  # Fade grid rows and record summaries that haven't been shared, for deployments where sharing is the point
CLASSIFICATION_GRID_SUMMARY_COUNTS = True  # Clinical significance counts above the gene / allele / variant classification grids
CLASSIFICATION_SHOW_SPECIMEN_ID = True
CLASSIFICATION_GENE_CONSENSUS = True  # Offer gene content curated on other records in the gene (create page, Classify & Report, Gene Content card)
CLASSIFICATION_DIFF_COPIED_ONLY = True  # Diff page "Only fields copied from a previous classification" toggle, for deployments that curate by copying
CLASSIFICATION_DISTINGUISH_RESEARCH = False  # Show research marker on labs/classifications where LabClassificationSettings.research=True
RESEARCH_ICON = "🔬"  # alt: "⚗️"

# Require people to click "my sample's not here" (ie encourage them to find it)
CLASSIFICATION_WEB_FORM_CREATE_INITIALLY_REQUIRE_SAMPLE = True
CLASSIFICATION_WEB_FORM_CREATE = True
CLASSIFICATION_WEB_FORM_CREATE_BY_NON_ADMIN = True
CLASSIFICATION_WEB_FORM_CREATE_ALLOW_NO_VARIANT = True  # Can create purely from HGVS

# If change is synonymous, and molecular consequence is splicing, then change from p.= to p.?
CLASSIFICATION_AUTO_POPULATE_P_HGVS_SYNONYMOUS_SPLICE_CHANGE_TO_UNKNOWN = False

CLASSIFICATION_FILE_ATTACHMENTS = True  # allow users to attach files to classifications


CLASSIFICATION_REDCAP_EXPORT = True
CLASSIFICATION_NON_ACMG_ASSERTION_METHOD = None  # when calculating ACMG points, even if we have ACMG criteria, are they a little too trnaslated to be useful

CLASSIFICATION_ALLOW_DELETE = True
"""
Is a hard-delete offered to classification owners (if false admins will have to delete from admin screen)
"""
CLASSIFICATION_ALLOW_UNKNOWN_KEYS = True  # default to true for the sake of environments syncing from other environments
CLASSIFICATION_MENU_LINK_TO_EVIDENCE_KEYS = True  # if there should bea  link to Evidence Keys as a menu item for regular users

ONTOLOGY_EXTERNAL_LINKS = False  # Generate external or internal links for ontology terms

PATHOLOGY_TESTS_ENABLED = False
# GeneListNode editor warns if the selected test's last modification is older than this
PATHOLOGY_TEST_STALE_WARNING_DAYS = 365
PATHOLOGY_TEST_EXTERNAL_CODE = None
PATHOLOGY_TEST_SORTED_ENRICHMENT_KITS = []  # Tests get automatically compared to
PATHOLOGY_TEST_CASE_EXTERNAL_CODE = None

PEDIGREE_MIN_COHORT_SAMPLE_MATCHES_FOR_AUTO_MATCH = 3
PEDIGREE_MADELINE2_COMMAND = None  # Install https://madeline.med.umich.edu/madeline/ set this to "madeline2"

REQUESTS_DISABLE_IPV6 = True  # we've found a performance penalty w/IPv6

INITIAL_USER_DATA_PREFIX_KWARGS = {}  # Create UserDataPrefix object to setup IGV for new users
ISSUE_TRACKER_URL = "https://github.com/SACGF/variantgrid/issues"
ISSUE_TRACKER_TEXT = "GitHub issue tracker"

USER_SETTINGS_SHOW_GROUPS = True

SQL_BATCH_INSERT_SIZE = 50000
SITE_NAME = "VariantGrid"
# Bump when cutting the vg<major>.0 release tag; VARIANTGRID_VERSION counts commits on from the latest vg<major>.* tag
VARIANTGRID_MAJOR_VERSION = 4
VARIANTGRID_VERSION = Git(BASE_DIR).version(VARIANTGRID_MAJOR_VERSION)
# Read once at startup: the code this process is running, which after a git pull differs from what's on disk until restart
GIT_HASH = Git(BASE_DIR).hash
SITE_SHORT_NAME = "VG"  # Prefixes page titles, where there's no room for the full name
SITE_DESCRIPTION = "VariantGrid - genomic variant curation and classification platform"
SITE_SOCIAL_IMAGE = None  # static path of a 1200x630 image shown when a link is shared (og:image / twitter:image)

# TODO instead of make settings for admin and non-admin enabled searches, have a search value that can be
# DISABLED, ADMIN_ONLY, ENABLED
SEARCH_VARIANT_REQUIRE_CLASSIFICATION_FOR_NON_ADMIN = False  # set True to only find classified variants
SEARCH_SUMMARY_VARIANT_SHOW_CLINVAR = True
SEARCH_HGVS_GENE_SYMBOL = True
SEARCH_HGVS_GENE_SYMBOL_USE_MANE = True
SEARCH_HGVS_GENE_SYMBOL_USE_ALL_TRANSCRIPTS = False
SEARCH_HGVS_GENE_SYMBOL_REPORT_FAILURES = True
SEARCH_USER_ADMIN_ONLY = False
SEARCH_COSMIC_ENABLED = True
SEARCH_COSMIC_TRANSCRIPT_MESSAGES = False
SEARCH_CONTIG_GENOME_BUILD_ADMIN_ONLY = False

# Max length used when reflecting user-supplied strings (e.g. search terms) back in page content
MAX_STRING_DISPLAY_LENGTH = 1000

SILENCED_SYSTEM_CHECKS = [
    'models.E006',  # 'captcha.recaptcha_test_key_error'
]
SITE_ID = 2
SITE_MESSAGE = None  # displayed at the top of all logged-in pages

# Absolute path to the directory static files should be collected to.
# Don't put anything in this directory yourself; store your static files
# in apps' "static/" subdirectories and in STATICFILES_DIRS.
# Example: "/var/www/example.com/static/"
STATIC_ROOT = os.path.join(VARIANTGRID_APP_DIR, "sitestatic", "static")

# URL prefix for static files.
# Example: "http://example.com/static/", "http://static.example.com/"
STATIC_URL = '/static/'

# modify this configuration per environment
rollbar_access_token = get_secret("ROLLBAR.access_token")
rollbar_client_access_token = get_secret("ROLLBAR.client_access_token")

ROLLBAR = {
    'access_token': rollbar_access_token,
    'client_access_token': rollbar_client_access_token,
    'environment': socket.gethostname().lower().split('.')[0].replace('-', ''),
    'enabled': bool(rollbar_access_token and rollbar_client_access_token) and not UNIT_TEST,  # set to false in environments to disable rollbar
    'branch': 'master',
    'root': BASE_DIR,
    'capture_username': True,
    'code_version': GIT_HASH,
    # pyrollbar has no threshold of its own: eventlog.notifications.report_event / library.log_utils.report_message drop messages below this
    'min_level': 'warning',
    'ignorable_404_urls': (
        re.compile(r'.*\.map'),
        re.compile(r'.*\.ico'),
        re.compile(r'^/sitemap\.xml'),  # bots ask for it whether or not the deployment has one
    ),
}

SLACK = {
    'enabled': get_secret('SLACK.enabled'),
    'admin_callback_url': get_secret('SLACK.admin_callback_url'),
    'emoji': ':dna:'  # overwrite the emoji for different environments
}

# if true, automated health checks will post to Slack if enabled
HEALTH_CHECK_ENABLED = True

# if true, the Server Status page shows an "Integrations" section of registered integration statuses
INTEGRATION_STATUS_ENABLED = True

# {url path prefix: display name} - records when each external client last called those endpoints,
# and logs every call (eventlog.models.ApiRequestLog, Settings -> API Log)
INTEGRATION_API_TRACKING = {}
API_REQUEST_LOG_DAYS = None  # None keeps ApiRequestLog rows forever; a number of days prunes older rows daily
API_REQUEST_LOG_MAX_BODY = 100_000  # characters of request / error response body kept
API_REQUEST_LOG_MAX_READ_BYTES = 1024 * 1024  # bigger request bodies are noted by size, not read

SERVER_MIN_DISK_WARNING_GIGS = 1
USER_FEEDBACK_ENABLED = True  # note that Rollbar enabled must also be true to enable user feedback

HEARTBEAT_URL = None  # URL to ping to prove scheduler is still alive

_DEFAULT_STATIC_FILES_DIR = os.path.join(VARIANTGRID_APP_DIR, "static_files", "default_static")

# Additional locations of static files
STATICFILES_DIRS = (
    _DEFAULT_STATIC_FILES_DIR,
    # Use absolute paths, not relative paths.
)

# List of finder classes that know how to find static files in
# various locations.
STATICFILES_FINDERS = (
    'django.contrib.staticfiles.finders.FileSystemFinder',
    'django.contrib.staticfiles.finders.AppDirectoriesFinder',
    #    'django.contrib.staticfiles.finders.DefaultStorageFinder',
    'compressor.finders.CompressorFinder'
)

# Content-hashed static filenames (collectstatic writes staticfiles.json), so a changed file gets a new URL
# rather than Cloudflare serving the old copy for hours. {% static %} raises for a file missing from the
# manifest, so tests - which run without collectstatic - use the plain backend
STORAGES = {
    "default": {"BACKEND": "django.core.files.storage.FileSystemStorage"},
    "staticfiles": {
        "BACKEND": "django.contrib.staticfiles.storage.StaticFilesStorage" if UNIT_TEST
        else "django.contrib.staticfiles.storage.ManifestStaticFilesStorage",
    },
}

# Needs to be unique and not checked into source control, so make
# django_secret_key.txt in this dir (which is hidden via .gitignore)
SECRET_KEY = get_or_create_django_secret_key(SETTINGS_DIR)


TEMPLATES = [
    {
        'BACKEND': 'django.template.backends.django.DjangoTemplates',
        'DIRS': [
            os.path.join(VARIANTGRID_APP_DIR, "templates/default_templates"),
        ],
        'APP_DIRS': True,
        'OPTIONS': {
            'context_processors': [
                'django.contrib.auth.context_processors.auth',
                'django.template.context_processors.debug',
                'django.template.context_processors.i18n',
                'django.template.context_processors.media',
                'django.template.context_processors.request',
                'django.template.context_processors.static',
                'django.template.context_processors.tz',
                'django.contrib.messages.context_processors.messages',
                "snpdb.processors.settings_context_processor",
            ],
        },
    },
]

# only used if you install and enable querycount.middleware.QueryCountMiddleware
QUERYCOUNT = {
    'DISPLAY_DUPLICATES': 5,
}

MIDDLEWARE = (
    'django.middleware.security.SecurityMiddleware',
    'django.contrib.sessions.middleware.SessionMiddleware',
    'django.middleware.common.CommonMiddleware',
    'django.middleware.csrf.CsrfViewMiddleware',
    'django.contrib.auth.middleware.AuthenticationMiddleware',
    'django.contrib.messages.middleware.MessageMiddleware',
    'django.middleware.clickjacking.XFrameOptionsMiddleware',
    'django.contrib.auth.middleware.LoginRequiredMiddleware',  # Must be after other auth middleware
    'library.django_utils.rollbar_middleware.CustomRollbarNotifierMiddleware',
    'auditlog.middleware.AuditlogMiddleware',
    #'rollbar.contrib.django.middleware.RollbarNotifierMiddleware',
    # if you want to always avoid 404, use
    # 'rollbar.contrib.django.middleware.RollbarNotifierMiddlewareExcluding404'

    'library.request_context.RequestContextMiddleware',
    'eventlog.middleware.IntegrationApiMiddleware',
    'eventlog.middleware.PublicPageViewsMiddleware',  # anonymous views of public pages (#3043)
    'variantopedia.middleware.PublicHotSetRobotsMiddleware',  # noindex outside the public pages hot set (#3040)
    # 'querycount.middleware.QueryCountMiddleware',
    # 'mozilla_django_oidc.middleware.SessionRefresh',

    'axes.middleware.AxesMiddleware',  # Must be last
)

ROOT_URLCONF = 'variantgrid.urls'

# Python dotted path to the WSGI application used by Django's runserver.
WSGI_APPLICATION = 'variantgrid.wsgi.application'

# We want a class to be able to register itself as a factory
# The following will be imported, and looked for ImportTaskFactory.__subclasses__()
IMPORT_TASK_FACTORY_IMPORTS = (
    'annotation.import_task_factories',
    'seqauto.import_task_factories',
    'upload.import_task_factories.import_task_factories',
)

# To be able to automatically do things after VCF import - e.g. damage counts
FINISH_IMPORT_VCF_STEP_TASKS_CLASSES = []

# Turn ON in production!
CACHE_GENERATED_FILES = True
# A generation with no heartbeat (row save or progress update) for this long is assumed dead and is relaunched
CACHED_GENERATED_FILE_STALLED_MINUTES = 30

REST_FRAMEWORK = {
    'DEFAULT_SCHEMA_CLASS': 'drf_spectacular.openapi.AutoSchema',

    # DRF views are login_not_required, so the login middleware leaves token/basic auth to DRF at view time
    'DEFAULT_AUTHENTICATION_CLASSES': [
        'rest_framework.authentication.BasicAuthentication',  # Needed to classification export clients
        'rest_framework.authentication.SessionAuthentication',
        'snpdb.api_token_authentication.ApiTokenAuthentication',
    ],
    'DEFAULT_PERMISSION_CLASSES': (
        'rest_framework.permissions.IsAuthenticated',
    ),
    'EXCEPTION_HANDLER': 'rollbar.contrib.django_rest_framework.post_exception_handler',
    # Counts only unauthenticated requests: the public endpoints (Beacon, MME, capabilities, evidence keys).
    # Authenticated API clients are never throttled (#3041)
    'DEFAULT_THROTTLE_CLASSES': ['snpdb.api_throttle.ClientAddressAnonRateThrottle'],
    # None is unlimited: the test suite makes many anonymous requests within a minute, as axes is off for the same reason
    'DEFAULT_THROTTLE_RATES': {'anon': None if UNIT_TEST else '60/minute'},
    #    'PAGE_SIZE': 10,
    #    'DEFAULT_PAGINATION_CLASS': 'rest_framework.pagination.LimitOffsetPagination',
}

# API tokens (snpdb/models/models_api_token.py:ApiToken, #2800) - several per user, each with an expiry, digest stored
KNOX_TOKEN_MODEL = 'snpdb.ApiToken'
REST_KNOX = {
    'TOKEN_PREFIX': 'vg_',  # so a leaked key is recognisable to secret scanners
    'TOKEN_TTL': None,  # every token is created with its own expiry
}
# Users create and revoke their own tokens from the API Tokens page. Tokens bypass OIDC (MFA, group checks),
# so OIDC deployments turn this off and only admins issue them (manage.py drf_user_api_token)
API_TOKEN_SELF_SERVICE_ENABLED = True
API_TOKEN_MAX_LIFETIME_DAYS = 365  # the longest expiry a user can pick for their own token

# drf-spectacular OpenAPI schema / Swagger docs (served at /api/schema and /api/docs)
# The docs pages are public (DRF views, SERVE_PERMISSIONS below) but the API endpoints themselves still require auth
SPECTACULAR_SETTINGS = {
    'TITLE': 'VariantGrid API',
    'DESCRIPTION': 'REST API for VariantGrid - variant database, annotation and classification platform. '
                   'Authenticate with a session, HTTP basic auth, or a token from Settings > API Tokens.',
    'VERSION': VARIANTGRID_VERSION,
    'SERVE_INCLUDE_SCHEMA': False,
    'SERVE_PUBLIC': True,  # list all endpoints in the schema regardless of viewer permissions
    'SERVE_PERMISSIONS': ['rest_framework.permissions.AllowAny'],
    # Serve Swagger UI/ReDoc assets from drf-spectacular-sidecar via staticfiles instead of a CDN
    'SWAGGER_UI_DIST': 'SIDECAR',
    'SWAGGER_UI_FAVICON_HREF': 'SIDECAR',
    'REDOC_DIST': 'SIDECAR',
    # Tag groups. The Beacon v2 endpoints implement the GA4GH spec - link out to the
    # authoritative spec rather than restating it in per-operation descriptions.
    'TAGS': [
        {
            'name': 'Beacon v2',
            'description': 'GA4GH Beacon v2 genomic data-sharing endpoints. These implement the '
                           'external [GA4GH Beacon v2 specification](https://docs.genomebeacons.org/); '
                           'request/response shapes and the meta envelope are defined there.',
            'externalDocs': {
                'description': 'GA4GH Beacon v2 documentation & specification',
                'url': 'https://docs.genomebeacons.org/',
            },
        },
    ],
    # Several predictors share the same Tolerated/Damaging choice set - use one canonical enum name
    'ENUM_NAME_OVERRIDES': {
        'ToleratedDamagingPredictionEnum': 'annotation.enums.ToleratedDamagingPrediction.CHOICES',
    },
}

AUTHENTICATION_BACKENDS = (
    'axes.backends.AxesStandaloneBackend',  # Must be first
    'django.contrib.auth.backends.ModelBackend',  # default
    'guardian.backends.ObjectPermissionBackend',
)
ANONYMOUS_USER_ID = -1

INBOX_ENABLED = True
HELP_URL = "https://variantgrid.readthedocs.io/en/latest/"
LOGIN_URL = '/accounts/login/'
LOGIN_REDIRECT_URL = "dashboard"  # Remember to put @terms_required around this view
LOGO_VIEW_NAME = "index"
LOGIN_USERNAME_PLACEHOLDER = None
LOGOUT_REDIRECT_URL = '/'

ACCOUNT_ACTIVATION_DAYS = 7  # One-week activation window

# Brute force protection - applies to anything going through Django's authenticate(), which includes the
# login form, LDAP, and DRF's BasicAuthentication. OIDC deployments authenticate in Keycloak so bypass this.
AXES_ENABLED = not UNIT_TEST
AXES_VERBOSE = False  # Skip the "AXES: BEGIN version..." banner on every shell/management command
AXES_FAILURE_LIMIT = 5
AXES_COOLOFF_TIME = 1  # Hours - locked accounts recover without admin intervention
AXES_LOCKOUT_PARAMETERS = [["username", "ip_address"]]
# nginx.conf sets X-Real-IP from the connecting address - without this every request looks like it came
# from the proxy. Deployments behind an additional load balancer need to check what their real client IP is
AXES_IPWARE_META_PRECEDENCE_ORDER = ("HTTP_X_REAL_IP", "REMOTE_ADDR")

# Only checked when a password is set (registration/change/reset) so existing accounts aren't affected
AUTH_PASSWORD_VALIDATORS = [
    {
        'NAME': 'django.contrib.auth.password_validation.MinimumLengthValidator',
        'OPTIONS': {
            'min_length': 10,
        }
    },
    {
        'NAME': 'django.contrib.auth.password_validation.CommonPasswordValidator',
    },
]

# Maps is switched from settings_config.json (#1410). Other optional apps are added by a deployment's env file
USE_MAPS = get_secret("INSTALLED_APPS.maps", mandatory=False) or False

INSTALLED_APPS = [
    'compressor',
    'avatar',
    'vcauth',
    'django_json_widget',
    'django.contrib.humanize',
    'django.contrib.sites',
    'django_recaptcha',
    'registration',
    'django.contrib.auth',
    'mozilla_django_oidc',
    'django.contrib.contenttypes',
    'django.contrib.sessions',
    'django.contrib.messages',
    'django.contrib.staticfiles',
    'django.contrib.admin',
    "django.contrib.postgres",
    # 3rd party libraries
    'auditlog',
    'axes',
    'dal',  # Django Autocomplete Light v3
    'dal_select2',  # DAL Plugin
    'user_messages',
    'django_js_reverse',
    'easy_thumbnails',
    'fontawesomefree',
    'guardian',
    "psqlextra",
    'rest_framework',
    'rest_framework.authtoken',  # read by snpdb 0016_api_token, which imports its keys as ApiTokens
    'knox',
    'drf_spectacular',
    'drf_spectacular_sidecar',
    'termsandconditions',
    'crispy_forms',  # used to make bootstrap compatible forms
    'crispy_bootstrap4',
    # Internal apps
    'analysis.apps.AnalysisConfig',
    'annotation.apps.AnnotationConfig',
    'ontology',
    'eventlog',
    'flags',
    'manual',
    'email_manager',
    'sync',
    'genes.apps.GenesConfig',
    'pathtests',
    'patients',
    'pedigree',
    'seqauto.apps.SeqautoConfig',
    'uicore.apps.UiCoreConfig',
    'snpdb.apps.SnpdbConfig',
    'upload.apps.UploadConfig',
    'classification.apps.ClassificationConfig',
    'variantopedia',
    'review',
    'mme.apps.MMEConfig',
    'beacon.apps.BeaconConfig',
    # Uncomment the next line to enable admin documentation:
    # 'django.contrib.admindocs',
]

if USE_MAPS:
    INSTALLED_APPS.append('leaflet')

# https://django-crispy-forms.readthedocs.io/en/latest/install.html
# CRISPY_ALLOWED_TEMPLATE_PACKS = ('bootstrap4_neat', 'bootstrap4') # need to do this if you make an alternative template pack
CRISPY_TEMPLATE_PACK = 'bootstrap4'
CRISPY_CLASS_CONVERTERS = {
    "blanknullbooleanselect": "form-control",
    "select": "form-control",
    "numberinput": "form-control",
    "textinput": "form-control"
}

# https://github.com/iatkin/leaflet-svgicon
LEAFLET_CONFIG = {
    'PLUGINS': {
        'forms': {
            'js': ['/static/js/lib/leaflet-svgicon/svg-icon.js'],
            'auto-include': True,
        },
    }
}

# A sample logging configuration. The only tangible logging
# performed by this configuration is to send an email to
# the site admins on every HTTP 500 error when DEBUG=False.
# See http://docs.djangoproject.com/en/dev/topics/logging for
# more details on how to customize your logging configuration.

LOG_LEVEL = 'WARNING' if UNIT_TEST else 'INFO'

LOGGING = {
    'version': 1,
    'disable_existing_loggers': True,
    'root': {
        'level': LOG_LEVEL,
        'handlers': ['console'],
    },
    'formatters': {
        'verbose': {
            'format': '%(levelname)s %(asctime)s %(module)s %(process)d %(thread)d %(message)s'
        },
        'simple': {
            'format': '%(levelname)s %(message)s'
        },
    },
    'handlers': {
        'null': {
            'level': 'DEBUG',
            'class': 'logging.NullHandler',
        },
        # 'file': {
        #     'level': 'DEBUG',
        #     'class': 'logging.FileHandler',
        #     'filename': '/tmp/django_debug.log',
        # },
        'console': {
            'level': 'DEBUG',
            'class': 'logging.StreamHandler',
            'formatter': 'simple'
        },
        'db': {
            'level': 'DEBUG',
            'class': 'eventlog.loggers.EventLogHandler',
            'formatter': 'verbose'
        },

        #         'mail_admins': {
        #             'level': 'ERROR',
        #             'class': 'django.utils.log.AdminEmailHandler',
        #         }
    },
    'loggers': {
        'django': {
            'handlers': ['console', 'db'],
            'propagate': False,
            'level': LOG_LEVEL,
        },
        'hgvs': {
            'level': 'WARNING',
        },
        # Named here so dictConfig spares celery's loggers (and its children) from
        # disable_existing_loggers - celery is imported before django.setup() runs.
        # Handlers are left to celery, which hijacks the root logger to honour --logfile
        'celery': {
            'level': LOG_LEVEL,
        },
        #        'django.request': {
        #            'handlers': ['mail_admins'],
        #            'level': 'ERROR',
        #            'propagate': False,
        #        },
        'django.db.backends': {
            'handlers': ['console'],
            'propagate': False,
            # 'level': 'DEBUG',
        },
    }
}
if UNIT_TEST:
    # Tests asserting a 4xx would each print the request's traceback - 5xx are logged at ERROR so still show
    LOGGING['loggers']['django.request'] = {'level': 'ERROR'}

# Instead of @login_required, LoginRequiredMiddleware requires login everywhere. A view opts out with
# @login_not_required (django.contrib.auth.decorators); DRF views are already marked, and check auth at view time.

# Both need to be set to enable - and use get_secret in server settings files to keep out of source control
RECAPTCHA_PUBLIC_KEY = ""  # get_secret('RECAPTCHA.public_key')
RECAPTCHA_PRIVATE_KEY = ""  # get_secret('RECAPTCHA.private_key')
REGISTRATION_FORM = "variantgrid.forms.ReCaptchaSignupForm"

SESSION_ENGINE = "django.contrib.sessions.backends.cache"


# Somalier config - see https://github.com/brentp/somalier

SOMALIER = {
    "enabled": False,
    "admin_only": False,
    "vcf_base_dir": os.path.join(PRIVATE_DATA_ROOT, "somalier"),  # Private data
    "report_base_dir": os.path.join(MEDIA_ROOT, "somalier"),  # Static files served by Nginx
    "annotation_base_dir": os.path.join(ANNOTATION_BASE_DIR, "somalier"),
    "annotation": {  # All annotation paths relative to "annotation_base_dir"
        # brentp/somalier master at edf6c917 (the --unknown half of brentp/somalier#163), built statically
        # and hosted on variantgrid.com until a release includes it - 'download_annotation_data' fetches it
        "command": "somalier-0.3.5-edf6c91",
        "ancestry_labels": "ancestry-labels-1kg.tsv",
        "ancestry_somalier_dir": "1kg-somalier",
        "sites": {
            "GRCh37": "sites.GRCh37.vcf.gz",  # No chr prefix on chromosome names
            "GRCh38": "sites.hg38.nochr.vcf.gz",  # No chr prefix on chromosome names
            "T2T-CHM13v2.0": "sites.chm13v2.T2T.vcf.gz",
        },
    },
    # somalier reads a record against its own alphabetically sorted site alleles rather than the record's
    # REF/ALT (https://github.com/brentp/somalier/issues/163). Up to v0.3.5 that inflates relatedness under
    # --unknown, so we write the AD pair in the site's order instead; the build above fixes it given the
    # sites VCF at relate time, and compensating it then turns ancestry inside out. deployment_check's
    # somalier_allele_order says which way this must be set for the installed binary, and the extracts
    # need rebuilding with 'somalier_existing_vcfs --clear' whenever it changes
    "compensate_allele_order": False,
    "ancestry_enabled": True,  # The expensive stage - it reads all 2,504 1kg .somalier files each run
    # Max query samples per 'somalier ancestry' call when somalier_existing_vcfs backfills - one call fits the
    # 1kg background once for all of them, and a bad .somalier file only fails its own batch
    "ancestry_batch_samples": 1000,
    # A VCF whose best sample has fewer het+hom sites than this is extracted, but ancestry and relate
    # are recorded as SKIPPED rather than run on numbers that mean nothing
    "min_genotyped_sites": 100,
    "all_samples_relate_hour": 2,  # Nightly all-vs-all relate. None disables it
    # Minimums for related samples to appear at bottom of view_sample page
    "relatedness": {
        "min_relatedness": 0.1,
        "min_shared_hets": 1000,
        "min_shared_hom_alts": 200,
    }
}


# @see https://github.com/SACGF/variantgrid/wiki/URL---Menu-configuration
# Before URLs are registered, the URLS_APP_REGISTER and URLS_NAME_REGISTER are looked up
# To make a whitelist - change the default to False, then add overrides, e.g. 'url_name' : True for allowed
# To make a blacklist - leave default as True, add 'url_name' : False

# Use this to handle url registration at the app level (to e.g. block and entire app)
_URLS_APP_REGISTER_DEFAULT = True
_URLS_APP_REGISTER_OVERRIDE = {}  # Keys are app names (eg "seqauto" or "snpdb")
URLS_APP_REGISTER = defaultdict(lambda: _URLS_APP_REGISTER_DEFAULT, _URLS_APP_REGISTER_OVERRIDE)

# This only works with NAMED urls (but we should give them all an URL)
# This is added to context as "url_name_visible", use as per:
# {% if url_name_visible.patients %}
#     <li><a href="{% url 'patients' %}">patients</a></li>
# {% endif %}

_URLS_NAME_REGISTER_DEFAULT = True
# Keys are url names (eg 'view_sample' or 'node_edit')
_URLS_NAME_REGISTER_OVERRIDE = {
    "view_patient_contact_tab": False,
    "public_global_sample_gene_matrix": False,
    "hgvs_resolution_tool": False,
    "classification_view_metrics": False,
    "condition_matchings": False,
    "condition_match_test": False,
    "vus": False,
}

# URL names that also follow a feature setting - read when the register is consulted
# (variantgrid/perm_path.py:url_name_enabled), so an env file that changes the setting need not touch the register
URLS_NAME_REGISTER = defaultdict(lambda: _URLS_NAME_REGISTER_DEFAULT, _URLS_NAME_REGISTER_OVERRIDE)
URLS_NAME_REGISTER_SETTINGS = {
    "maps": "USE_MAPS",
    "lab_members_tab": "LAB_HEAD_MANAGE_MEMBERS",
    "discordance_reports": "DISCORDANCE_ENABLED",
    "clinvar_key_summary": "CLINVAR_EXPORT",
    "clinvar_match": "CLINVAR_EXPORT",
    "classification_import_tool": "CLASSIFICATION_OMNI_IMPORTER_APP_DIR",
    "keycloak_admin": "KEYCLOAK_SYNC_DETAILS",
    "api_tokens": "API_TOKEN_SELF_SERVICE_ENABLED",
    "api_token_detail": "API_TOKEN_SELF_SERVICE_ENABLED",
    "api_token_revoke": "API_TOKEN_SELF_SERVICE_ENABLED",
}

# Pages a visitor without a login may see (#1360), each off unless a deployment's env file turns it on. A view
# decorated public_page("<key>") (library/django_utils/view_utils.py) otherwise sends an anonymous request to login
# like every other view. Shariant's URL registers are deny-lists, so this, not unregistering a URL, is the switch.
# Turning one on needs 'manage.py move_public_shares --apply' run first: gunicorn refuses to start until it has (#3038)
PUBLIC_PAGES = {
    "annotation": False,  # the annotation descriptions page, and which sources' terms allow showing each column
    "gene": False,
    "variant": False,
    "ontology": False,  # an ontology term's page
    "search": False,  # finds genes, transcripts, variants and ontology terms, so turn on the pages above with it
}

# Public pages hot set (#3040, variantopedia/public_hot_set.py): the gene and variant pages search engines are let
# into - listed in sitemap.xml, the only gene / variant pages robots.txt allows, and the rest sent with noindex
# User agents disallowed everything rather than let into the hot set. AI crawlers get the same rules as search engines
# by default, so public pages can be found and cited; a deployment can opt out with e.g. ["GPTBot", "ClaudeBot", "CCBot"]
PUBLIC_ROBOTS_DISALLOWED_AGENTS = []
# Whether crawlers may visit the hot set. Off, robots.txt disallows everything, there is no sitemap, and a crawler that
# says what it is in its user agent is refused every public page
PUBLIC_PAGES_ALLOW_CRAWLERS = False

# The top bar and sub-menus (uicore/menus.py); a deployment repo may point this at its own tuple built on the default
MENUS = "variantgrid.menus.MENUS"

DEFAULT_TERMS_SLUG = 'site-terms'
ACCEPT_TERMS_PATH = '/terms/accept/'
# TERMS_EXCLUDE_URL_PREFIX_LIST = {'/admin', '/terms'}
# TERMS_EXCLUDE_URL_LIST = {'/', '/termsrequired/', '/logout/', '/securetoo/','/external_help','/external_help?page=about.html',
#    '/external_help?page=terms.html'}
# TERMS_EXCLUDE_URL_CONTAINS_LIST = {}  # Useful if you are using internationalization and your URLs could change per language
TERMS_CACHE_SECONDS = 0
TERMS_EXCLUDE_USERS_WITH_PERM = 'auth.can_skip_t&c'
TERMS_BASE_TEMPLATE = 'base_tc.html'

# Lock down menu
URLS_NAME_REGISTER.update({"classification_dashboard": False,
                           "classification_upload_unmapped": False})

VARIANT_DETAILS_SHOW_ANNOTATION = True  # also doubles as GENE_SHOW_ANNOTATION
VARIANT_DETAILS_SHOW_GENE_COVERAGE = False
VARIANT_DETAILS_SHOW_SAMPLES = True
# Rows the samples grid loads before it stops and offers "load all rows" - 0 for no cap
VARIANT_DETAILS_SAMPLES_MAX_ROWS = 1000
VARIANT_DETAILS_NEARBY_RANGE = 50
VARIANT_DETAILS_NEARBY_SHOW_GENE = False
# The nearby tab gives up after this rather than hold a web worker until DATABASE_STATEMENT_TIMEOUT_SECONDS
VARIANT_DETAILS_NEARBY_STATEMENT_TIMEOUT_SECONDS = 30
# ...and isn't calculated at all for a variant longer than this (a whole chromosome, a large SV), which would
# only wait out that timeout. 0 for no limit
VARIANT_DETAILS_NEARBY_MAX_VARIANT_LENGTH = 10_000_000

# Can only use block or allow list. Use "text" value of link (see vc_links.js)
VARIANT_DETAILS_QUICK_LINKS_ALLOW_LIST = []
VARIANT_DETAILS_QUICK_LINKS_BLOCK_LIST = []

VARIANT_VCF_DB_PREFIX = "vg"
VARIANT_MANUAL_CREATE = True
VARIANT_MANUAL_CREATE_BY_NON_ADMIN = True

# A del/dup/inv of at least this size is stored as a symbolic <DEL>/<DUP>/<INV> with svlen rather than
# ref/alt sequences - 50bp is the usual definition of a structural variant (#1358). Which annotation
# pipeline it goes to is a separate cut-off, ANNOTATION_STRUCTURAL_VARIANT_MIN_SIZE
VARIANT_SYMBOLIC_ALT_ENABLED = True
VARIANT_SYMBOLIC_ALT_SIZE = 50
# A <DUP>/<DEL> within this of each end of a chromosome's euchromatin is the whole chromosome, and one covering this
# fraction of it is reported on import as possibly whole - @see snpdb.whole_chromosome_variants
VARIANT_WHOLE_CHROMOSOME_END_SLACK = 1_000_000
VARIANT_WHOLE_CHROMOSOME_NEAR_MISS_FRACTION = 0.9
# Any other symbolic ALT is dropped at import (vcf_clean_alts). <INS> is left out on purpose: Manta's often has no
# SVLEN and END=POS, so it would store with svlen 0 and unrelated insertions would collapse into one Variant.
# The whole-chromosome alts are ours (@see snpdb.whole_chromosome_variants) - here so our own VCFs re-import
VARIANT_SYMBOLIC_ALT_VALID_TYPES = {VCFSymbolicAllele.CNV, VCFSymbolicAllele.DEL,
                                    VCFSymbolicAllele.DUP, VCFSymbolicAllele.INV,
                                    VCFSymbolicAllele.DUP_CHROM, VCFSymbolicAllele.DEL_CHROM,
                                    VCFSymbolicAllele.CNV_CHROM}

# VCF 4.3 defines SVLEN as negative for DELs, but 4.4+ it's always positive
# This is for our internal storage in Variant records
# See https://github.com/SACGF/variantgrid/issues/1344
VARIANT_SYMBOLIC_ALT_SVLEN_ALWAYS_POSITIVE = False

# Gene-level variants - fusions, whole-gene copy number and splice events stored as Variants on the
# fake contig (@see snpdb.gene_level_variants). Off, a value naming one is refused at the coordinate,
# the search shortcuts and TSO 500 upload types are withheld and the gene-level annotation pipeline
# is never scheduled.
VARIANT_GENE_LEVEL_ENABLED = True

VIEW_GENE_HOTSPOT_GRAPH_CLASSIFICATIONS = False
VIEW_GENE_HOTSPOT_GRAPH_CLASSIFICATIONS_PREFER_CANONICAL_WITH_DIFF_VERSION = True
VIEW_GENE_HOTSPOT_GRAPH = True
VIEW_GENE_HOTSPOT_GRAPH_PREFER_CANONICAL_WITH_DIFF_VERSION = True
VIEW_GENE_WIKI = True

VIEW_DASHBOARD_TAG_STATS_GRAPH = True  # Tag events by month slide on the dashboard

TIPS_ENABLED = True  # Show feature tips in loading screens / blank grids

# User awards (#1819): admin-given kudos plus computed badges, shown on the profile pages.
# USER_AWARDS_ENABLED off hides the lot. USER_AWARDS_BADGES_ENABLED off keeps kudos but drops the
# computed badges: no nightly recompute, none listed. Individual badge definitions
# (see <app>/user_awards.py) can be switched off by key, e.g. {"tagger"}
USER_AWARDS_ENABLED = True
USER_AWARDS_BADGES_ENABLED = True
USER_AWARDS_DISABLED_KEYS = set()

KEY_CLOAK_REALM = None

UNSHARED_FLAG_ENABLED = False

## COMPRESSION SETTINGS
COMPRESS_ENABLED = True

# Standard SECRETS
# Config used to talk directly to keycloak
KEYCLOAK_SYNC_DETAILS = None
# Config used to upload to Shariant, keys are SyncDestination.config['sync_details']
SYNC_DETAILS = {}
# Config used if using AWS email
AWS_SES_ACCESS_KEY_ID = None
AWS_SES_SECRET_ACCESS_KEY = None
AWS_SES_REGION = None

CLINVAR_EXPORT = None


# Command line tool to unzip and cat a file to stdout
# for macOS need to set this to gzcat as the default zcat has short-comings
BASH_ZCAT = 'zcat'
VCF_EXPORT_VERSION = "4.3"  # ##fileformat=VCFv<this> on every VCF we write (library.genomics.vcf_writer.vcf_file_format)

CLASSIFICATION_DOWNLOADABLE_JSON_LITERATURE_CITATIONS = False
CLASSIFICATION_DOWNLOADABLE_NOTES_AND_EXPLAINS = True
CLASSIFICATION_DOWNLOADABLE_FIELDS = "*"
CLASSIFICATION_FRANKLIN_EXPORT_TAGS = "VariantGrid"  # "Classification Tags" column of the Franklin export

# Bootstrapped themed messages
from django.contrib.messages import constants as messages

# @see https://docs.djangoproject.com/en/3.1/ref/settings/#message-tags
# Provide both Bootstrap classes (for within the product) and default (for within the admin)
MESSAGE_TAGS = {
    messages.DEBUG: 'debug alert-info',
    messages.INFO: 'info alert-info',  # annoyingly this is branded same as success in admin
    messages.SUCCESS: 'success alert-success',
    messages.WARNING: 'warning alert-warning',
    messages.ERROR: 'error alert-danger',
}

def get_clinvar_export_secrets() -> dict:
    return get_secrets("CLINVAR_EXPORT", ["mode", "api_key", "org_id"])


def get_keycloak_sync_secrets() -> dict:
    """
    KEYCLOAK_SYNC_DETAILS = get_keycloak_sync_secrets()
    """
    keycloak_secrets = get_secrets("KEYCLOAK", ["username", "password", "host", "oauth_url", "client_id"])
    keycloak_secrets["allow_http"] = get_secret("KEYCLOAK.allow_http", mandatory=False)
    return keycloak_secrets


def get_shariant_sync_secrets() -> dict:
    """
    SYNC_DETAILS = get_shariant_sync_secrets()
    """
    sync_fields = ["enabled", "username", "password", "host", "oauth_url", "client_id"]
    sync = get_secret("SYNC")
    # New SYNC keys are SyncDestination.config['sync_details'] - old one was only 1 level deep
    # Check whether it's old sync field
    if set(sync.keys()) == set(sync_fields):
        raise ValueError("Old secret 'SYNC' detected - need to use SyncDestination.config['sync_details'] as keys")

    sync_all_fields = ["enabled", "username", "password", "host", "oauth_url", "client_id", "app_username", "app_password",
                       "allow_http"]
    return {sd: get_secrets(f"SYNC.{sd}", sync_all_fields, False) for sd in sync}


def get_aws_secrets() -> dict:
    """
    aws_ses_dict = get_aws_secrets()
    AWS_SES_ACCESS_KEY_ID, AWS_SES_SECRET_ACCESS_KEY, AWS_SES_REGION = \
        [aws_ses_dict[k] for k in ('AWS_SES_ACCESS_KEY_ID', 'AWS_SES_SECRET_ACCESS_KEY', 'AWS_SES_REGION')]
    """
    return {
        "AWS_SES_ACCESS_KEY_ID": get_secret("AWS.SES.access_key_id"),
        "AWS_SES_SECRET_ACCESS_KEY": get_secret("AWS.SES.secret_access_key"),
        "AWS_SES_REGION": get_secret("AWS.SES.region")
    }


def get_s3_secrets() -> dict:
    """
    Read by django-storages' S3Boto3Storage (classification/models/uploaded_file_types.py), not by VariantGrid directly:

    aws_s3_dict = get_s3_secrets()
    AWS_S3_ACCESS_KEY_ID, AWS_S3_SECRET_ACCESS_KEY = \
        [aws_s3_dict[k] for k in ("AWS_S3_ACCESS_KEY_ID", "AWS_S3_SECRET_ACCESS_KEY")]
    """
    return {
        "AWS_S3_ACCESS_KEY_ID": get_secret("AWS.S3.access_key_id"),
        "AWS_S3_SECRET_ACCESS_KEY": get_secret("AWS.S3.secret_access_key")
    }
