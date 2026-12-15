"""
Shariant - https://shariant.org.au

See https://github.com/sacgf/variantgrid/wiki/Annotation%20Setup

"""

# IMPORTANT : THE BELOW IMPORTS ARE USED TO APPLY THEIR RESPECTIVE SETTINGS VALUES
from variantgrid.settings.components.annotation_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.celery_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.default_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.https_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.seqauto_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
import re

# for nginx providing HTTPS
USE_X_FORWARDED_HOST = True
SECURE_PROXY_SSL_HEADER = ('HTTP_X_FORWARDED_PROTOCOL', 'https')

SYNC_DETAILS = get_shariant_sync_secrets()

AVATAR_PROVIDERS = (
    'library.django_utils.avatar.SpaceThemedAvatarProvider'
)
CLASSIFICATION_REDCAP_EXPORT = False

CLINVAR_EXPORT = get_clinvar_export_secrets()

aws_dict = get_aws_secrets()
AWS_SES_ACCESS_KEY_ID, AWS_SES_SECRET_ACCESS_KEY, AWS_SES_REGION = \
        [aws_dict[k] for k in ('AWS_SES_ACCESS_KEY_ID', 'AWS_SES_SECRET_ACCESS_KEY', 'AWS_SES_REGION')]

# Read by django-storages S3Boto3Storage (classification file uploads), not by VariantGrid code
aws_s3_dict = get_s3_secrets()
AWS_S3_ACCESS_KEY_ID, AWS_S3_SECRET_ACCESS_KEY = \
    [aws_s3_dict[k] for k in ("AWS_S3_ACCESS_KEY_ID", "AWS_S3_SECRET_ACCESS_KEY")]
AWS_DEFAULT_ACL = None

LAB_HEAD_MANAGE_MEMBERS = False
HGVS_MAX_REF_ALLELE_LENGTH = 10  # Keep c.HGVS as historically resolved (c.984delC) - #1477
KEYCLOAK_SYNC_DETAILS = get_keycloak_sync_secrets()

# HEARTBEAT_URL = 'https://heartbeat.uptimerobot.com/m788641874-4c58c98a716180f36670e551a0bd03fff47abfea'

INBOX_ENABLED = False
DISCORDANCE_ENABLED = True
DISCORDANCE_EMAIL = '"Shariant Updates" <updates@shariant.org.au>'
ACCOUNTS_EMAIL = 'accounts@shariant.org.au'
SEND_EMAILS = False
HEALTH_CHECK_ENABLED = True

CLASSIFICATION_GRID_MULTI_LAB_FILTER = False
CLASSIFICATION_GRID_EXTERNAL_LAB_FILTER = False  # Nothing is curated on Shariant, so there's no internal/external split
CLASSIFICATION_GRID_FADE_NON_SHARED = True
CLASSIFICATION_GRID_SUMMARY_COUNTS = False  # Shariant turns this on once it chooses to show the counts
CLASSIFICATION_GENE_CONSENSUS = False  # Records are curated in each lab's own system, not on Shariant
CLASSIFICATION_DIFF_COPIED_ONLY = False  # Likewise, so nothing on Shariant is copied from a previous classification
CLASSIFICATION_ALLOW_DELETE = False
CLASSIFICATION_ALLOW_UNKNOWN_KEYS = False
CLASSIFICATION_MENU_LINK_TO_EVIDENCE_KEYS = False
CLASSIFICATION_NON_ACMG_ASSERTION_METHOD = [
    re.compile(r'.*VCGS.*', flags=re.IGNORECASE),
    re.compile(r'.*Sherloc.*', flags=re.IGNORECASE)
]

# Keycloak
INSTALLED_APPS = ["oidc_auth"] + INSTALLED_APPS

AUTHENTICATION_BACKENDS = (
    'axes.backends.AxesStandaloneBackend',  # Must be first
    'oidc_auth.backend.VariantGridOIDCAuthenticationBackend',
    'django.contrib.auth.backends.ModelBackend',  # default
    'guardian.backends.ObjectPermissionBackend',
)

_AXES_MIDDLEWARE = 'axes.middleware.AxesMiddleware'
MIDDLEWARE = tuple(m for m in MIDDLEWARE if m != _AXES_MIDDLEWARE) + (
    'oidc_auth.session_refresh.VariantGridSessionRefresh',
    'oidc_auth.oidc_error_handler.HandleOIDC400Middleware',
    'eventlog.middleware.PageViewsMiddleware',  # user logging
    _AXES_MIDDLEWARE,  # Must be last
)
LOG_ACTIVITY_APPS = {"classification", "variantopedia", "snpdb", "genes", "ontology"}

# Only authentication changes: the rest (DEFAULT_SCHEMA_CLASS for the /api/docs schema, exception handler)
# is inherited from the default
REST_FRAMEWORK = {
    **REST_FRAMEWORK,
    'DEFAULT_AUTHENTICATION_CLASSES': [
        'mozilla_django_oidc.contrib.drf.OIDCAuthentication',
        'rest_framework.authentication.SessionAuthentication'
    ],
}

#OIDC_DRF_AUTH_BACKEND = 'auth.backend.VariantGridOIDCAuthenticationBackend'
# The Keycloak client labs' sync and upload tools fetch their API tokens from (config/settings_config.json SYNC.shariant)
OIDC_API_EXTRA_CLIENT_IDS = ['shariant-client-tools']

# OIDC SETTINGS
USE_OIDC = True
API_TOKEN_SELF_SERVICE_ENABLED = False  # REST_FRAMEWORK below authenticates through Keycloak only, so tokens would not work
OIDC_STORE_ID_TOKEN = True  # needed so we can pass the token back to keycloak for an automatic logout
LOGIN_URL = '/oidc_login/'
OIDC_USE_PKCE = True
OIDC_PKCE_CODE_CHALLENGE_METHOD = 'S256'
OIDC_RP_SIGN_ALGO = 'RS256'
OIDC_RP_CLIENT_SECRET = get_secret('OIDC.client_secret')
KEY_CLOAK_BASE = 'https://auth.shariant.org.au'
KEY_CLOAK_REALM = 'agha'
KEY_CLOAK_PROTOCOL_BASE = KEY_CLOAK_BASE + '/realms/' + KEY_CLOAK_REALM + '/protocol/openid-connect'
OIDC_OP_JWKS_ENDPOINT = KEY_CLOAK_PROTOCOL_BASE + '/certs'
OIDC_OP_AUTHORIZATION_ENDPOINT = KEY_CLOAK_PROTOCOL_BASE + '/auth'
OIDC_OP_TOKEN_ENDPOINT = KEY_CLOAK_PROTOCOL_BASE + '/token'
OIDC_OP_USER_ENDPOINT = KEY_CLOAK_PROTOCOL_BASE + '/userinfo'
OIDC_USER_SERVICES = KEY_CLOAK_BASE + '/realms/' + KEY_CLOAK_REALM + '/account'
OIDC_OP_LOGOUT_URL_METHOD = 'oidc_auth.backend.provider_logout'

HELP_URL = "https://shariant.readthedocs.io/en/latest/"
# Read by mozilla_django_oidc's callback view on a failed login (generally an inactive user)
LOGIN_REDIRECT_URL_FAILURE = '/'

EMAIL_BACKEND = 'django_amazon_ses.EmailBackend'
# Overwrite settings for your system below

DEBUG = False
ALLOWED_HOSTS = ['*']
# Allowed Hosts set to wildcard as Shariant environments are accessed via tunneled services in AWS

CSRF_TRUSTED_ORIGINS=['https://test.shariant.org.au', 'https://test2.shariant.org.au', 'https://shariant.org.au', 'https://www.shariant.org.au', 'https://demo.shariant.org.au']

ANNOTATION_GENE_ANNOTATION_VERSION_ENABLED = False  # Only used for analysis optimisation
VARIANT_GENE_LEVEL_ENABLED = False  # No fusions here - Shariant imports classifications, not VCFs
_ANNOTATION_BASE_DIR = "/data/annotation"  # Set this to where you downloaded annotation (${ANNOTATION_BASE_DIR} from wiki)
ANNOTATION_VCF_DUMP_DIR = os.path.join(_ANNOTATION_BASE_DIR, 'annotation_scratch')
ANNOTATION_VEP_PERLBREW_RUNNER_SCRIPT = os.path.join(BASE_DIR, "scripts", "perlbrew_runner.sh")

# Stay on the historical annotation config (package default is now latest - see #1625)
ANNOTATION_VEP_VERSION = "110"
ANNOTATION_VEP_VERSION_DIR = os.path.join(ANNOTATION_VEP_BASE_DIR, "vep_code", ANNOTATION_VEP_VERSION)
ANNOTATION_VEP_CODE_DIR = os.path.join(ANNOTATION_VEP_VERSION_DIR, "ensembl-vep")
ANNOTATION_VEP_PLUGINS_DIR = os.path.join(ANNOTATION_VEP_VERSION_DIR, "plugins")
pin_annotation_to_columns_version_3(ANNOTATION)
use_pre_vep112_fasta(ANNOTATION)

ANNOTATION[BUILD_GRCH37].update({
    "annotation_consortium": "RefSeq",
})
ANNOTATION[BUILD_GRCH38].update({
    "enabled": True,
    "annotation_consortium": "RefSeq",
})

SITE_DESCRIPTION = "Shariant - Australian Genomics Variant Curation sharing project."
SITE_SOCIAL_IMAGE = "images/shariant_card.png"
LOGIN_REDIRECT_URL = '/classification/dashboard'
LOGO_VIEW_NAME = "classification_dashboard"

_SHARIANT_STATIC_FILES_DIR = os.path.join(VARIANTGRID_APP_DIR, "static_files", "shariant_static")
STATICFILES_DIRS = (_SHARIANT_STATIC_FILES_DIR,) + STATICFILES_DIRS

SHARIANT_TEMPLATES_DIR = os.path.join(VARIANTGRID_APP_DIR, "templates/shariant_templates")
TEMPLATES[0]["DIRS"].insert(0, SHARIANT_TEMPLATES_DIR)

# SITE_MESSAGE = "Shariant is currently in pre-BETA. Please excuse bugs and missing features, and the site may be shut down for upgrades"

# "LRG_" has been disabled, see https://github.com/SACGF/shariant-admin/issues/126
CLASSIFICATION_OMNI_IMPORTER_APP_DIR = "/opt/shariant_omni_importer"
CLASSIFICATION_OMNI_IMPORTER_PUBLISH_LEVEL = "logged_in_users"
CLASSIFICATION_OMNI_IMPORTER_INCLUDE_SOURCE = False

CLASSIFICATION_SUPPORTED_TRANSCRIPTS = {"NM", "NR", "ENST", "XR", "NC"}
CLASSIFICATION_REQUIRE_OVERWRITE_NOTE = False
CLASSIFICATION_AUTOFUZZ_AGE = True
CLASSIFICATION_GRID_SHOW_USERNAME = False  # In Shariant - this may be a lab's API user so hide it
CLASSIFICATION_STATS_USE_SHARED = True  # False=Use visible to user. True = Shared
CLASSIFICATION_WEB_FORM_CREATE_INITIALLY_REQUIRE_SAMPLE = False
CLASSIFICATION_WEB_FORM_CREATE_BY_NON_ADMIN = False
CLASSIFICATION_GRID_SHOW_PHGVS = False  # would be nice to show but isn't populated consistently
CLASSIFICATION_GRID_SHOW_SAMPLE = False
CLASSIFICATION_FILE_ATTACHMENTS = False
CLASSIFICATION_ID_FILTER = False
CLASSIFICATION_SHOW_SPECIMEN_ID = False

VARIANT_SHOW_CANONICAL_HGVS = False

# Lock down Shariant menu - hide a lot of VariantGrid urls
# Completely hide URLS from these apps
URLS_APP_REGISTER.update({"analysis": False,
                          "pathtests": False,
                          "pedigree": False,
                          "seqauto": False})

URLS_NAME_REGISTER.update({  # Disable selected snpdb urls
    "data": False,

    # Selected patient urls
    "cohorts": False,
    "trios": False,
    "view_trio": False,
    "quads": False,
    "view_quad": False,
    "duos": False,
    "view_duo": False,
    "patient_imports": False,
    "patient_term_approvals": False,
    "patients": False,
    "specimens": False,
    "extractions": False,
    "view_specimen": False,
    "view_extraction": False,
    "unmatched_extractions": False,

    # Shariant has no patients menu and should not grow a patient API (#1707)
    "api_patient-list": False,
    "api_patient-detail": False,
    "api_specimen-list": False,
    "api_specimen-detail": False,
    "api_extraction-list": False,
    "api_extraction-detail": False,

    "gene_lists": False,
    "genes": False,
    "gene_grid": False,
    "gene_wiki": False,
    "gene_symbol_matching": False,

    # Variants
    "variants": False,
    "variant_tags": False,
    "tag_stats": False,
    "manual_variant_entry": False,
    "variant_wiki": False,
    "variant_types": False,  # Storage/annotation by size is a VCF-import concern - Shariant imports classifications
    "canonical_transcripts": False,

    # Settings
    "change_password": False,
    "custom_columns": False,
    "tag_settings": False,
    "tag_merge": False,
    "tag_retire": False,
    "tag_reinstate": False,
    "igv_integration": False,
    "classification_dashboard": True,
    "hgvs_resolution_tool": True,

    # Upload - list all URLS (only want them visible by admin)
    "upload": False,
    "file_upload_datatable": False,
    "view_uploaded_file": False,
    "view_upload_pipeline": False,
    "view_upload_pipeline_warnings_and_errors": False,
    "upload_retry_import": False,
    "upload_retry_failed_imports": False,
    "upload_pipeline_modified_variants_datatable": False,
    "upload_pipeline_skipped_annotation_datatable": False,
    "view_upload_stats_detail": False,
    "accept_vcf_import_info_tag": False,
    "upload_file": False,
    "upload_file_delete": False,
    "download_uploaded_file": False,

    "classification_candidate_search": False,  # This is for data mining on curation system
    "classification_upload_unmapped": True,
    "condition_matchings": True,
    "condition_match_test": True,
    "classification_view_metrics": True,

    "vus": True,
})

PREFER_ALLELE_LINKS = True

VARIANT_MANUAL_CREATE_BY_NON_ADMIN = False
# Don't show annotation or samples on variant page - don't want to be responsible for it
VARIANT_DETAILS_SHOW_ANNOTATION = False
VARIANT_DETAILS_SHOW_SAMPLES = False
# Keep variant coordinates inside Shariant - viewing a variant page must not egress a query
# to external Beacons (the panel is otherwise on by default).
BEACON_OUTBOUND_ENABLED = False
VARIANT_VCF_DB_PREFIX = "stv"
VARIANT_SYMBOLIC_ALT_ENABLED = True

VIEW_GENE_HOTSPOT_GRAPH_CLASSIFICATIONS = False
VIEW_GENE_WIKI = False

TIPS_ENABLED = False

USER_SETTINGS_SHOW_GROUPS = False
USER_SETTINGS_SHOW_BUILDS = False

SEARCH_VARIANT_REQUIRE_CLASSIFICATION_FOR_NON_ADMIN = True
SEARCH_SUMMARY_VARIANT_SHOW_CLINVAR = False
SEARCH_CLASSIFICATION_HGVS_SUFFIX = False
SEARCH_USER_ADMIN_ONLY = True
SEARCH_CONTIG_GENOME_BUILD_ADMIN_ONLY = True
# SEARCH_HGVS_GENE_SYMBOL_USE_MANE = False
# SEARCH_HGVS_GENE_SYMBOL = False
SEARCH_HGVS_GENE_SYMBOL = True
SEARCH_HGVS_GENE_SYMBOL_USE_MANE = True

UNSHARED_FLAG_ENABLED = True
VIEW_GENE_HOTSPOT_GRAPH = False

GENE_RELATION_PANEL_APP_LIVE_UPDATE = True

# if False lab record ID will be used for records instead of CR_lab_id
CLASSIFICATION_ID_OVERRIDE_PREFIX = True
ALLELE_ORIGIN_NOT_PROVIDED_BUCKET = "G"

CLASSIFICATION_DOWNLOADABLE_JSON_LITERATURE_CITATIONS = True
CLASSIFICATION_DOWNLOADABLE_NOTES_AND_EXPLAINS = False
CLASSIFICATION_DOWNLOADABLE_FIELDS = set([
    "acmg:ba1",
    "acmg:bp1",
    "acmg:bp2",
    "acmg:bp3",
    "acmg:bp4",
    "acmg:bp5",
    "acmg:bp6",
    "acmg:bp7",
    "acmg:bs1",
    "acmg:bs2",
    "acmg:bs3",
    "acmg:bs4",
    "acmg:pm1",
    "acmg:pm2",
    "acmg:pm3",
    "acmg:pm4",
    "acmg:pm5",
    "acmg:pm6",
    "acmg:pp1",
    "acmg:pp2",
    "acmg:pp3",
    "acmg:pp4",
    "acmg:pp5",
    "acmg:ps1",
    "acmg:ps2",
    "acmg:ps3",
    "acmg:ps4",
    "acmg:pvs1",
    "affected_status",
    "allele_origin",
    "allele_origin_confirmation",
    "amp:level_a",
    "amp:level_b",
    "amp:level_c",
    "amp:level_d",
    "assertion_method",
    "c_hgvs",
    "clinical_significance",
    "condition",
    "curation_context",
    "curation_date",
    "curation_verified_date",
    "data_level",
    "gene_penetrance",
    "gene_symbol",
    "genome_build",
    "horak:om1",
    "horak:om2",
    "horak:om3",
    "horak:om4",
    "horak:op1",
    "horak:op2",
    "horak:op3",
    "horak:op4",
    "horak:os1",
    "horak:os2",
    "horak:os3",
    "horak:ovs1",
    "horak:sbp1",
    "horak:sbp2",
    "horak:sbs1",
    "horak:sbs2",
    "horak:sbvs1",
    "interpretation_summary",
    "mechanism_of_disease",
    "mode_of_inheritance",
    "molecular_consequence",
    "p_hgvs",
    "sherloc:same_amino_acid_change_benign",
    "somatic:clinical_significance",
    "testing_context",
    "somatic:tumor_cellularity",
    "variant_class",
    "variant_inheritance",
    "variant_penetrance",
    "vcgs:0203",
    "vcgs:0207",
    "vcgs:0210",
    "vcgs:0212",
    "vcgs:0309",
    "vcgs:alternative_change",
    "vcgs:comparable_benign",
    "vcgs:constraint",
    "vcgs:disease_mechanism",
    "vcgs:nmd_benign",
    "vcgs:noncoding",
    "vcgs:proband",
    "zygosity"
])
CLASSIFICATION_FRANKLIN_EXPORT_TAGS = "Shariant"
USER_AWARDS_BADGES_ENABLED = False  # Shariant keeps its admin-given kudos, not the computed badges
