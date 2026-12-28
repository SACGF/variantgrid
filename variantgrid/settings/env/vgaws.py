""" variantgrid.com """

# IMPORTANT : THE BELOW IMPORTS ARE USED TO APPLY THEIR RESPECTIVE SETTINGS VALUES
from variantgrid.settings.components.annotation_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.celery_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.default_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.https_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.seqauto_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import


# SYNC_DETAILS = get_shariant_sync_secrets()

# import all the base settings #
SITE_ID = 3  # vg.com

SITE_DESCRIPTION = (
    "VariantGrid is an open source web platform for storing, annotating, analysing and "
    "classifying human variants."
)

WEB_HOSTNAME = 'variantgrid.com'
WEB_IP = '3.104.38.188'

DEBUG = False

PARTITION_ARCHIVE_DIR = "/data/database_dumps/partition_dumps/"
ANNOTATION_ENTREZ_EMAIL = 'davmlaw@gmail.com'

# This deployment used dbNSFP rankscores before raw scores - keep them visible (see annotation_settings.py)
ANNOTATION_SHOW_LEGACY_RANKSCORES = True

_BIG_DISK_BASE_DIR = "/data"
ANNOTATION_VEP_PERLBREW_RUNNER_SCRIPT = os.path.expanduser("~/perlbrew_runner.sh")

ANNOTATION[BUILD_GRCH38]["enabled"] = True
ANNOTATION[BUILD_T2TV2]["enabled"] = True
ANNOTATION_VCF_DUMP_DIR = os.path.join(_BIG_DISK_BASE_DIR, 'annotation_scratch')
ANNOTATION_ANNOTSV_ENABLED = True

# UTRAnnotator, SpliceVault, AVI and AlphaGenome splicing on the columns_version 5 VAVs (#2426, #2433)
ANNOTATION[BUILD_GRCH37]["vep_config"].update({
    "utr_annotator": "annotation_data/GRCh37/uORF_5UTR_GRCh37_PUBLIC.txt",
    "splicevault": "annotation_data/GRCh37/SpliceVault_data_hg19.refseq_mane.tsv.gz",
})
ANNOTATION[BUILD_GRCH38]["vep_config"].update({
    "utr_annotator": "annotation_data/GRCh38/uORF_5UTR_GRCh38_PUBLIC.txt",
    "splicevault": "annotation_data/GRCh38/SpliceVault_data_GRCh38.refseq_mane.tsv.gz",
    "avi": "annotation_data/GRCh38/alphagenome_variant_impact_score_snvs.tsv.gz",
    "alphagenome_splicing": "annotation_data/GRCh38/alphagenome_splicing_snvs.GRCh38.vcf.gz",
})
DEPLOYMENT_DIAGNOSTIC_USE = False  # research - AlphaGenome splicing's licence rules out diagnostic use

GENES_DEFAULT_CANONICAL_TRANSCRIPT_COLLECTION_ID = 1  # MedEx
DEFAULT_FROM_EMAIL = 'noreply@variantgrid.com'
SEND_EMAILS = True
ADMIN_EMAIL_NOTIFICATION = "david.lawrence@sa.gov.au"
CONTACT_US_ENABLED = True
LOGIN_PASSWORD_RESET_LINK = True

DATA_PRIVACY = {
    "hosting": "Amazon Web Services (AWS), in the Sydney, Australia region (ap-southeast-2).",
    "backups": "The database is backed up by rolling AWS RDS snapshots, each kept for 7 days.",
    "intended_use": "This server is intended for research samples only - please do not upload identifiable "
                    "clinical data.",
    "shared_data": "Public demo data, such as the NA12878 sample, is shared with every user.",
    "outside_eu": True,
}

# variantgrid.com static overrides (e.g. vc_settings.js enables the 'public' / "3rd Party
# Databases" share level - the gate for sharing outward to ClinVar / MatchMaker Exchange).
_VGAWS_STATIC_FILES_DIR = os.path.join(VARIANTGRID_APP_DIR, "static_files", "vgaws_static")
STATICFILES_DIRS = (_VGAWS_STATIC_FILES_DIR,) + STATICFILES_DIRS

# MatchMaker Exchange - our own contact, sent as the `contact` block on every outbound patient.
MME_CONTACT = {
    "name": "Centre for Cancer Biology",
    "href": "mailto:david.lawrence@adelaide.edu.au",
    "institution": "Adelaide University",
    "email": "david.lawrence@adelaide.edu.au",
}

# Beacon v2 genomic data-sharing endpoint (#1661) - enabled on variantgrid.com.
BEACON_ENABLED = True
BEACON_CONFIG = {
    **BEACON_CONFIG,                              # inherit defaults, override identity
    "beacon_id": "com.variantgrid.beacon",
    "environment": "prod",
    "organization": {
        "id": "variantgrid",
        "name": "VariantGrid",
        "welcome_url": "https://variantgrid.com/",
        "contact_url": "mailto:david.lawrence@sa.gov.au",
    },
}


# Needed in production (when debug=False)
ALLOWED_HOSTS = ['variantgrid.com', 'www.variantgrid.com', WEB_HOSTNAME, WEB_IP]
CSRF_TRUSTED_ORIGINS = [f"https://{WEB_HOSTNAME}"]
SECURE_PROXY_SSL_HEADER = ('HTTP_X_FORWARDED_PROTOCOL', 'https')

LIFTOVER_BCFTOOLS_SYMBOLIC = True
PEDIGREE_MADELINE2_COMMAND = "madeline2"

# Lock down menu - hide some VariantGrid urls / menu
URLS_NAME_REGISTER.update({"sequencing_data": False})

RECAPTCHA_PUBLIC_KEY = get_secret('RECAPTCHA.public_key')
RECAPTCHA_PRIVATE_KEY = get_secret('RECAPTCHA.private_key')
REGISTRATION_OPEN = True

# Sign in with Google / GitHub (#3034), the OAuth clients are in settings_config.json
USE_SOCIAL_LOGIN = True
INSTALLED_APPS += SOCIAL_LOGIN_APPS
MIDDLEWARE = (*MIDDLEWARE[:-1], SOCIAL_LOGIN_MIDDLEWARE, MIDDLEWARE[-1])  # axes stays last
AUTHENTICATION_BACKENDS += (SOCIAL_LOGIN_AUTHENTICATION_BACKEND,)

# Pages shown without a login (#1360)
PUBLIC_PAGES = {
    "annotation": True,
    "gene": True,
    "variant": True,
    "ontology": True,
    "search": True,
}
PUBLIC_PAGES_ALLOW_CRAWLERS = True

SOMALIER["enabled"] = True
# Somalier reference/1k data + binary moved off slow EFS to local disk - the ancestry step
# reads ~2500 small 1kg-somalier/*.somalier files per run, which stalls badly on EFS.
SOMALIER["annotation_base_dir"] = "/opt/annotation/somalier"

UPLOAD_ENABLED = True
VIEW_DASHBOARD_TAG_STATS_GRAPH = False

USER_CREATE_ORG_LABS = {
    "unknown": "user_group_%(username)s",
}

USER_CREATE_ORG_MESSAGE = {
    "unknown": "Because we don't know who you are yet, we've put you in your own private lab, so data you upload is "
               "visible only to you. To share data and classifications with colleagues, request your institution's "
               "lab from your user settings page (using your institutional email).",
}
