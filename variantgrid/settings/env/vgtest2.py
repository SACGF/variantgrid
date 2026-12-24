from variantgrid.settings.components.annotation_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.celery_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.default_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.https_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import
from variantgrid.settings.components.seqauto_settings import *  # pylint: disable=wildcard-import, unused-wildcard-import

# ANNOTATION_ENTREZ_EMAIL = 'your_email@yourdomain.com'

SITE_ID = 10  # test.variantgrid.com (snpdb/migrations/0005_test_variantgrid_site.py)
WEB_HOSTNAME = 'test.variantgrid.com'
WEB_IP = '129.127.17.180'

ALLOWED_HOSTS = ["localhost", WEB_HOSTNAME, WEB_IP]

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

# SECURE_PROXY_SSL_HEADER = ('HTTP_X_FORWARDED_PROTOCOL', 'https')

# PEDIGREE_MADELINE2_COMMAND = "madeline2"
# This box runs the latest annotation, which is now the package default (#1625) so needs no VEP overrides here.

ANNOTATION_ENTREZ_EMAIL = 'davmlaw@gmail.com'
SLACK['emoji'] = ':mouse:'

ANNOTATION_VEP_PERLBREW_RUNNER_SCRIPT = os.path.join(BASE_DIR, "scripts", "perlbrew_runner.sh")

ANNOTATION_VCF_DUMP_DIR = os.path.join(ANNOTATION_BASE_DIR, 'scratch')

# GENES_DEFAULT_CANONICAL_TRANSCRIPT_COLLECTION_ID = 1  # MedEx
HEALTH_CHECK_ENABLED = False

# Beacon v2 genomic data-sharing endpoint (#1661) - enabled on test.variantgrid.com for
# manual testing. environment="test" is the spec's own signal that this is a non-production
# instance. (HEALTH_CHECK_ENABLED=False above, so the nightly Slack line won't post here -
# inspect BeaconInboundQuery rows via admin when testing.)
BEACON_ENABLED = True
BEACON_CONFIG = {
    **BEACON_CONFIG,
    "beacon_id": "com.variantgrid.test.beacon",
    "environment": "test",
    "organization": {
        "id": "variantgrid",
        "name": "VariantGrid (test)",
        "welcome_url": "https://test.variantgrid.com/",
        "contact_url": "mailto:david.lawrence@sa.gov.au",
    },
}

ANNOTATION[BUILD_GRCH37].update({
    "annotation_consortium": "RefSeq",
})
ANNOTATION[BUILD_GRCH38].update({
    "annotation_consortium": "RefSeq",
    "enabled": True,
})

# UTRAnnotator / SpliceVault / AVI (#2426) and AlphaGenome splicing (#2433), stamped on the versions in use with
# manage.py enable_vep_plugin_backfill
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

ANNOTATION[BUILD_T2TV2]["enabled"] = True

PEDIGREE_MADELINE2_COMMAND='madeline2'
LIFTOVER_BCFTOOLS_ENABLED = True

SECURE_PROXY_SSL_HEADER = ('HTTP_X_FORWARDED_PROTOCOL', 'https')

RECAPTCHA_PUBLIC_KEY = get_secret('RECAPTCHA.public_key')
RECAPTCHA_PRIVATE_KEY = get_secret('RECAPTCHA.private_key')

# Stop Chrome warnings for non-https test site
SECURE_CROSS_ORIGIN_OPENER_POLICY = None

#UPLOAD_ENABLED = False

# Lock down menu - hide some VariantGrid urls / menu
URLS_NAME_REGISTER.update({"sequencing_data": False})

_VG_TEST_STATIC_FILES_DIR = os.path.join(VARIANTGRID_APP_DIR, "static_files", "variantgrid_test_static")
STATICFILES_DIRS = (_VG_TEST_STATIC_FILES_DIR,) + STATICFILES_DIRS

SOMALIER["enabled"] = True
SOMALIER["annotation_base_dir"] = os.path.join(ANNOTATION_BASE_DIR, "somalier")

USER_CREATE_ORG_LABS = {
    "unknown": "user_group_%(username)s",
}

USER_CREATE_ORG_MESSAGE = {
    "unknown": "Because we don't know who you are yet, we've put you in your own private lab, so data you upload is "
               "visible only to you. To share data and classifications with colleagues, request your institution's "
               "lab from your user settings page (using your institutional email).",
}

DATA_PRIVACY = {
    "hosting": "ARDC Nectar Research Cloud, in its Adelaide, Australia data centre.",
    "intended_use": "This is a test server: data may be deleted at any time, so please upload only test or public "
                    "data, never identifiable patient data.",
    "outside_eu": True,
}

# Latest annotation (VEP 115, columns_version 4, dbNSFP 5.x, gnomAD 4.1, ...) is the package default now (#1625)

ANNOTATION_ANNOTSV_ENABLED = True
