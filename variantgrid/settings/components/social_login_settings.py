""" Sign in with Google / GitHub (#3034): the switch and django-allauth's own settings. Imported by default_settings,
    which adds SOCIAL_LOGIN_APPS, SOCIAL_LOGIN_MIDDLEWARE and SOCIAL_LOGIN_AUTHENTICATION_BACKEND when the switch is
    on. Off, nothing of allauth is loaded - no apps, tables, middleware or urls - and nothing reads the rest """

from variantgrid.settings.components.secret_settings import get_secret, get_secrets

# Read from settings_config.json as it has to be known before INSTALLED_APPS is built
USE_SOCIAL_LOGIN = get_secret("INSTALLED_APPS.social_login", mandatory=False) or False

SOCIAL_LOGIN_APPS = [
    'allauth',
    'allauth.account',
    'allauth.socialaccount',
    'allauth.socialaccount.providers.github',
    'allauth.socialaccount.providers.google',
]
SOCIAL_LOGIN_MIDDLEWARE = 'allauth.account.middleware.AccountMiddleware'
SOCIAL_LOGIN_AUTHENTICATION_BACKEND = 'allauth.account.auth_backends.AuthenticationBackend'

# A provider is offered once its OAuth client is in settings_config.json:
# "SOCIAL_LOGIN": {"google": {"client_id": ..., "secret": ...}, "github": {...}}
_SOCIAL_LOGIN_PROVIDER_SETTINGS = {
    "google": {"SCOPE": ["openid", "email", "profile"]},
    "github": {"SCOPE": ["user:email"]},  # the profile's email may be hidden, this lists the verified ones
}
SOCIALACCOUNT_PROVIDERS = {}
for _provider, _provider_settings in _SOCIAL_LOGIN_PROVIDER_SETTINGS.items():
    _oauth_client = get_secrets(f"SOCIAL_LOGIN.{_provider}", ["client_id", "secret"], mandatory=False)
    if all(_oauth_client.values()):
        SOCIALACCOUNT_PROVIDERS[_provider] = {**_provider_settings, "APPS": [_oauth_client]}

ACCOUNT_ADAPTER = "variantgrid.social_login.adapters.AccountAdapter"
SOCIALACCOUNT_ADAPTER = "variantgrid.social_login.adapters.SocialAccountAdapter"
# The provider has verified the email, and local accounts never have (so it is not sent a confirmation either)
ACCOUNT_EMAIL_VERIFICATION = "none"
# A provider's email matching a local account is not proof of owning that account: local registration takes
# any address unverified. Providers are connected from the user settings page instead.
SOCIALACCOUNT_EMAIL_AUTHENTICATION = False
