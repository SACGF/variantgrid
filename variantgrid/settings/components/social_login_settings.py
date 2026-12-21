""" Sign in with Google / GitHub (#3034): django-allauth's settings. Imported by default_settings, so every deployment
    has them, but allauth is only loaded - apps, tables, middleware, urls - where a deployment's env file turns it on:

        USE_SOCIAL_LOGIN = True
        INSTALLED_APPS += SOCIAL_LOGIN_APPS
        MIDDLEWARE = (*MIDDLEWARE[:-1], SOCIAL_LOGIN_MIDDLEWARE, MIDDLEWARE[-1])  # axes stays last
        AUTHENTICATION_BACKENDS += (SOCIAL_LOGIN_AUTHENTICATION_BACKEND,)
"""

from variantgrid.settings.components.secret_settings import get_secrets

USE_SOCIAL_LOGIN = False

SOCIAL_LOGIN_APPS = [
    'allauth',
    'allauth.account',
    'allauth.socialaccount',
]
SOCIAL_LOGIN_MIDDLEWARE = 'allauth.account.middleware.AccountMiddleware'
SOCIAL_LOGIN_AUTHENTICATION_BACKEND = 'allauth.account.auth_backends.AuthenticationBackend'

# A provider is offered once its OAuth client is in settings_config.json:
# "SOCIAL_LOGIN": {"google": {"client_id": ..., "secret": ...}, "github": {...}}
# Only then is its app installed: allauth mounts every installed provider's urls, which raise SocialApp.DoesNotExist
# (a 500) without a client, so an unconfigured provider has no urls and they 404.
SOCIAL_LOGIN_PROVIDER_SETTINGS = {
    "google": {"SCOPE": ["openid", "email", "profile"]},
    "github": {"SCOPE": ["user:email"]},  # the profile's email may be hidden, this lists the verified ones
}
SOCIALACCOUNT_PROVIDERS = {}
for _provider, _provider_settings in SOCIAL_LOGIN_PROVIDER_SETTINGS.items():
    _oauth_client = get_secrets(f"SOCIAL_LOGIN.{_provider}", ["client_id", "secret"], mandatory=False)
    if all(_oauth_client.values()):
        SOCIALACCOUNT_PROVIDERS[_provider] = {**_provider_settings, "APPS": [_oauth_client]}
        SOCIAL_LOGIN_APPS.append(f'allauth.socialaccount.providers.{_provider}')

ACCOUNT_ADAPTER = "variantgrid.social_login.adapters.AccountAdapter"
SOCIALACCOUNT_ADAPTER = "variantgrid.social_login.adapters.SocialAccountAdapter"
# The provider has verified the email, and local accounts never have (so it is not sent a confirmation either)
ACCOUNT_EMAIL_VERIFICATION = "none"
# A provider's email matching a local account is not proof of owning that account: local registration takes
# any address unverified. Providers are connected from the user settings page instead.
SOCIALACCOUNT_EMAIL_AUTHENTICATION = False
