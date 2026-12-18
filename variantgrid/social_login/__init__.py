"""
Sign in with Google / GitHub through django-allauth's social accounts (#3034), next to the username/password
login that django-registration provides.

Only loaded when settings.USE_SOCIAL_LOGIN is on: the settings add the allauth apps, middleware and backend, and
variantgrid/urls.py mounts urls.py. adapters.py holds what differs from allauth's defaults - when a provider's login
may create a user, and where its account pages redirect, as allauth's own are not mounted.
"""
