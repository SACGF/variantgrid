"""
The allauth urls we use, mounted at accounts/social/ (so a provider's OAuth callback is
accounts/social/<provider>/login/callback/): the providers' login and callback, and the connections page.

Sign in, sign up and logout stay with django-registration, so allauth's account urls are not mounted; 'account_login'
is the one of their names allauth reverses on our paths.
"""
from allauth.urls import build_provider_urlpatterns
from django.urls import include, path
from django.views.generic import RedirectView

urlpatterns = [
    path('login/', RedirectView.as_view(pattern_name='auth_login', query_string=True), name='account_login'),
    path('', include('allauth.socialaccount.urls')),
    *build_provider_urlpatterns(),
]
