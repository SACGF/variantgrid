"""
allauth adapters (settings.ACCOUNT_ADAPTER, SOCIALACCOUNT_ADAPTER): who a first-time social login may sign up as.
"""
from allauth.account.adapter import DefaultAccountAdapter
from allauth.core.exceptions import ImmediateHttpResponse
from allauth.socialaccount.adapter import DefaultSocialAccountAdapter
from allauth.socialaccount.providers.base import AuthProcess
from django.contrib import messages
from django.contrib.auth.models import User
from django.shortcuts import redirect


class AccountAdapter(DefaultAccountAdapter):

    def respond_user_inactive(self, request, user):
        messages.error(request, "This account is inactive.")
        return redirect("auth_login")


class SocialAccountAdapter(DefaultSocialAccountAdapter):

    def is_open_for_signup(self, request, sociallogin):
        """ Turning social login on is what opens sign up through it, whatever REGISTRATION_OPEN says """
        return True

    def pre_social_login(self, request, sociallogin):
        """ A first-time login becomes a new user only on an email the provider has verified and no account
            already has - so allauth's signup form, which would ask for another email, is never reached """
        if sociallogin.is_existing or sociallogin.state.get("process") == AuthProcess.CONNECT:
            return

        provider_name = sociallogin.account.get_provider().name
        email = sociallogin.user.email
        verified_emails = {ea.email.lower() for ea in sociallogin.email_addresses if ea.verified}
        if not email or email.lower() not in verified_emails:
            self._refuse(request, f"{provider_name} did not give us a verified email address for you, "
                                  f"which we need to create your account.")
        if User.objects.filter(email__iexact=email).exists():
            self._refuse(request, f"There is already an account for {email}. Log in to it with your username and "
                                  f"password, then connect {provider_name} from your user settings.")

    @staticmethod
    def _refuse(request, message: str):
        messages.error(request, message)
        raise ImmediateHttpResponse(redirect("auth_login"))
