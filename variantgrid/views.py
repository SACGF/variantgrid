import sys
from importlib import metadata

from axes.utils import reset as axes_reset
from django import forms
from django.conf import settings
from django.contrib import messages
from django.contrib.auth import authenticate, login
from django.contrib.auth.decorators import login_not_required
from django.contrib.auth.models import User
from django.contrib.auth.views import PasswordResetConfirmView
from django.contrib.sites.models import Site
from django.http import Http404
from django.http.response import (
    HttpResponseForbidden,
    HttpResponseNotFound,
    HttpResponseServerError,
    JsonResponse,
)
from django.shortcuts import redirect, render
from django.template.loader import get_template, render_to_string
from django.urls.base import resolve, reverse
from django.urls.exceptions import Resolver404
from django.views.generic import FormView
from django_recaptcha.fields import ReCaptchaField
from django_recaptcha.widgets import ReCaptchaV3
from registration.backends.simple.views import RegistrationView as SimpleRegistrationView
from registration.signals import user_registered

from annotation.source_terms import credited_sources
from email_manager.models import EmailLog
from eventlog.notifications import AdminNotificationBuilder
from library.django_utils import public_pages_enabled, require_superuser
from library.django_utils.database_utils import get_postgresql_version
from library.django_utils.shared_page_cache import visitor_page_cache
from library.email import Email
from library.git import Git
from library.log_utils import report_exc_info
from library.third_party import load_third_party, python_packages
from manual.models import Deployment
from snpdb.forms import KeycloakUserForm
from snpdb.keycloak import Keycloak, KeycloakError, KeycloakNewUser
from snpdb.models import UserSettings
from snpdb.models.models_lab_request import is_per_user_lab_pattern


class OneStepRegistrationView(SimpleRegistrationView):
    """ django-registration's one-step view calls authenticate() without a request, which django-axes
        rejects with AxesBackendRequestParameterRequired """

    def register(self, form):
        new_user = form.save()
        username_field = getattr(new_user, 'USERNAME_FIELD', 'username')
        new_user = authenticate(request=self.request,
                                username=getattr(new_user, username_field),
                                password=form.cleaned_data['password1'])
        login(self.request, new_user)
        user_registered.send(sender=self.__class__, user=new_user, request=self.request)
        return new_user


class UnlockingPasswordResetConfirmView(PasswordResetConfirmView):
    """ Forgetting a password usually ends in a django-axes lockout, which would refuse the new one as well """

    def form_valid(self, form):
        response = super().form_valid(form)
        axes_reset(username=self.user.get_username())
        return response


@login_not_required
def oidc_login(request):
    """
    Go straight to OIDC login page (with next parameter included)
    """
    auth_view = resolve(reverse('oidc_authentication_init')).func
    return auth_view(request)


@login_not_required
def index(request):
    if request.user.is_authenticated:
        return redirect(settings.LOGIN_REDIRECT_URL)
    if public_pages_enabled():
        return _landing_page(request)
    return redirect('auth_login')


LANDING_SEARCH_EXAMPLES = ["BRCA1", "NM_000492.4:c.1521_1523del", "7-117509123-G-A", "NM_000059", "MONDO:0010726",
                           "cystic fibrosis"]


@visitor_page_cache()
def _landing_page(request):
    """ The front page for a visitor without a login, where there are public pages for them to see (#3044) """
    context = {
        "examples": LANDING_SEARCH_EXAMPLES,
        "registration_open": getattr(settings, "REGISTRATION_OPEN", False),
        "show_data_sources": settings.PUBLIC_PAGES["annotation"],
        "show_public_search": settings.PUBLIC_PAGES["search"],
    }
    return render(request, "landing.html", context)


@login_not_required
def loading_animations(request):
    """ Public gallery of the DNA loading animations (no login - linkable as an easter egg). """
    return render(request, 'loading_animations.html')


@login_not_required
def page_not_found(request, exception):
    message = "The requested object could not be found"
    if isinstance(exception, Resolver404):  # don't want to show paths
        message = "Could not determine page."
        exception = None
    context = {"message": message, "exception": exception}
    response = _get_custom_error_response(request, context)
    return HttpResponseNotFound(response)


@login_not_required
def server_error(request):
    message = "There was an internal server error (sorry!). This has been logged and will be investigated by the development team. "
    context = {"message": message}
    response = _get_custom_error_response(request, context)
    return HttpResponseServerError(response)


@login_not_required
def csrf_error(request, reason=''):
    message = "Your session token has changed. Please try your operation again."
    context = {"message": message}
    response = _get_custom_error_response(request, context)
    return HttpResponseForbidden(response)


def _get_custom_error_response(request, context=None):
    # Django 404 and 500 pages dont pass context to templates.
    # This is a hack to do so, as I want to use static files etc.

    if request.user.is_authenticated:
        template_name = "server_error_logged_in.html"
    else:
        template_name = "server_error_unauth.html"
    t = get_template(template_name)
    return t.render(request=request, context=context)


@login_not_required
def authenticated(request):
    return JsonResponse({"authenticated": request.user.is_authenticated})


def version(request):
    git = Git(settings.BASE_DIR)

    deployments = []
    is_first = True
    for deployment in Deployment.objects.order_by('-created').all()[0:10]:
        if is_first:
            if deployment.git_hash != git.hash:
                # git hash doesn't match most recent deploy
                # inject one to highlight that
                deployments.append({
                    "git_hash": git.hash,
                    "created": None,
                    "git_link": None,
                })
        is_first = False

        deployment_git_hash = deployment.git_hash
        deployment_git_link = None
        if git.site and git.hash and deployment_git_hash:
            if git.hash != deployment_git_hash:
                deployment_git_link = f"{git.site}/compare/{deployment_git_hash}...{git.hash}"
            else:
                # note: the links are for what's different between the current version and a previous deploy
                # if the hashes are the same, it's the same deploy - so only showing the changes in the most recent
                # commit is misleading
                # deployment_git_link = f"{git.site}/commit/{git.hash}"
                pass

        deployments.append({
            "git_hash": deployment.git_hash,
            "created": deployment.created,
            "git_link": deployment_git_link
        })

    weekly_update_users = []
    if request.user.is_superuser:
        all_users = User.objects.filter(is_active=True, email__isnull=False).order_by('email')
        for user in all_users:
            # user email could be blank instead of null
            if user.email and UserSettings.get_for_user(user).email_weekly_updates:
                weekly_update_users.append(user)

    libraries = ["django", "celery", "cdot"]
    versions_dict = {
        "python": sys.version,
        "postgresql": get_postgresql_version(),
    }
    for library in libraries:
        versions_dict[library] = metadata.version(library)

    context = {
        "git": git,
        "deployment_history": deployments,
        "weekly_update_users": weekly_update_users,
        "versions": versions_dict,
    }
    return render(request, 'version.html', context)


def changelog(request):
    return render(request, 'changelog.html')


#@cache_page(WEEK_SECS)
@login_not_required
def external_help(request):
    """ Made this a template so we can override it for branding """

    context = {}
    return render(request, 'external_help.html', context)


@login_not_required
def credits(request):
    """ Public page crediting the data, software, fonts and images VariantGrid uses, with their licences.
        Exact versions are for logged-in users only: they would tell an anonymous visitor which known
        vulnerabilities the server is open to """
    third_party = load_third_party()
    context = {
        "show_versions": request.user.is_authenticated,
        "credited_sources": credited_sources(),
        "data": third_party["data"],
        "tools": third_party["tool"],
        "front_end": third_party["static"] + third_party["bundled"],
        "python_packages": python_packages(),
        "credits": third_party["credit"],
    }
    return render(request, 'credits.html', context)


@login_not_required
def data_privacy(request):
    """ Public page on who can see uploaded data and how it is stored, for settings.DATA_PRIVACY deployments """
    if not settings.DATA_PRIVACY:
        raise Http404("No data and privacy page on this deployment")

    context = {
        "data_privacy": settings.DATA_PRIVACY,
        "private_user_labs": any(is_per_user_lab_pattern(lab_pattern)
                                 for lab_pattern in settings.USER_CREATE_ORG_LABS.values()),
    }
    return render(request, 'registration/data_privacy.html', context)


@require_superuser
def keycloak_admin(request):
    if request.method == "POST":
        form = KeycloakUserForm(request.POST)
        if form.is_valid():
            cleaned_data = form.cleaned_data
            first_name = cleaned_data['first_name']
            last_name = cleaned_data['last_name']
            email = cleaned_data['email']
            lab = cleaned_data['lab']
            ku = KeycloakNewUser(email=email, first_name=first_name, last_name=last_name, lab=lab)

            try:
                context = vars(ku)
                site = Site.objects.get_current(request)
                context['site'] = site
                context['accounts_email'] = settings.ACCOUNTS_EMAIL

                welcome_text = render_to_string('keycloak/welcome.txt', context=context)
                welcome_email = Email(
                    from_email=settings.ACCOUNTS_EMAIL,
                    to_email=email,
                    subject=f'Welcome to {site.name}',
                    text=welcome_text
                )
                ku.welcome_email = welcome_email

                def send_welcome_email():
                    welcome_text = render_to_string('keycloak/welcome.txt', context=context)
                    welcome_html = render_to_string('keycloak/welcome.html', context=context)
                    EmailLog.send_mail(
                        from_email=settings.ACCOUNTS_EMAIL,
                        subject=f'Welcome to {site.name}',
                        html=welcome_html,
                        text=welcome_text,
                        recipient_list=[email]
                    )

                Keycloak().add_user(ku, send_welcome_email)

                messages.success(request, 'User created and notified')
            except KeycloakError as kce:
                messages.error(request, str(kce))
            except Exception as e:
                report_exc_info(request=request)
                messages.error(request, str(e))

    else:
        form = KeycloakUserForm()

    context = {
        "form": form
    }

    return render(request, 'keycloak_admin.html', context)


class ContactUsForm(forms.Form):
    captcha = ReCaptchaField(widget=ReCaptchaV3)
    name = forms.CharField(max_length=200)
    email = forms.EmailField(max_length=200)
    message = forms.CharField(widget=forms.Textarea)


@login_not_required
class ContactFormView(FormView):
    form_class = ContactUsForm
    template_name = "registration/contact_us.html"

    def post(self, request, *args, **kwargs):
        form = ContactUsForm(data=request.POST)
        context = {"form": form}
        if form.is_valid():
            try:
                self.send_message(form)
                messages.success(request, "Your details have been sent")
                context["sent"] = True
            except Exception:
                report_exc_info(request=request)
                # TODO, maybe grab an email from settings at this point?
                messages.error(request, "There was an error with the contact form. Please try again later")

        return render(request, self.template_name, context)

    def send_message(self, form):
        nb = AdminNotificationBuilder("Contact Us", is_communication=True)
        nb.add_header("Contact Us")
        nb.add_field("From", form.cleaned_data.get('name'))
        nb.add_field("Email", form.cleaned_data.get('email'))
        nb.add_markdown(form.cleaned_data.get('message'))
        nb.send()

"""
def contact_us(request):
    name = ""
    email = ""
    message = ""
    if request.method == "POST":
        name = request.POST.get("name")
        email = request.POST.get("email")
        message = request.POST.get("message")
        if not email:


    context = {
        "name": name,
        "email": email,
        "message": message
    }

    return render(request, 'registration/contact_us.html', {})
"""
