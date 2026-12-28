import logging
import re

from django.contrib import messages
from django.http.response import (
    HttpResponse,
    HttpResponseBadRequest,
)
from django.shortcuts import get_object_or_404, redirect, render
from django.views.decorators.cache import cache_page
from django.views.decorators.http import require_POST

from analysis.tag_operations import (
    TagOperation,
    describe_tag_operation,
    get_merge_suggestions,
    get_tag_operations,
    get_tag_usage,
    get_tag_usage_by_tag_id,
    merge_tag,
    reinstate_tag,
    retire_tag,
    set_tag_allele_origin,
    set_tag_requires_classification,
)
from library.constants import WEEK_SECS
from library.django_utils import (
    add_save_message,
    require_superuser,
)
from library.utils import empty_to_none
from snpdb import forms
from snpdb.forms import (
    TagForm,
)
from snpdb.models import (
    TAG_ALLELE_ORIGIN_CHOICES,
    VARIANT_TAG_STALE_DAYS_CHOICES,
    Tag,
    TagConfigCollection,
    UserSettings,
)
from snpdb.utils import get_tag_styles_and_colors

TAG_OPERATION_HISTORY_LIMIT = 50
RGB_PATTERN = re.compile(r"#[0-9a-fA-F]{6}")


def _get_tag_operation_history() -> list[dict]:
    """ Recent operations on the tag vocabulary, for the tag settings page """
    return [{
        "tag_id": log_entry.object_pk,
        "operation": TagOperation(log_entry.additional_data["operation"]).label,
        "detail": describe_tag_operation(log_entry),
        "user": log_entry.actor,
        "timestamp": log_entry.timestamp,
    } for log_entry in get_tag_operations()[:TAG_OPERATION_HISTORY_LIMIT]]


def _get_tag_summaries() -> list[dict]:
    """ Per-tag usage counts + possible typo twins, for the tag settings table """
    usage_by_tag_id = get_tag_usage_by_tag_id()
    merge_suggestions = get_merge_suggestions()
    tags_by_id = Tag.live_qs().in_bulk()
    return [{
        "tag": tags_by_id[tag_id],
        "tag_id": tag_id,
        "usage": usage,
        "suggestions": merge_suggestions.get(tag_id, []),
    } for tag_id, usage in sorted(usage_by_tag_id.items())]


def tag_settings(request):
    form = forms.CreateTagForm(request.POST or None)
    if request.method == "POST":
        valid = form.is_valid()
        if valid:
            tag = form.save()
            name = f"Tag {tag}"
        else:
            name = "Tag"
        add_save_message(request, valid, name, created=True)

    user_settings = UserSettings.get_for_user(request.user)
    user_settings_tag_config = user_settings.tag_config
    user_tag_styles, user_tag_colors = get_tag_styles_and_colors(request.user, user_settings_tag_config)
    context_dict = {
        'form': form,
        "user_settings_tag_config": user_settings_tag_config,
        'user_tag_styles': user_tag_styles,
        'user_tag_colors': user_tag_colors,
        'tag_summaries': _get_tag_summaries(),
        'allele_origin_choices': TAG_ALLELE_ORIGIN_CHOICES,
        'retired_tags': Tag.objects.filter(retired__isnull=False).order_by("-retired"),
        'tag_operations': _get_tag_operation_history(),
    }
    return render(request, 'snpdb/settings/tag_settings.html', context_dict)


@require_superuser
def tag_merge(request, tag_id):
    """ Merges the tag in the URL into another - always stated from the dying tag's side """
    dying_tag = get_object_or_404(Tag, pk=tag_id, retired__isnull=True)
    surviving_tag = None
    if surviving_tag_id := request.GET.get("into") or request.POST.get("surviving_tag"):
        surviving_tag = Tag.live_qs().filter(pk=surviving_tag_id).exclude(pk=dying_tag.pk).first()

    if request.method == "POST":
        confirm = request.POST.get("confirm_tag_name", "")
        if surviving_tag is None:
            messages.add_message(request, messages.ERROR, "Choose an existing tag to merge into")
        elif confirm != dying_tag.pk:
            messages.add_message(request, messages.ERROR,
                                 f"Type '{dying_tag}' exactly to confirm the merge")
        else:
            result = merge_tag(dying_tag, surviving_tag, request.user)
            messages.add_message(request, messages.INFO, result.description())
            return redirect('tag_settings')

    context = {
        "dying_tag": dying_tag,
        "surviving_tag": surviving_tag,
        "usage": get_tag_usage(dying_tag),
        "other_tags": Tag.live_qs().exclude(pk=dying_tag.pk).order_by("pk"),
        "suggestions": get_merge_suggestions().get(dying_tag.pk, []),
    }
    return render(request, 'snpdb/settings/tag_merge.html', context)


@require_superuser
@require_POST
def tag_retire(request, tag_id):
    """ Stop offering a tag - what already uses it is left alone """
    tag = get_object_or_404(Tag, pk=tag_id)
    try:
        retire_tag(tag, request.user, reason=request.POST.get("reason") or None)
        messages.add_message(request, messages.INFO,
                             f"Retired '{tag}' - it's no longer offered, existing tagging is unchanged")
    except ValueError as ve:
        messages.add_message(request, messages.ERROR, str(ve))
    return redirect('tag_settings')


@require_superuser
@require_POST
def tag_set_allele_origin(request, tag_id):
    """ Which side of the house a tag belongs to - the tag stats page filters on it """
    tag = get_object_or_404(Tag, pk=tag_id)
    try:
        set_tag_allele_origin(tag, request.POST.get("allele_origin_bucket"), request.user)
        messages.add_message(request, messages.INFO,
                             f"'{tag}' allele origin is now {tag.get_allele_origin_bucket_display()}")
    except ValueError as ve:
        messages.add_message(request, messages.ERROR, str(ve))
    return redirect('tag_settings')


@require_superuser
@require_POST
def tag_set_requires_classification(request, tag_id):
    """ Whether tagging a variant with this puts it in the sample/patient page's classify queue """
    tag = get_object_or_404(Tag, pk=tag_id)
    requires_classification = bool(request.POST.get("requires_classification"))
    set_tag_requires_classification(tag, requires_classification, request.user)
    if requires_classification:
        message = f"Variants tagged '{tag}' now show up as needing classification"
    else:
        message = f"Variants tagged '{tag}' no longer show up as needing classification"
    messages.add_message(request, messages.INFO, message)
    return redirect('tag_settings')


@require_superuser
@require_POST
def tag_reinstate(request, tag_id):
    """ Put a retired tag back into circulation """
    tag = get_object_or_404(Tag, pk=tag_id)
    try:
        reinstate_tag(tag, request.user)
        messages.add_message(request, messages.INFO, f"Reinstated '{tag}'")
    except ValueError as ve:
        messages.add_message(request, messages.ERROR, str(ve))
    return redirect('tag_settings')


def view_tag_config_collection(request, tag_config_collection_id):
    tag_config_collection = TagConfigCollection.get_for_user(request.user, pk=tag_config_collection_id)
    has_write_permission = tag_config_collection.can_write(request.user)
    if not has_write_permission:
        msg = "You do not have permission to edit this tag config. " \
              "If you wish to customise it, click 'clone' and modify the copy"
        messages.add_message(request, messages.WARNING, msg)

    if request.method == "POST":
        tag_config_collection.check_can_write(request.user)
        if name := request.POST.get("name"):
            tag_config_collection.name = name
            tag_config_collection.save()
        elif tag_order_str := request.POST.get("tag_order"):
            valid_tag_ids = set(Tag.objects.values_list("pk", flat=True))
            for i, tag_id in enumerate(tag_order_str.split(",")):
                if tag_id in valid_tag_ids:
                    tag_config_collection.tagconfig_set.update_or_create(tag_id=tag_id,
                                                                        defaults={"sort_order": i})
        elif quick_tag_id := request.POST.get("quick_tag"):
            # A row can exist purely to hold this, the same way one can exist purely to hold sort_order
            if Tag.objects.filter(pk=quick_tag_id).exists():
                quick_tag = request.POST.get("value") == "true"
                tag_config_collection.tagconfig_set.update_or_create(tag_id=quick_tag_id,
                                                                    defaults={"quick_tag": quick_tag})
        elif "variant_tag_stale_days" in request.POST:
            stale_days = empty_to_none(request.POST["variant_tag_stale_days"])
            if stale_days is not None:
                stale_days = int(stale_days)
                if stale_days not in dict(VARIANT_TAG_STALE_DAYS_CHOICES):
                    raise ValueError(f"Unknown variant_tag_stale_days: {stale_days}")
            tag_config_collection.variant_tag_stale_days = stale_days
            tag_config_collection.increment_version()  # Saves, and expires the node caches showing staleness
        elif "show_resolved_variant_tags" in request.POST:
            tag_config_collection.show_resolved_variant_tags = request.POST["show_resolved_variant_tags"] == "true"
            tag_config_collection.save()
        return HttpResponse()  # Nobody ever looks at this

    user_tag_styles, user_tag_colors = get_tag_styles_and_colors(request.user, tag_config_collection)
    context = {
        "tag_config_collection": tag_config_collection,
        "has_write_permission": has_write_permission,
        'user_tag_styles': user_tag_styles,
        'user_tag_colors': user_tag_colors,
        'quick_tags': tag_config_collection.get_quick_tags(),
        'variant_tag_stale_days_choices': VARIANT_TAG_STALE_DAYS_CHOICES,
    }
    return render(request, 'snpdb/settings/view_tag_config_collection.html', context)


@require_POST
def set_tag_color(request, tag_config_collection_id):
    tcc = TagConfigCollection.get_for_user(request.user, pk=tag_config_collection_id, write=True)
    rgb = request.POST['rgb']
    if not RGB_PATTERN.fullmatch(rgb):
        return HttpResponseBadRequest("rgb must be '#rrggbb'")
    tag = get_object_or_404(Tag, pk=request.POST['tag'])
    tc = tcc.tagconfig_set.get_or_create(tag=tag)[0]
    tc.rgb = rgb
    tc.save()
    logging.info("set_tag_color: saved %s", tc)
    return HttpResponse()


@cache_page(WEEK_SECS)
def tag_autocomplete_form(request):
    """ This is an absolutely minimal HTML to create a Tag autocomplete form (used for load()) """

    context = {"tag_form": TagForm()}
    return render(request, 'snpdb/tag_autocomplete_form.html', context)
