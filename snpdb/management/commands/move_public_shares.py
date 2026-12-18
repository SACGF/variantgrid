#!/usr/bin/env python3
"""
Reports what is shared with the `public` group, and moves what owners shared there to `logged_in_users` (#3038).

Every user joins both groups, so until a deployment has public pages they mean the same thing; with settings.PUBLIC_PAGES
on, `public` is what a visitor without a login sees. Shares the deployment makes of its reference data stay: PanelApp
and enrichment kit gene lists, analysis templates, the ownerless default custom columns and tag configs, and
classifications (ShareLevel.PUBLIC is already a deliberate outward share). Everything else moves - samples, VCFs,
cohorts, analyses (template runs included, which are built from a user's sample), gene lists, pedigrees - and so do
user, lab, organisation and global settings that share new uploads with `public`. Owners opt back in from the sharing
page.

Prints the report; --apply moves, only on a deployment that turns a public page on, and records that it has run
(`snpdb/public_shares.py`): gunicorn refuses to start with public pages on until then. A migration registers it where
public pages are on; a deployment that turns them on later runs it by hand.
"""
from collections import Counter, defaultdict

from django.conf import settings
from django.contrib.contenttypes.models import ContentType
from django.core.management.base import BaseCommand, CommandError
from django.db import transaction
from django.db.models import Q
from guardian.models import GroupObjectPermission

from analysis.models import Analysis
from genes.models import GeneList, GeneListCategory
from library.guardian_utils import all_users_group, public_group
from snpdb.models import (
    CustomColumnsCollection,
    SettingsInitialGroupPermission,
    TagConfigCollection,
)
from snpdb.public_shares import record_public_shares_moved

# Reference data the deployment shares with `public` itself
_KEPT = {
    GeneList: Q(category__name=GeneListCategory.PANEL_APP_CACHE) | Q(user__username=settings.SEQAUTO_USER),
    Analysis: Q(template_type__isnull=False),
    CustomColumnsCollection: Q(user__isnull=True),
    TagConfigCollection: Q(user__isnull=True),
}
_KEPT_APPS = {"classification"}


def _model_label(content_type: ContentType) -> str:
    return f"{content_type.app_label}.{content_type.model}"


class Command(BaseCommand):
    def add_arguments(self, parser):
        parser.add_argument("--apply", action="store_true", help="Move the shares (default only reports)")

    def handle(self, *args, **options):
        apply = options["apply"]
        if apply and not any(settings.PUBLIC_PAGES.values()):
            raise CommandError("No settings.PUBLIC_PAGES are on, so 'public' still means every logged-in user here - "
                               "nothing to move")

        to_move = self._object_permissions_to_move()
        initial_permissions = self._initial_permissions_to_move()
        self._report(to_move, initial_permissions)
        if apply:
            self._move(to_move, initial_permissions)

    @staticmethod
    def _object_permissions_to_move() -> list[GroupObjectPermission]:
        rows_by_content_type = defaultdict(list)
        for gop in GroupObjectPermission.objects.filter(group=public_group()).select_related("content_type",
                                                                                               "permission"):
            rows_by_content_type[gop.content_type].append(gop)

        to_move = []
        for content_type, rows in rows_by_content_type.items():
            model = content_type.model_class()
            if content_type.app_label in _KEPT_APPS:
                kept_pks = {gop.object_pk for gop in rows}
            elif kept_q := _KEPT.get(model):
                object_pks = [model._meta.pk.to_python(gop.object_pk) for gop in rows]
                kept_qs = model.objects.filter(kept_q, pk__in=object_pks)
                kept_pks = {str(pk) for pk in kept_qs.values_list("pk", flat=True)}
            else:
                kept_pks = set()
            to_move.extend(gop for gop in rows if gop.object_pk not in kept_pks)
        return to_move

    @staticmethod
    def _initial_permissions_to_move() -> list[SettingsInitialGroupPermission]:
        """ Settings that share new uploads with public """
        return list(SettingsInitialGroupPermission.objects.filter(group=public_group())
                    .filter(Q(read=True) | Q(write=True)).select_related("settings"))

    def _report(self, to_move: list[GroupObjectPermission],
                initial_permissions: list[SettingsInitialGroupPermission]):
        shared = Counter(_model_label(gop.content_type) for gop in
                         GroupObjectPermission.objects.filter(group=public_group()).select_related("content_type"))
        moving = Counter(_model_label(gop.content_type) for gop in to_move)
        self.stdout.write("Shared with 'public' (object permissions): model, total, kept, to move")
        for label, total in sorted(shared.items()):
            self.stdout.write(f"  {label}: {total}, {total - moving[label]}, {moving[label]}")

        self.stdout.write("To move, by owner:")
        for label, owners in sorted(self._owners(to_move).items()):
            owner_counts = ", ".join(f"{owner}: {count}" for owner, count in owners.most_common())
            self.stdout.write(f"  {label}: {owner_counts}")

        self.stdout.write(f"Settings sharing new uploads with 'public': {len(initial_permissions)}")
        for sigp in initial_permissions:
            self.stdout.write(f"  {sigp}")

    @staticmethod
    def _owners(to_move: list[GroupObjectPermission]) -> dict[str, Counter]:
        pks_by_content_type = defaultdict(set)
        for gop in to_move:
            pks_by_content_type[gop.content_type].add(gop.object_pk)

        owners = {}
        for content_type, object_pks in pks_by_content_type.items():
            model = content_type.model_class()
            pks = [model._meta.pk.to_python(pk) for pk in object_pks]
            field_names = {f.name for f in model._meta.get_fields()}
            if "user" in field_names:
                usernames = model.objects.filter(pk__in=pks).values_list("user__username", flat=True)
                owners[_model_label(content_type)] = Counter(username or "(none)" for username in usernames)
            else:
                owners[_model_label(content_type)] = Counter({"(no owner field)": len(pks)})
        return owners

    def _move(self, to_move: list[GroupObjectPermission],
              initial_permissions: list[SettingsInitialGroupPermission]):
        logged_in_users = all_users_group()
        with transaction.atomic():
            GroupObjectPermission.objects.bulk_create(
                [GroupObjectPermission(group=logged_in_users, permission=gop.permission,
                                       content_type=gop.content_type, object_pk=gop.object_pk) for gop in to_move],
                ignore_conflicts=True)
            GroupObjectPermission.objects.filter(pk__in=[gop.pk for gop in to_move]).delete()

            for sigp in initial_permissions:
                logged_in_sigp, _ = SettingsInitialGroupPermission.objects.get_or_create(settings=sigp.settings,
                                                                                         group=logged_in_users)
                logged_in_sigp.read = logged_in_sigp.read or sigp.read
                logged_in_sigp.write = logged_in_sigp.write or sigp.write
                logged_in_sigp.save()
                sigp.read = False
                sigp.write = False
                sigp.save()
            moved = (f"Moved {len(to_move)} object permissions and {len(initial_permissions)} initial permission "
                     "settings from 'public' to 'logged_in_users'")
            record_public_shares_moved(note=moved)
        self.stdout.write(moved)
