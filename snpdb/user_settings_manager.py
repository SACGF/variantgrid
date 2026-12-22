from typing import Optional

from django.contrib.auth.models import User

from library.request_context import get_current_user, get_request_variable, set_request_variable
from snpdb.models import AvatarDetails, UserSettings


class UserSettingsManager:

    # can these be replaced with a cache by cookie method somehow?

    @staticmethod
    def get_user_settings(user: Optional[User] = None) -> UserSettings:
        """
        :param user: Preferred if this isn't provided (in which case it'll default tothe logged in user)
        :return:
        """
        current_user = get_current_user()
        if user and user != current_user:
            # if we're looking at non-current user, just return now, don't look at cache
            return UserSettings.get_for(user)

        # otherwise, see if we've asked for this before and returned cached value
        user = current_user if current_user and current_user.is_authenticated else None  # None: the global settings
        if user_settings := get_request_variable("user_settings"):
            return user_settings

        user_settings = UserSettings.get_for(user)
        set_request_variable("user_settings", user_settings)

        return user_settings

    @staticmethod
    def get_avatar_details(user: Optional[User] = None) -> AvatarDetails:
        current_user = get_current_user()
        if user and user != current_user:
            # if we're looking at non-current user, just return now, don't look at cache
            return AvatarDetails.avatar_for(user)

        user = current_user
        if avatar := get_request_variable("user_avatar"):
            return avatar

        user_avatar = AvatarDetails.avatar_for(user)
        set_request_variable("user_avatar", user_avatar)

        return user_avatar

    @staticmethod
    def get_user_timezone():
        """ UserSettings.tz falls back to settings.TIME_ZONE, so this is set with or without a user """
        return UserSettingsManager.get_user_settings().tz
