import re
import sys

from metomi.rose.upgrade import MacroUpgrade  # noqa: F401

from .version31_32 import *


class UpgradeError(Exception):
    """Exception created when an upgrade fails."""

    def __init__(self, msg):
        self.msg = msg

    def __repr__(self):
        sys.tracebacklimit = 0
        return self.msg

    __str__ = __repr__


"""
Copy this template and complete to add your macro
class vnXX_txxx(MacroUpgrade):
    # Upgrade macro for <TICKET> by <Author>
    BEFORE_TAG = "vnX.X"
    AFTER_TAG = "vnX.X_txxx"
    def upgrade(self, config, meta_config=None):
        # Add settings
        return config, self.reports
"""


class vn32_t744(MacroUpgrade):
    """Upgrade macro for ticket #744 by Maggie Hendry."""

    BEFORE_TAG = "vn3.2"
    AFTER_TAG = "vn3.2_t744"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/jules-lsm
        # Bump tag to pick up metadata changes
        return config, self.reports


class vn32_t400(MacroUpgrade):
    """Upgrade macro for ticket #400 by Dan Copsey."""

    BEFORE_TAG = "vn3.2_t744"
    AFTER_TAG = "vn3.2_t400"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/jules-lsm
        # Is this a coupled model? The easiest way to get this is from the number of sea ice categories.
        nice = int(
            self.get_setting_value(
                config, ["namelist:jules_sea_seaice", "nice"]
            )
        )
        is_coupled = nice > 1
        # Add the new namelist settings
        self.add_setting(
            config, ["namelist:jules_sea_seaice", "l_zenith_albedo"], ".true."
        )
        if is_coupled:
            self.add_setting(
                config,
                ["namelist:jules_sea_seaice", "meltpond_alb_vn"],
                "'malinka'",
            )
        else:
            self.add_setting(
                config,
                ["namelist:jules_sea_seaice", "meltpond_alb_vn"],
                "'none'",
            )
        self.add_setting(
            config,
            ["namelist:jules_sea_seaice", "snow_grain_size_max"],
            "140.0",
        )
        self.add_setting(
            config, ["namelist:jules_sea_seaice", "snow_grain_size_min"], "70.0"
        )
        self.add_setting(
            config, ["namelist:jules_sea_seaice", "snowpatch"], "0.02"
        )
        return config, self.reports


class vn32_t960(MacroUpgrade):
    """Upgrade macro for ticket TTTT by Unknown."""

    BEFORE_TAG = "vn3.2_t400"
    AFTER_TAG = "vn3.3"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/jules-lsm
        # Blank Upgrade Macro
        return config, self.reports
