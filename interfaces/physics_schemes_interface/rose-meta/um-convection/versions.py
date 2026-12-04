import sys

from metomi.rose.upgrade import MacroUpgrade  # noqa: F401

from .version32_33 import *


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


class vn33_t844(MacroUpgrade):
    # Upgrade macro for Issue#844 by Mike Whitall

    BEFORE_TAG = "vn3.3"
    AFTER_TAG = "vn3.3_t844"

    def upgrade(self, config, meta_config=None):
        # Add settings

        # CoMorph settings
        nml = "namelist:comorph"
        self.add_setting(config, [nml,"prog_ent_opt"], "'off'")
        self.add_setting(config, [nml,"par_radius_ppn_min"], "0.0")
        self.add_setting(config, [nml,"par_radius_ppn_pow"], "1.0")

        nml = "namelist:convection"
        self.add_setting(config, [nml,"tau_conv_prog_precip"], "10800.0")

        return config, self.reports
