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


class vn33_t240(MacroUpgrade):
    # Upgrade macro for Issue#240 by Mike Whitall

    BEFORE_TAG = "vn3.3"
    AFTER_TAG = "vn3.3_t240"

    def upgrade(self, config, meta_config=None):
        # Add settings

        # CoMorph settings
        nml = "namelist:comorph"

        # Add switch for separate snow and ice-cloud within CoMorph
        self.add_setting(config, [nml,"cv_snow"], ".false.")

        # Autoconversion settings renamed to allow for specifying differently
        # for liquid-to-rain and ice-to-snow
        autopt = self.get_setting_value(config, [nml,"autoc_opt"])
        cfauto = self.get_setting_value(config, [nml,"coef_auto"])
        self.remove_setting(config, [nml,"autoc_opt"])
        self.remove_setting(config, [nml,"coef_auto"])
        self.add_setting(config, [nml,"autoc_cl_opt"], autopt)
        self.add_setting(config, [nml,"coef_auto_cl"], cfauto)

        # Add new ice-to-snow autoconversion settings
        self.add_setting(config, [nml,"autoc_cf_opt"], "'quadratic'")
        self.add_setting(config, [nml,"coef_auto_cf"], "0.025")

        # Also need to add autoconversion thresholds to the namelist
        # (this was somehow missed-out in PR #717).
        self.add_setting(config, [nml,"q_cl_auto"], "1.0E-3")
        self.add_setting(config, [nml,"q_cf_auto"], "1.0E-3")

        # Add tuning factor for collection of ice by snow
        self.add_setting(config, [nml,"col_eff_ice_ice"], "1.0")

        return config, self.reports
