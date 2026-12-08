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


class vn33_t901(MacroUpgrade):
    """Upgrade macro for ticket #901 by Anthony Jones."""

    BEFORE_TAG = "vn3.3"
    AFTER_TAG = "vn3.3_t901"

    def upgrade(self, config, meta_config=None):
        # Metadata-only change: adds the SolInsol option to
        # namelist:aerosol=mode_setup. No configuration changes are needed.
        return config, self.reports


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
