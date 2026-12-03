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


class vn32_t593(MacroUpgrade):
    """Upgrade macro for ticket #593 by Matthew Naylor."""

    BEFORE_TAG = "vn3.2"
    AFTER_TAG = "vn3.2_t593"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/um-chemistry
        """Upgrade a UM runtime app configuration."""
        nml = "namelist:chemistry"
        var = "ukca_chem_full_chunk_size"
        val = "-1,-1,-1"
        self.add_setting(config, [nml, var], val)
        return config, self.reports


class vn32_t960(MacroUpgrade):
    """Upgrade macro for ticket TTTT by Unknown."""

    BEFORE_TAG = "vn3.2_t593"
    AFTER_TAG = "vn3.3"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/um-chemistry
        # Blank Upgrade Macro
        return config, self.reports
