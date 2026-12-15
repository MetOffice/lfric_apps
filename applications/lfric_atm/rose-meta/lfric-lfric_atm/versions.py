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

class vn33_t1001(MacroUpgrade):
    # Upgrade macro for 1001 by mcdalvi

    BEFORE_TAG = "vn3.3"
    AFTER_TAG = "vn3.3_t1001"

    def upgrade(self, config, meta_config=None):

        # Switch for using interactive BVOC emissions
        self.add_setting( config, 
           ["namelist:chemistry", "l_ukca_ibvoc"],
           ".false." )

        return config, self.reports
