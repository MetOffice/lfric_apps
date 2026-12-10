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


class vn33_t1002(MacroUpgrade):
    """Upgrade macro for ticket #1002 by Thomas Melvin."""

    BEFORE_TAG = "vn3.3"
    AFTER_TAG = "vn3.3_t1002"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/lfric-gungho
        """Extend a_tol and si_tolerance for block_gcr mixed solver"""
        solver_value = self.get_setting_value(
            config, ["namelist:mixed_solver", "si_method"]
        )
        if solver_value == "'block_gcr'":
            section = ["namelist:mixed_solver", "mixed_solver_a_tol"]
            value = self.get_setting_value(config, section)
            self.change_setting_value(
                config, section, value + "," + value + "," + value
            )
            section = ["namelist:mixed_solver", "si_tolerance"]
            value = self.get_setting_value(config, section)
            self.change_setting_value(
                config, section, value + "," + value + "," + value
            )

        return config, self.reports
