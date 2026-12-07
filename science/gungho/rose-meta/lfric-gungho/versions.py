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


class vn33_t881(MacroUpgrade):
    """Upgrade macro for ticket TTTT by Unknown."""

    BEFORE_TAG = "vn3.3"
    AFTER_TAG = "vn3.3_t881"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/lfric-gungho
        choice_nml = "namelist:section_choice"
        iau_nml = "namelist:iau"
        iau_addinf_nml = "namelist:iau_addinf_io(.*)"
        iau_ainc_nml = "namelist:iau_ainc_io(.*)"
        iau_bcorr_nml = "namelist:iau_bcorr_io(.*)"
        iau = self.get_setting_value(config, [choice_nml, "iau"])
        if iau == ".false.":
            self.ignore_setting(config, [choice_nml, "iau_sst"], state="!!")
            self.ignore_setting(config, [choice_nml, "iau_surf"], state="!!")
            self.ignore_setting(config, [iau_nml], state="!!")
            self.ignore_setting(config, [iau_ainc_nml], state="!!")
        self.enable_setting(config, [iau_nml, "iau_ainc_multifile"])
        self.enable_setting(config, [iau_nml, "iau_mode"])
        self.enable_setting(config, [iau_nml, "iau_outerloop"])
        self.enable_setting(config, [iau_nml, "iau_pc2"])
        self.enable_setting(config, [iau_nml, "iau_tendency_ainc"])
        self.enable_setting(config, [iau_nml, "iau_use_level_one_temp"])
        self.enable_setting(config, [iau_nml, "iau_wet_density"])
        self.enable_setting(config, [iau_nml, "iau_ainc_multifile"])
        self.enable_setting(config, [iau_nml, "iau_use_addinf"])
        self.enable_setting(config, [iau_nml, "iau_use_bcorr"])
        if iau == ".false.":
            self.ignore_setting(config, [choice_nml, "iau_sst"], state="!!")
            self.ignore_setting(config, [choice_nml, "iau_surf"], state="!!")
            self.ignore_setting(config, [iau_nml], state="!!")
            self.ignore_setting(config, [iau_ainc_nml], state="!!")
            self.ignore_setting(config, [iau_bcorr_nml], state="!!")
            self.ignore_setting(config, [iau_bcorr_nml], state="!!")
        use_bcorr_io = self.get_setting_value(
            config, [iau_nml, "iau_use_bcorr"]
        )
        if use_bcorr_io == ".false.":
            self.ignore_setting(config, [iau_bcorr_nml], state="!!")
            self.ignore_setting(
                config, [iau_nml, "iau_tendency_bcorr"], state="!!"
            )
        use_addinf_io = self.get_setting_value(
            config, [iau_nml, "iau_use_addinf"]
        )
        if use_addinf_io == ".false.":
            self.ignore_setting(config, [iau_addinf_nml], state="!!")
            self.ignore_setting(
                config, [iau_nml, "iau_tendency_addinf"], state="!!"
            )
        use_ainc_io = self.get_setting_value(
            config, [iau_nml, "iau_ainc_multifile"]
        )
        if use_ainc_io == ".false.":
            self.ignore_setting(config, [iau_ainc_nml], state="!!")

        return config, self.reports


class vn33_t891(MacroUpgrade):
    """Upgrade macro for ticket #891 by Maureen Cohen."""

    BEFORE_TAG = "vn3.3_t881"
    AFTER_TAG = "vn3.3_t891"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/lfric-gungho
        """Add variable_cp to namelist formulation and the c_p(T) law
        constants to namelist planet"""
        self.add_setting(
            config, ["namelist:formulation", "variable_cp"], ".false."
        )
        # The law constants are only read when variable_cp is true
        variable_cp = self.get_setting_value(
            config, ["namelist:formulation", "variable_cp"]
        )
        state = None if variable_cp == ".true." else "!!"
        self.add_setting(
            config, ["namelist:planet", "cp_law_ref"], "1000.0", state=state
        )
        self.add_setting(
            config, ["namelist:planet", "cp_law_t0"], "460.0", state=state
        )
        self.add_setting(
            config, ["namelist:planet", "cp_law_exponent"], "0.35", state=state
        )
        return config, self.reports
