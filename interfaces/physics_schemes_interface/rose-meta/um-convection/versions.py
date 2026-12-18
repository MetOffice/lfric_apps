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

class vn32_t717(MacroUpgrade):
    # Upgrade macro for PR#717 by Mike Whitall

    BEFORE_TAG = "vn3.2"
    AFTER_TAG = "vn3.2_t717"

    def upgrade(self, config, meta_config=None):
        # Add settings

        # Add new comorph namelist
        # Append after 'convection' in configuration.nml
        source = self.get_setting_value(
            config, ["file:configuration.nml", "source"]
        )
        source = re.sub(
            r"(\(?)namelist:convection(\)?)(\n)",
            r"\1namelist:convection\2\3 (namelist:comorph)\n",
            source
        )
        self.change_setting_value(
            config, ["file:configuration.nml", "source"], source
        )

        # Move existing comorph namelist entries from the "convection"
        # namelist to the new "comorph" namelist.
        nml1 = "namelist:convection"
        nml2 = "namelist:comorph"
        for entry in ["par_gen_mass_fac", "par_gen_rhpert",
                      "par_radius_ppn_max", "resdep_precipramp", "dx_ref"]:
            source = self.get_setting_value(config, [nml1, entry])
            self.remove_setting(config, [nml1, entry])
            self.add_setting(config, [nml2, entry], source)

        # Add new namelist entries with previous hardwired default values
        nml = "namelist:comorph"

        # Top-level settings
        self.add_setting(config, [nml, "n_dndraft_types"], "1")
        self.add_setting(config, [nml, "cf_conv_fac"], "2.0")
        self.add_setting(config, [nml, "wind_w_buoy_fac"], "1.0")
        self.add_setting(config, [nml, "overlap_power"], "0.5")
        self.add_setting(config, [nml, "rain_area_min"], "0.05")

        # Conv triggering and parcel initialisation
        self.add_setting(config, [nml, "par_gen_pert_fac"], "0.333")
        self.add_setting(config, [nml, "par_gen_core_fac"], "3.0")
        self.add_setting(config, [nml, "par_radius_init_method"],
                                 "'linear_p_q'")
        self.add_setting(config, [nml, "par_radius_knob"], "0.45")
        self.add_setting(config, [nml, "par_radius_knob_max"], "2.0")
        self.add_setting(config, [nml, "ass_min_radius"], "500.0")

        # Plume model
        self.add_setting(config, [nml, "ent_coef"], "0.2")
        self.add_setting(config, [nml, "core_ent_cmr"], ".true.")
        self.add_setting(config, [nml, "core_ent_fac"], "1.0")
        self.add_setting(config, [nml, "min_cmr"], "2.0")
        self.add_setting(config, [nml, "max_cmr"], "6.0")
        self.add_setting(config, [nml, "drag_coef_par"], "0.5")
        self.add_setting(config, [nml, "par_radius_evol_method"],
                                 "'no_detrain'")

        # In-plume microphysics
        self.add_setting(config, [nml, "autoc_opt"], "'quadratic'")
        self.add_setting(config, [nml, "coef_auto"], "0.025")
        self.add_setting(config, [nml, "hetnuc_temp"], "263.0")
        self.add_setting(config, [nml, "cf_area_coef"], "10.0")
        self.add_setting(config, [nml, "wind_w_fac"], "1.0")
        self.add_setting(config, [nml, "col_eff_coef"], "1.0")
        self.add_setting(config, [nml, "drag_coef_cond"], "0.5")
        self.add_setting(config, [nml, "vent_factor"], "0.25")
        self.add_setting(config, [nml, "rho_rim"], "600.0")
        self.add_setting(config, [nml, "nconc_cl"], "1.0E8")
        self.add_setting(config, [nml, "nconc_rain"], "1000.0")
        self.add_setting(config, [nml, "nconc_cf"], "300.0")
        self.add_setting(config, [nml, "nconc_snow"], "300.0")
        self.add_setting(config, [nml, "nconc_graup"], "100.0")
        self.add_setting(config, [nml, "tdep_n_cl"], "0.0")
        self.add_setting(config, [nml, "tdep_n_cf"], "8.18")

        return config, self.reports


class vn32_t776(MacroUpgrade):
    # Upgrade macro for PR#776 by Mike Whitall

    BEFORE_TAG = "vn3.2_t717"
    AFTER_TAG = "vn3.2_t776"

    def upgrade(self, config, meta_config=None):
        # Add settings

        # CoMorph settings
        nml = "namelist:comorph"

        # Rearrangement of code means min_radius need to be scaled by
        # 1 / par_radius_knob to get same behaviour as before
        prk = float( self.get_setting_value(config, [nml,"par_radius_knob"]) )
        asm = float( self.get_setting_value(config, [nml,"ass_min_radius"]) )
        self.change_setting_value(config, [nml,"ass_min_radius"], str(asm/prk) )

        self.add_setting(config, [nml,"min_radius_fac"], str(0.25/prk) )

        # Was the hard-wired comorph_constants_mod value par_gen_radius_fac
        self.add_setting(config, [nml,"turb_len_fac"], "8.0")

        return config, self.reports


class vn32_t240(MacroUpgrade):
    # Upgrade macro for Issue#240 by Mike Whitall

    BEFORE_TAG = "vn3.2_t776"
    AFTER_TAG = "vn3.2_t240"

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
