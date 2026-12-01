import re
import sys

from metomi.rose.upgrade import MacroUpgrade  # noqa: F401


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


class vn32_t698(MacroUpgrade):
    """Upgrade macro for ticket #698 by Alan J Hewitt."""

    BEFORE_TAG = "vn3.2"
    AFTER_TAG = "vn3.2_t698"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/um-aerosol
        # Add new settings with the default option SUBCOCSSDU_7mode
        self.add_setting(
            config, ["namelist:aerosol", "mode_setup"], "'SUBCOCSSDU_7mode'"
        )
        # Default to false since this is the setting in all existing tests
        self.add_setting(
            config, ["namelist:aerosol", "l_dust_mp_ageing"], ".false."
        )
        # Default to true since this is the setting in all existing tests
        self.add_setting(
            config, ["namelist:aerosol", "l_ukca_radaer_sustrat"], ".true."
        )
        return config, self.reports


class vn32_t717(MacroUpgrade):
    """Upgrade macro for ticket TTTT by Unknown."""

    BEFORE_TAG = "vn3.2_t698"
    AFTER_TAG = "vn3.2_t717"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/um-convection
        # Add new comorph namelist
        # Append after 'convection' in configuration.nml
        source = self.get_setting_value(
            config, ["file:configuration.nml", "source"]
        )
        source = re.sub(
            r"(\(?)namelist:convection(\)?)(\n)",
            r"\1namelist:convection\2\3 (namelist:comorph)\n",
            source,
        )
        self.change_setting_value(
            config, ["file:configuration.nml", "source"], source
        )
        # Move existing comorph namelist entries from the "convection"
        # namelist to the new "comorph" namelist.
        nml1 = "namelist:convection"
        nml2 = "namelist:comorph"
        for entry in [
            "par_gen_mass_fac",
            "par_gen_rhpert",
            "par_radius_ppn_max",
            "resdep_precipramp",
            "dx_ref",
        ]:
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
        self.add_setting(
            config, [nml, "par_radius_init_method"], "'linear_p_q'"
        )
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
        self.add_setting(
            config, [nml, "par_radius_evol_method"], "'no_detrain'"
        )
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
    """Upgrade macro for ticket TTTT by Unknown."""

    BEFORE_TAG = "vn3.2_t717"
    AFTER_TAG = "vn3.2_t776"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/um-convection
        # CoMorph settings
        nml = "namelist:comorph"
        # Rearrangement of code means min_radius need to be scaled by
        # 1 / par_radius_knob to get same behaviour as before
        prk = float(self.get_setting_value(config, [nml, "par_radius_knob"]))
        asm = float(self.get_setting_value(config, [nml, "ass_min_radius"]))
        self.change_setting_value(
            config, [nml, "ass_min_radius"], str(asm / prk)
        )
        self.add_setting(config, [nml, "min_radius_fac"], str(0.25 / prk))
        # Was the hard-wired comorph_constants_mod value par_gen_radius_fac
        self.add_setting(config, [nml, "turb_len_fac"], "8.0")
        return config, self.reports


class vn32_t593(MacroUpgrade):
    """Upgrade macro for ticket #593 by Matthew Naylor."""

    BEFORE_TAG = "vn3.2_t776"
    AFTER_TAG = "vn3.2_t593"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/um-chemistry
        """Upgrade a UM runtime app configuration."""
        nml = "namelist:chemistry"
        var = "ukca_chem_full_chunk_size"
        val = "-1,-1,-1"
        self.add_setting(config, [nml, var], val)
        return config, self.reports


class vn32_t709(MacroUpgrade):
    """Upgrade macro for ticket #709 by Ian Boutle."""

    BEFORE_TAG = "vn3.2_t593"
    AFTER_TAG = "vn3.2_t709"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/um-microphysics
        self.add_setting(
            config, ["namelist:microphysics", "casim_activation"], "'fixed'"
        )
        return config, self.reports


class vn32_t46(MacroUpgrade):
    """Upgrade macro for ticket #46 by Shusuke Nishimoto."""

    BEFORE_TAG = "vn3.2_t709"
    AFTER_TAG = "vn3.2_t46"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/um-boundary_layer
        mixing_method = self.get_setting_value(
            config, ["namelist:mixing", "method"]
        )
        self.add_setting(config, ["namelist:blayer", "bl_scheme"], "'Kprof'")
        self.add_setting(
            config, ["namelist:blayer", "blending_kprof"], mixing_method
        )
        self.add_setting(
            config, ["namelist:blayer", "cap_blended_ml"], ".false."
        )
        self.add_setting(
            config, ["namelist:blayer", "shallow_cu_maxtop"], "3000.0"
        )
        self.add_setting(
            config, ["namelist:blayer", "blending_hoc"], "'3dte_mk1'"
        )
        self.add_setting(
            config, ["namelist:blayer", "adv_turb_field"], ".true."
        )
        self.add_setting(config, ["namelist:blayer", "bdy_tke"], "'my3'")
        self.add_setting(
            config, ["namelist:blayer", "local_above_tkelvs"], ".true."
        )
        self.add_setting(config, ["namelist:blayer", "my_condense"], ".true.")
        self.add_setting(
            config, ["namelist:blayer", "my_force_initialise"], ".false."
        )
        self.add_setting(
            config, ["namelist:blayer", "my_ini_dbdz_min"], "1.0e-5"
        )
        self.add_setting(
            config, ["namelist:blayer", "my_lowest_pd_surf"], "'bh91'"
        )
        self.add_setting(config, ["namelist:blayer", "my_prod_adj"], ".true.")
        self.add_setting(
            config, ["namelist:blayer", "my_simeq_solver"], "'gauss'"
        )
        self.add_setting(config, ["namelist:blayer", "shcu_buoy"], ".false.")
        self.add_setting(config, ["namelist:blayer", "shcu_levels"], "-1")
        self.add_setting(config, ["namelist:blayer", "tke_levels"], "-1")
        self.add_setting(config, ["namelist:blayer", "use_l_sq"], ".true.")
        return config, self.reports


class vn32_t857(MacroUpgrade):
    """Upgrade macro for ticket #857 by Matthew Hambley."""

    BEFORE_TAG = "vn3.2_t46"
    AFTER_TAG = "vn3.2_t857"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/physics_schemes_interface
        # Blank Upgrade Macro
        return config, self.reports


class vn32_t960(MacroUpgrade):
    """Upgrade macro for ticket TTTT by Unknown."""

    BEFORE_TAG = "vn3.2_t857"
    AFTER_TAG = "vn3.3"

    def upgrade(self, config, meta_config=None):
        # Commands From: rose-meta/um-stochastic_physics
        # Blank Upgrade Macro
        # Commands From: rose-meta/um-spectral_gwd
        # Blank Upgrade Macro
        # Commands From: rose-meta/um-orographic_drag
        # Blank Upgrade Macro
        # Commands From: rose-meta/um-microphysics
        # Blank Upgrade Macro
        # Commands From: rose-meta/um-iau
        # Blank Upgrade Macro
        # Commands From: rose-meta/um-convection
        # Blank Upgrade Macro
        # Commands From: rose-meta/um-cloud
        # Blank Upgrade Macro
        # Commands From: rose-meta/um-chemistry
        # Blank Upgrade Macro
        # Commands From: rose-meta/um-boundary_layer
        # Blank Upgrade Macro
        # Commands From: rose-meta/um-aerosol
        # Blank Upgrade Macro
        # Commands From: rose-meta/physics_schemes_interface
        # Blank Upgrade Macro
        return config, self.reports
