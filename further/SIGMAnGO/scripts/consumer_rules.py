"""Reviewed P0.6 reader contracts. Cell and source line numbers both start at one."""

NOTEBOOKS = {
    "paper": ("20261021_plot_paper_2.ipynb",
              "3e5340d61d05be6f45132203b50fd196d286871eccac0c17d8af7776c1e3fd41"),
    "rs": ("20261118_canfar_rSFMS_7000_SFH16_vs_8900.ipynb",
           "9588c4d82b37be695bf994f07c00e5865ae6f003bb56e1b4289505b1ccc6e781"),
    "ke": ("20261211_MAUVE_Ke01_BPT_pairs_and_delta_fits.ipynb",
           "92640db5b295c1bf2693de461585ba7e9f5d32ac930d3bd7523a3ef411573d09"),
    "mz": ("20261208_initial_check_integrated_MZR.ipynb",
           "216d863be040b2b0f9efab3c7d29c016a1b657a76493d20dda656fbc7a0a891f"),
}
DRIVERS = {"mass": "Mass.py", "gas": "SFR+Z.py", "ew": "proxy_EWHa.py"}
LINES = ("HA6562", "HB4861", "OIII5006", "NII6583", "SII6716", "SII6730")
SFH16 = "7000_SFH16"


def rules_for(gas_lines):
    """Expand per field, access and branch. Keep alternate paths out of measured counts."""
    rows = []

    def add(role, at, fields, purpose, access="image", key="", fallback="", condition="required"):
        for field in fields.split():
            rows.append(dict(consumer=consumer, route=route, file_id=f"{owner[role]}.{role}",
                             selector=field, access=access, key=key, condition=condition,
                             fallback=fallback, source=source, location=at, selection=purpose))

    def cards(role, at, field, keys, use, fallback=""):
        for key in keys.split():
            add(role, at, field, use, "card", key, fallback)

    def wcs(role, at, field, purpose):
        add(role, at, field, purpose, "wcs")

    mass, gas, ew = "mass_reference", "gas_reference", "ew_reference"
    for route in ("7000", SFH16, "8900"):
        consumer = "mass"
        source = DRIVERS[consumer]
        owner = dict(spatial_binning=route.split("_")[0], observed_cube="shared",
                     sfh_weights=route, sfh_maps=route)
        add("spatial_binning", "1163-1169", "#1", "Spatial grouping by BINID")
        add("spatial_binning", "1163-1169", "#2", "FLUX loaded separately, no later arithmetic use")
        add("spatial_binning", "1636-1639", "BINID", "Bin membership for R photometry")
        wcs("spatial_binning", "1946-1948", "#1", "Area per pixel and output coordinates")
        add("spatial_binning", "1880-1882", "*", "Clone input HDUs before appending mass", "copy")
        add("observed_cube", "1429-1431", "DATA", "Observed cube for R photometry")
        wcs("observed_cube", "1455-1460", "DATA", "Spectral wavelength grid and native unit")
        add("observed_cube", "1435-1446", "STAT", "Photometry variance", fallback="bin scatter",
            condition="enabled and same shape as DATA")
        add("sfh_weights", "1176-1182", "#1", "Template coefficients", "column", "WEIGHTS")
        for column in ("LOGAGE", "METAL", "ALPHA"):
            add("sfh_weights", "1221-1235", "#2", "GRID row unpacked in column order", "column", column)
        cards("sfh_weights", "983-990", "#1", "LMIN LMAX NORM_TEMP TEMPLATE_SET LIBRARY LSF_TEMP",
              "light_norm_to_r checks against CONFIG")
        add("sfh_maps", "1766-1767", "EBV", "Stellar attenuation")
        add("sfh_maps", "1768-1779", "EBV_ERR|EBV_ERROR|E_BV_ERR|EBV_STD|EBV_SIGMA",
            "Stellar attenuation error", fallback="NaN error array", condition="first available")

    for route, lines in gas_lines.items():
        owner = dict.fromkeys((mass, gas, "gas_bin", "mask", "continuum"), route)
        consumer = "gas"
        source = DRIVERS[consumer]
        add(mass, "890-895", "BINID|#1", "Mean per stellar bin before masking")
        add("mask", "843-875", "MASKFILE", "Keep zero, row-major", "column", "MASK",
            "no mask if file absent", "first matching 2D image takes precedence over table")
        add("gas_bin", "1096-1099", "V_STARS2 SIGMA_STARS2", "Spatial base maps")
        wcs("gas_bin", "1099-1101", "HA6562_FLUX", "Map shape and output grid")
        for line in lines:
            add("gas_bin", "1103-1139", f"{line}_FLUX {line}_FLUX_ERR",
                "Independent finite means, raw gates and corrected fluxes",
                condition="required" if line in LINES else "discovered matched pair")
        add("gas_bin", "6094-6097", "*", "Clone gas BIN HDUs before appending results", "copy")
        consumer = "ew"
        source = DRIVERS[consumer]
        for suffix, at, default in (("FLUX", "420-441", "1e-20 erg s-1 cm-2"),
                                    ("VEL", "459-482", "km/s")):
            names = "|".join(f"{line}_{suffix}" for line in ("HA6562", "HA6563", "HALPHA6563", "HALPHA"))
            add(gas, at, names, "Observed H-alpha input for bin means")
            cards(gas, at, names, "BUNIT", "Input units", default)
        wcs(gas, "887-905", "HA6562_FLUX|HA6563_FLUX|HALPHA6563_FLUX|HALPHA_FLUX",
            "Selected spatial cards copied to EW primary")
        add(mass, "490-505", "MAGNITUDE_R_UNCORRECTED", "Regular photometry for pseudo-EW")
        wcs(mass, "1222-1224", "MAGNITUDE_R_UNCORRECTED", "R image header passed to OBS_R_FLUX")
        add(mass, "511-521", "BINID|#1", "Group gas and photometry by stellar bin")
        add("continuum", "666-677", "3D", "First 3D image including primary")
        wcs("continuum", "682-726", "3D", "Spectral axis and rest window")
        for key, default in (("BUNIT", "empty"), ("CTYPE3", "CRVAL3 axis fallback"),
                             ("CRVAL3", ""), ("CUNIT3", "Angstrom"), ("CRPIX3", "1"),
                             ("CDELT3|CD3_3", "")):
            cards("continuum", "666-734", "3D", key, "Continuum axis 3 in reference", default)

    for consumer, route in (("paper", "mixed"), ("paper", "regular_first"),
                            ("rs", "mixed"), ("rs", "8900")):
        source = NOTEBOOKS[consumer][0]
        run = "8900" if route == "8900" else "7000"
        fit = SFH16 if route == "mixed" else run
        owner = {mass: fit, "sfh_maps": fit, gas: run, ew: run, "mask": run}
        paper = consumer == "paper"
        for loc in (("3:150-184", "31:171-204") if paper else ("4:42-80",)):
            for role, field, purpose in ((mass, "LOGMASS_SURFACE_DENSITY", "Finite stellar density"),
                                         (ew, "PROXY_EWHA", "Proxy EW > 6 Angstrom"),
                                         ("sfh_maps", "SNR_POSTFIT", "Finite post-fit S/N > 25")):
                add(role, loc, field, purpose)
                wcs(role, loc, field, "Check celestial grid against mass")
            add("mask", loc, "MASKFILE", "Keep zero, row-major", "column", "MASK")
            add(gas, loc, "BIN_ID", "Require finite gas bin")
            wcs(gas, loc, "BIN_ID", "Check gas grid against mass")
            cards(gas, loc, "#0", "CUT_SN NOISE BPTMODE", "Raw Balmer gates and BPT mode both")
            add(gas, loc, "LOGSFR_SURFACE_DENSITY_HII HA6562_SIGMA HA6562_SIGMA_CORR",
                "Finite HII density and 0 < intrinsic H-alpha sigma < 45 km/s")
            add(gas, loc, "HA6562_FLUX HA6562_FLUX_ERR HB4861_FLUX HB4861_FLUX_ERR",
                "Balmer detection for ND" if paper else "Reject SF overlap with Balmer failures")
            if paper:
                add(gas, loc, "LOGSFR_SURFACE_DENSITY LOGSFR_SURFACE_DENSITY_UPPER",
                    "NSF proxy and ND upper layer respectively")
                add(gas, loc, "NII6583_SIGMA NII6583_SIGMA_CORR", "Intrinsic [N II] width")
                extra = "3:243-268" if loc.startswith("3:") else "31:238-304"
                for line in LINES:
                    add(gas, extra, f"{line}_FLUX {line}_FLUX_ERR {line}_FLUX_CORR",
                        "Six-line NSF detection and corrected intensities")
                cards(gas, extra, "#0", "SFRCOEF", "Convert surface density to H-alpha luminosity density")
                cards(gas, extra, "#0", "DUSTLAW", "Provenance", "not recorded")
        if paper:
            add(gas, "3:156-161", "HA6562_FLUX_CORR HA6562_FLUX_ERR_CORR",
                "SF log error from relative H-alpha uncertainty")
            for access in ("image", "wcs"):
                add(mass, "3:367-379", "BINID", "Continuum bin resampling and grid check",
                    access, condition="NGC4654 only")

    consumer, route = "ke", "7000"
    source = NOTEBOOKS[consumer][0]
    owner = {gas: route, "mask": route}
    add("mask", "4:27-35", "MASKFILE|#1", "Row-major zero kept", "column", "MASK",
        "all pixels if file absent", "prefer same-shape image, then table")
    add(gas, "4:36-48", "BIN_ID", "Finite nonnegative integer gas bins, centroids and counts")
    wcs(gas, "4:17-19", "HA6562_FLUX", "Centroids and angular separation")
    for key, default in (("CUT_SN", "3"), ("NOISE", "20"), ("DIST_MPC", "16.5")):
        cards(gas, "4:83-85", "#0", key, "Detection and physical pair separation", default)
    for line in LINES:
        add(gas, "4:87-104", f"{line}_FLUX {line}_FLUX_ERR {line}_FLUX_CORR",
            "Means per gas bin, raw detections and positive corrected BPT ratios")

    consumer, route = "mz", "mixed"
    source = NOTEBOOKS[consumer][0]
    owner = {gas: "7000", "sfh_maps": SFH16}
    add("sfh_maps", "25:7-17", "SNR_POSTFIT", "Strict >25 aperture")
    wcs("sfh_maps", "25:10-17", "SNR_POSTFIT", "Reference for four line maps")
    for line in LINES[:4]:
        add(gas, "25:19-34", line + "_FLUX", "Sum raw flux inside S/N aperture before correction")
        wcs(gas, "25:19-28", line + "_FLUX", "Check each line against SFH16")
    return rows


# Lookup order is part of the historical behaviour. An alternative is not a second input.
LOOKUPS = [
    ("paper", "3:1-16", "all", "v3tk_v7.6.8_7000, independently per product",
     "regular directory first, then _SFH16; plain prefix before qualified, .fits before .fits.gz",
     "skip missing product or inclination >=80; both fits present may change the selected mass"),
    ("paper", "3:99-125", "names", "spatial_binning_maps_further, gas_bin_maps_further, "
     "proxy_EW_maps_further, sfh_maps, mask",
     "SPATIAL_BINNING, gas_BIN and proxy_EW_maps aliases, in listed candidate order",
     "partition by usable, ND and HII with EW and width cuts; remaining usable pixels are NSF"),
    ("rs", "4:1-21", "all", "CANFAR 7000 (SFH16) and 8900 product roots",
     "same filenames as Paper II, names before compression. For 7000 only mass and SFH require "
     "the _SFH16 folder and prefix. 8900 uses regular products only",
     "missing or invalid input recorded by run, compare only successfully loaded pairs"),
    ("ke", "2:25-42", "gas", "one regular 7000 gas_bin_maps_further per catalogue cube",
     "case insensitive .fits or .fits.gz, fail on zero or multiple matches",
     "no stellar fit, EW or S/N postfit cut"),
    ("ke", "4:27-35", "mask", "adjacent {cube}_mask.fits only",
     "same-shape image then MASKFILE then HDU 1 table MASK", "no file means no spatial exclusion"),
    ("mz", "25:3-34", "strict", "regular 7000 gas_bin_maps_further and _SFH16_sfh_maps",
     "exact .fits paths, no 8900 or regular SFH fallback", "strict SNR_POSTFIT >25, member label on pair"),
    ("mz", "21:27-58", "pair", "regular 7000 spatial_binning_maps_further LOGMSTAR",
     "if missing, rescale SFH16 linear map to regular logged whole-cube mass",
     "check ordinary mass within 0.0005 dex and whole-map log SFR within 0.005 dex"),
    ("mass", "608-661", "fits", "shared DATA cube and matched keyword group, plain or gzip",
     "v3tk exact then wildcard, PHANGS fixed then native for NGC4254, NGC4321, NGC4535. "
     "SPATIAL_BINNING or spatial_binning, SFH or sfh, sfh-weights or sfh_weights",
     "missing or competing groups require review"),
    ("gas", "1024-1077", "fits", "matched gas_BIN_maps, gas_bin_maps, BIN_maps or bin_maps",
     "spatial_binning or SPATIAL_BINNING mass with same keyword. mask or MASK may drop keyword. "
     "Search run subdirectory and configured alternative roots including loose files, plain or gzip",
     "require matching regular mass; mask optional"),
    ("ew", "927-1019", "fits", "explicit paths or regular mass, gas and continuum candidates",
     "root and fallback, run directory and loose files. spatial_binning or SPATIAL_BINNING. "
     "Per location try derived gas before gas_bin, gas_BIN, bin or BIN. cont_cube or CONTcube. "
     "Plain and gzip accepted", "gas BIN can supply observed flux and velocity, never corrected H-alpha"),
]


# Auxiliary paths relative to the notebook root unless explicitly marked as embedded.
CATALOG = "mauve_master_wiki_newclass.fits"
PAIR_SEG = "NGC4567_8_photometric_segmentation_7000.fits"
PAIR_GAS = "v3tk_v7.6.8_7000/NGC4567_8/NGC4567_8_gas_bin_maps_further.fits"
PAIR_FIT = "v3tk_v7.6.8_7000/NGC4567_8_SFH16/NGC4567_8_SFH16_"
EXTERNAL = [
    ("paper", "3:86-96", CATALOG, "#1", "Galaxy class", "Stage must match geometry"),
    ("paper", "3:42-96", "MAUVE_effective_radii.csv", "", "galaxy notebook_product_id "
     "mauve_infall_stage center_ra_deg center_dec_deg pa_deg_east_of_north a_re_arcsec "
     "b_re_arcsec inclination_deg intrinsic_axis_ratio_q0", "Radius, component inclination, sample"),
    ("paper", "2:43-50", "MAUVE_galaxy_colors.dat", "", "tokens 2,4", "Skip TOTAL_ASSEMBLED"),
    ("paper", "3:58-82", PAIR_SEG, "#0", "image WCS", "1 and 2 for members, apply log10(b/a) shift"),
    ("paper", "19:7-26", PAIR_SEG, "#0", "LABEL0 WCS", "Photometric mixing pixels"),
    ("paper", "19:11-22", "../v3tk_to_VRI/NGC4567_8_DATACUBE_FINAL_WCS_Pall_mad_red_v3tk_VRI.fits",
     "R_FLUX", "image WCS", "Pair mixing overlay"),
    ("paper", "19:23-26", "simbad_object_crosswalk.csv", "", "component ra_deg dec_deg",
     "Pair component centres"),
    ("paper", "3:367-379", "v3tk_v7.6.8_7000/NGC4654_SFH16/"
     "NGC4654_SFH16_spatial_binning_maps_further.fits", "BINID", "image WCS",
     "Local NGC4654 continuum bins only, regular path preferred when present"),
    ("rs", "3:3-47", "embedded", "", "galaxy notebook_product_id inclination_deg intrinsic_axis_ratio_q0",
     "Embedded geometry snapshot, not the live CSV"),
    ("rs", "4:83-103", PAIR_SEG, "#0", "image WCS", "Labels 1/2, offset mass and SFR for each member"),
    ("ke", "2:25-29", CATALOG, "#1", "Galaxy", "Map NGC4567 and NGC4568 to one cube"),
    ("ke", "4:50-63", PAIR_SEG, "#0", "image WCS", "Retain gas bins entirely in one member"),
    ("mz", "2:24-29", CATALOG, "#1", "Galaxy logMstar class", "Catalogue basis for MZR"),
    ("mz", "10:1-2", CATALOG, "#1", "logSFR", "Catalogue SFR for separate FMR comparison"),
    ("mz", "8:11-21", "MAUVE_galaxy_colors.dat", "", "tokens 2,4,last", "Component palette"),
    ("mz", "15:1-50", "MAUVE_external_integrated_O3N2_lines.dat", "", "galaxy table_bibcode "
     "reddening_status Hbeta4861 OIII5007 Halpha6563 NII6584", "Published quartet and dust status"),
    ("mz", "5:35-64", PAIR_SEG, "#0", "image WCS", "Member apertures after shared-cube check"),
    ("mz", "21:47-58", PAIR_FIT + "spatial_binning_maps_further.fits", "LOGMSTAR", "image WCS",
     "Local fallback only, rescale in linear units to regular logged mass"),
    ("mz", "21:50-64", PAIR_GAS, "HALPHA_SFR_CORR", "image WCS", "Sum linear SFR per component"),
    ("mz", "25:7-17", PAIR_FIT + "sfh_maps.fits", "SNR_POSTFIT", "image WCS", "Strict aperture"),
    *(("mz", "5:35-64", PAIR_GAS, line+"_FLUX", "image WCS" if line == "HA6562" else "image",
       "Individual raw sums then one integrated dust correction") for line in LINES[:4]),
    *(("mz", "25:19-34", PAIR_GAS, line+"_FLUX", "image WCS",
       "Strict S/N aperture plus segmentation") for line in LINES[:4]),
]


# Unexpanded resource identities, package versions and hashes live in the P0.1/2 records.
RESOURCES = [
    ("Mass.sh", "274-285", "7000_SFH16", "CONFIG LOGFILE", "Require nonempty files. Select "
     "original 7000 binning and refit maps, weights and CONFIG. No QC generation."),
    ("Mass.py", "980-1019", "CONFIG", "GENERAL.RUN_ID GENERAL.REDSHIFT GENERAL.CONFIG_DIR "
     "GENERAL.LSF_DATA SFH.LMIN SFH.LMAX SFH.NORM_TEMP SFH.TEMPLATE_SET SFH.LIBRARY "
     "SFH.LSF_TEMP PREPARE_SPECTRA.VELSCALE", "Selected weights run only, verify header settings"),
    ("Mass.py", "1194-1218", "BaSTI+Chabrier.dat", "IMF Age MH ML_R VminusR R",
     "Chabrier rows, current directory then script resources and data/IC3392 fallback"),
    ("Mass.py", "1028-1110", "EMILES templates and data/template LSFs",
     "primary template spectrum CRVAL1 CDELT1 NAXIS1, wavelength and width columns",
     "LIGHT normalisation matched to exact SFH grid"),
    ("Mass.py", "1461-1474", "speclite", "bessell-R", "R-band AB integration"),
    ("Mass.py", "672-676", "MAUVE_Inclination.dat", "galaxy angle", "Projection correction"),
    ("SFR+Z.py", "3069-3087", "MAUVE_Inclination.dat", "galaxy angle",
     "Component correction handled downstream when cube inclination is absent"),
    ("SFR+Z.py", "1788-1818", "PyNeb [S II] lookup", "NPZ grid or regenerate", "Density inversion"),
    ("SFR+Z.py", "410-508", "model_grid_compat.py model_grid_diagnostics.py",
     "pyqz NebulaBayes JY22 PyNeb", "Model and atomic data identities in runtime record"),
    ("model_grid_diagnostics.py", "220-245", "Peng2026/photoionization_models/"
     "photoionization_grid_interpolated.fits", "HDU 1 grid_kind log_Z_Zsun log_U "
     "log_R3_OIII5007_Hbeta log_N2_NII6584_Halpha log_S2_SII6717_6731_Halpha",
     "Interpolated rows within the requested ionisation range"),
    ("proxy_EWHa.py", "610-629", "new_redshifts", "identifier z", "Direct ID or mean of both "
     "member redshifts for NGC4567_8; explicit path or working directory then configured roots"),
]
