"""
Non-ISMIP6 published ice-sheet simulations, downloaded directly from their
original public archives and processed here into the same shape as
utilities/data_loader.py's ismip6 dataframes: Year, Cumulative ice sheet mass
change (Gt), Group, Model, Exp, IS (+ a few extra classification columns).
This lets them be toggled on/off alongside ISMIP6 in the interactive
rate-comparison figure (see plot_interactive_rate_comparison's
`extra_sources` parameter).

All three sources were selected via a literature search (The Cryosphere/
Nature/GRL) for papers that (a) simulate future ice-sheet change, (b) also
include a historical/near-term run overlapping (or close to) the IMBIE
period, and (c) have a publicly archived dataset of annual-resolution mass
values -- not just plots in the paper.

Every raw file this module reads is downloaded on demand from its original
archive (NIRD Research Data Archive / Zenodo / Arctic Data Center) and
cached locally in CACHE_DIR, so a second run doesn't re-fetch it -- delete
CACHE_DIR (or the specific file inside it) to force a fresh download.
Nothing here reads from a pre-built/derived CSV: every call to
load_rahlves2025_gis()/load_coulon2024_ais()/load_aschwanden2019_gis()
re-derives the returned dataframe from the cached raw archive files, so the
processing steps below are always what actually produced the data you're
looking at, not a stale snapshot.
"""

import os
import re
import tarfile
import urllib.request

import h5py
import numpy as np
import pandas as pd
import scipy.io
import xarray as xr

CACHE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "external_sources_cache")


def _download(url, cache_name, min_expected_bytes=1):
    """Downloads `url` to CACHE_DIR/cache_name if not already cached, and
    returns the local path. This is the only function in this module that
    talks to the network -- everything else operates on files it returns.

    No checksum verification against the archive's own hashes (both
    archives publish per-file MD5s in their metadata; this only checks the
    download didn't obviously truncate/fail). If a download is interrupted,
    delete the partial file from CACHE_DIR and re-run.
    """
    os.makedirs(CACHE_DIR, exist_ok=True)
    local_path = os.path.join(CACHE_DIR, cache_name)
    if os.path.exists(local_path) and os.path.getsize(local_path) >= min_expected_bytes:
        return local_path
    print(f"external_sources: downloading {cache_name} ...")
    urllib.request.urlretrieve(url, local_path)
    return local_path


# ═════════════════════════════════════════════════════════════════════════
# Rahlves et al. (2025), "Historically consistent mass loss projections of
# the Greenland ice sheet", The Cryosphere 19, 1205,
# https://doi.org/10.5194/tc-19-1205-2025.
#
# CISM with DIVA stress balance and a Budd-type sliding law (tau_b depends on
# effective pressure), basal friction nudged to the observed surface during a
# 5000-yr spin-up. Two initialization branches, kept as two model
# configurations (decision R1, docs/metadata_review/07_Rahlves2025_CISM_GIS.md):
# ERA5-init (one ERA5-forced spin-up; 1960-2014 ERA5/MAR historical run;
# projections forced by ESM anomalies) and ESM-init (one spin-up per ESM;
# absolute ESM/MAR forcing throughout). Projections under SSP1-2.6/2-4.5/5-8.5
# (RCP8.5 for CMIP5 ACCESS1.3) to 2100, at three retreat sensitivities
# (Low/Medium/High = kappa 75th/50th/25th percentiles). Control runs (reference
# climate held from 2015) are left out (decision R2).
#
# Archive: NIRD Research Data Archive, https://doi.org/10.11582/2024.00128
# (767 GB total -- per-run `scalars.nc` files, the same domain-integrated-
# scalar convention ISMIP6 itself uses, following individual per-run
# directories). We don't download the whole archive: Step 1 below fetches
# just its own table-of-contents CSV (a file the archive publishes listing
# every file's name/URL/size) and filters it in code to the small subset
# actually used, so the file selection is visible here rather than baked
# into a hardcoded URL list.
# ═════════════════════════════════════════════════════════════════════════

RAHLVES2025_TOC_URL = (
    "https://data.archive.sigma2.no/dataset/ced83cf0-cf56-4289-8e95-b29a32395516/"
    "download/table_of_contents_10.11582_2024.00128.csv"
)

R_TIER_TO_OCEAN_SENSITIVITY = {"Low": "Low", "Med": "Medium", "High": "High"}
ESM_SCENARIO_MAP = {
    "hist": "Historical", "proj_ctrl": "Control", "proj_rcp85": "RCP8.5",
    "proj_ssp126": "SSP1-2.6", "proj_ssp245": "SSP2-4.5", "proj_ssp585": "SSP5-8.5",
}
ERA5_F_CODE_TO_SCENARIO = {"26": "SSP1-2.6", "45": "SSP2-4.5", "85": "SSP5-8.5"}
# ERA5_init run codes, from the archive's 04 km ensemble README.txt ('GCM model from which forcing is used is
# coded as 'm'': ["ACCESS1.3"]="06" ["CNRM-CM6"]="07" ["UKESM1-CM6"]="08" ["CESM2"]="09" ["CNRM-ESM2"]="10"
# ["MPI-ESM1-2-HR"]="11" ["IPSL-CM6A-LR"]="12" ["NorESM2"]="13" ["CESM2-CMIP6"]="14" ["UKESM1-0-LL-CMIP6"]="15").
# The codes follow Table A1's model order, so 08 and 09 are UKESM1-0-LL-Robin and CESM2-Leo; names here use
# the ESM_init branch's directory names, so both branches name each model the same way.
ERA5_M_CODE_TO_GCM = {
    "06": "ACCESS1.3", "07": "CNRM-CM6", "08": "UKESM1-0-LL-Robin", "09": "CESM2-Leo", "10": "CNRM-ESM2",
    "11": "MPI-ESM1-2-HR", "12": "IPSL-CM6A-LR", "13": "NorESM2", "14": "CESM2-CMIP6", "15": "UKESM1-0-LL-CMIP6",
}
CMIP5_GCMS = {"ACCESS1.3"}  # forced by RCP8.5, though the archive codes rcp85 and ssp585 alike as f85
R_TIER_TO_KAPPA_PERCENTILE = {"Low": "75th", "Med": "50th", "High": "25th"}  # README: med=50, high=25, low=75


def _rahlves2025_select_scalars_urls():
    """
    Step 1 of loading Rahlves et al. (2025): download the archive's own
    table of contents (every file it contains, with a download URL each --
    ~2.5 MB, one row per file across 767 GB of gridded model output) and
    filter it down to just the per-run scalar (domain-integrated) time
    series actually needed here.

    Filter applied, and why:
    - Only `scalars.nc` files (not the gridded 2D fields alongside them).
    - Only the "hist" (historical, ends 2015) and forward-projection runs,
      not the spin-up/relaxation runs that precede "hist" in each pipeline.
    - Only ONE resolution per initialization branch: 04 km for the
      ERA5-initialized branch (which also has 08/16 km resolution-
      sensitivity variants of the *same* runs -- including those too would
      triple-count identical parameter combinations at different grid
      resolutions -- 04 km is the archive's native/finest resolution for
      this branch) and 04 km for the ESM-initialized branch (its only
      resolution in this archive).
    - Excludes three one-off "proj_ctrl_o25"/"_o50"/"_o75" runs (one per
      ocean-sensitivity tier, each at a different ocean-forcing offset) that
      exist ONLY at 04 km, not the paper's regular Control scenario (that's
      the separate, symmetric "..._ctrl_proj" run present at all three
      tiers and both resolutions, and IS kept) -- these three don't fit the
      filename convention _rahlves2025_parse_filename decodes for every
      other run, and being an inconsistent one-per-tier sensitivity check
      rather than a systematic combination, they don't look like part of
      the paper's core analyzed ensemble.

    Returns {filename: download_url} for every file selected.
    """
    toc_path = _download(RAHLVES2025_TOC_URL, "rahlves2025_table_of_contents.csv", min_expected_bytes=10_000)
    toc = pd.read_csv(toc_path, sep="|", engine="python", skipinitialspace=True)
    toc.columns = [c.strip() for c in toc.columns]
    toc["http_url"] = toc["http_url"].str.strip()
    toc["filename"] = toc["filename"].str.strip()

    is_scalars = toc["filename"].str.endswith("scalars.nc")
    is_spinup_relax = toc["filename"].str.contains("spinup|relax", regex=True)
    is_ctrl_offset_outlier = toc["filename"].str.contains("proj_ctrl_o")
    is_era5_04km = toc["filename"].str.contains("ERA5_init/04km/")
    is_esm_04km = toc["filename"].str.contains("ESM_init/")  # only resolution present

    selected = toc[is_scalars & ~is_spinup_relax & ~is_ctrl_offset_outlier & (is_era5_04km | is_esm_04km)]
    # Every file is literally named "scalars.nc" -- the run identity lives
    # entirely in the directory path, so key on the full relative filename
    # (not os.path.basename, which would collapse all 162 to one key).
    return dict(zip(selected["filename"], selected["http_url"]))


def _rahlves2025_download_scalars():
    """Step 2: download (if not already cached) every scalars.nc file
    _rahlves2025_select_scalars_urls() selected -- 162 files, ~18-21 KB
    each, ~3.6 MB total. Returns {filename: local_path}."""
    urls_by_name = _rahlves2025_select_scalars_urls()
    local_paths = {}
    for url in urls_by_name.values():
        # Path components after the dataset root double as a unique, safe
        # local filename (same run can share a bare "scalars.nc" name).
        rel = url.split("Greenland_ice_sheet_projections/")[-1]
        cache_name = "rahlves2025_" + rel.replace("/", "__")
        local_paths[cache_name] = _download(url, cache_name, min_expected_bytes=1000)
    return local_paths


def _rahlves2025_parse_filename(cache_name):
    """Decodes one scalars.nc file's run identity from its path, following
    the archive's own directory-naming convention (see the module-level
    comment above for what each part means)."""
    core = cache_name.replace("rahlves2025_Greenland_ensemble_", "").replace("__scalars.nc", "")
    parts = core.split("__")
    init_group = parts[0]  # "ERA5_init" or "ESM_init"
    if init_group == "ESM_init":
        gcm = parts[1].split("_MAR312_", 1)[1]
        r_tier = re.search(r"_R(low|med|high)", parts[2], re.I).group(1).capitalize()
        runtype = parts[3]
        return {
            "init_group": "ESM", "gcm": gcm, "r_tier": r_tier, "runtype": runtype,
            "scenario": ESM_SCENARIO_MAP[runtype], "is_hist": runtype == "hist",
        }
    else:
        r_tier = re.search(r"_R(low|med|high)", parts[3], re.I).group(1).capitalize()
        runtype = parts[4]
        if runtype == "hist":
            return {"init_group": "ERA5", "gcm": "ERA5", "r_tier": r_tier, "runtype": runtype,
                    "scenario": "Historical", "is_hist": True}
        elif runtype.endswith("ctrl_proj"):
            return {"init_group": "ERA5", "gcm": "ERA5", "r_tier": r_tier, "runtype": runtype,
                    "scenario": "Control", "is_hist": False}
        else:
            m = re.search(r"_m(\d+)_r(\d+)_f(\d+)_o(\d+)", runtype)
            m_code, _, f_code, _ = m.groups()
            gcm = ERA5_M_CODE_TO_GCM[m_code]
            scenario = "RCP8.5" if gcm in CMIP5_GCMS and f_code == "85" else ERA5_F_CODE_TO_SCENARIO[f_code]
            return {"init_group": "ERA5", "gcm": gcm, "r_tier": r_tier,
                    "runtype": runtype, "scenario": scenario, "is_hist": False}


def load_rahlves2025_gis():
    """
    Loads Rahlves et al. (2025)'s Greenland/CISM ensemble as a dataframe
    shaped like ismip6_gis: Year, Cumulative ice sheet mass change (Gt),
    Group, Model, Exp, IS -- plus climate_model/scenario/protocol/
    ocean_sensitivity columns for classification (see
    utilities/external_sources.exp_meta_from_df).

    Step 1-2 (above): download the archive's table of contents, select and
    download the 162 relevant scalars.nc files.
    Step 3: pair each projection run with its matching historical (1961-
    2015) lead-in from the same init-group/R-tier (ESM_init) or init-group/
    GCM/R-tier (ERA5_init), and concatenate them into one continuous
    trajectory -- ISMIP6's own experiments are structured the same way
    (historical + projection concatenated), so this keeps the two directly
    comparable.
    Step 4: read each file's `imass_above_flotation` (ice mass above
    flotation, kg -- the CISM scalar variable ISMIP6 itself reports)
    and convert to Gt.
    """
    local_paths = _rahlves2025_download_scalars()
    meta_by_file = {name: _rahlves2025_parse_filename(name) for name in local_paths}

    hist_by_key = {}
    for name, m in meta_by_file.items():
        if m["is_hist"]:
            key = (m["init_group"], m["r_tier"]) if m["init_group"] == "ERA5" else (m["init_group"], m["gcm"], m["r_tier"])
            hist_by_key[key] = name

    rows = []
    exp_meta_rows = []
    for name, m in meta_by_file.items():
        if m["is_hist"]:
            continue  # merged into each projection below, not its own standalone Exp
        if m["scenario"] == "Control":
            continue  # 1960-1989 reference climate held from 2015, not a projection (decision R2)
        key = (m["init_group"], m["r_tier"]) if m["init_group"] == "ERA5" else (m["init_group"], m["gcm"], m["r_tier"])
        hist_name = hist_by_key.get(key)

        years, mass_gt = [], []
        if hist_name is not None:
            ds_h = xr.open_dataset(local_paths[hist_name])
            years.extend([t.year for t in ds_h.time.values])
            mass_gt.extend((ds_h["imass_above_flotation"].values / 1e12).tolist())
            ds_h.close()

        ds_p = xr.open_dataset(local_paths[name])
        p_years = [t.year for t in ds_p.time.values]
        p_mass = (ds_p["imass_above_flotation"].values / 1e12).tolist()
        ds_p.close()
        if years and p_years and p_years[0] == years[-1]:
            p_years, p_mass = p_years[1:], p_mass[1:]  # avoid a duplicate year at the hist/proj seam
        years.extend(p_years)
        mass_gt.extend(p_mass)

        exp_code = f"{m['init_group']}_{m['r_tier']}_{m['gcm']}_{m['scenario']}".replace(" ", "").replace("/", "-")
        rows.append(pd.DataFrame({
            "Year": years, "Cumulative ice sheet mass change (Gt)": mass_gt,
            "Group": "Rahlves2025", "Model": f"CISM ({m['init_group']}-init)", "Exp": exp_code, "IS": "GIS",
        }))
        exp_meta_rows.append({
            "Exp": exp_code, "climate_model": m["gcm"], "scenario": m["scenario"],
            "protocol": "Not applicable", "ocean_sensitivity": R_TIER_TO_OCEAN_SENSITIVITY[m["r_tier"]],
        })

    df = pd.concat(rows, ignore_index=True)
    exp_meta_df = pd.DataFrame(exp_meta_rows)
    return df.merge(exp_meta_df, on="Exp", how="left")


# ═════════════════════════════════════════════════════════════════════════
# Coulon, Klose, Kittel, Edwards, Turner, Winkelmann & Pattyn (2024),
# "Disentangling the drivers of future Antarctic ice loss with a
# historically calibrated ice-sheet model", The Cryosphere 18, 653,
# https://doi.org/10.5194/tc-18-653-2024.
#
# Kori-ULB (f.ETISh), 100-member Latin-hypercube parameter ensemble,
# historical run 1950-2014 forced by NorESM1-M (CMIP5), Bayesian-calibrated
# against IMBIE regional mass balance (Otosaka et al., 2023), extended
# through SSP585_KEEP_THROUGH_YEAR using each member's own SSP5-8.5
# continuation (2015-3014 in the archive) from the same record. This uses
# the full unweighted 100-member ensemble (every parameter combination
# sampled, not just the Bayesian-calibrated best estimate) -- every mass
# trajectory the archive provides for the historical period, nothing
# pre-selected.
#
# Archive: Coulon et al. (2023), Zenodo, https://doi.org/10.5281/zenodo.8398771
# (confirmed directly from the paper's own "Code and data availability"
# section -- a different, unrelated Kori-ULB Zenodo record surfaced first
# when searching by model name alone, so don't trust a DOI found any other
# way for this dataset).
# ═════════════════════════════════════════════════════════════════════════

# Zenodo's concept DOI (8398771, covers all versions) resolves to a specific
# version record via the API; this is that resolved version's file API base.
COULON2024_FILES_BASE = "https://zenodo.org/api/records/10812218/files"

MELT_PARAM_MAP = {
    1: "Quadratic-local (Antarctic slope)", 2: "PICO", 3: "Plume",
    4: "ISMIP6 Nonlocal quadratic", 5: "ISMIP6 Nonlocal quadratic (slope-dependent)",
}
CLIMATE_MODEL_MAP = {1: "MRI-ESM2-0", 2: "UKESM1-0-LL", 3: "CESM2-WACCM", 4: "IPSL-CM6A-LR"}
GT_PER_M_SLE = 362.5  # Gt per meter of sea-level-equivalent
COULON2024_PROTOCOL_LABEL = "Unweighted 100-member Latin hypercube ensemble (prior)"
SSP585_KEEP_THROUGH_YEAR = 2030  # trim the 2015-3014 continuation here; see _coulon2024_download_ssp585
# dash_app's bundled CSV keeps Year 2101 (the state at the end of 2100: values
# are states at the start of each labelled year):
#   load_coulon2024_ais(keep_through_year=2101).to_csv(
#       "dash_app/data/external_sources_coulon2024_ais.csv.gz", index=False, compression="gzip")


def _coulon2024_download_files():
    """
    Step 1: download the two archive files actually needed (out of ~46 in
    the full record, most of which are gridded 2D fields not used here):
    - HIST_ENSEMBLE_DATA.mat (~470 MB): historical (1950-2014) ensemble,
      including SLC_ensemble (cumulative sea-level contribution per member).
    - LHSensemble.mat (~11 KB): the 100-member Latin-hypercube parameter
      table (documented in the archive's own README.txt), giving each
      member's basal-melt parameterization and CMIP6 forcing GCM.
    Both are MATLAB files -- HIST_ENSEMBLE_DATA.mat is v7.3 (HDF5-backed,
    needs h5py), LHSensemble.mat is an older format (needs scipy.io).
    """
    hist_path = _download(
        f"{COULON2024_FILES_BASE}/HIST_ENSEMBLE_DATA.mat/content",
        "coulon2024_HIST_ENSEMBLE_DATA.mat", min_expected_bytes=100_000_000,
    )
    lhs_path = _download(
        f"{COULON2024_FILES_BASE}/LHSensemble.mat/content",
        "coulon2024_LHSensemble.mat", min_expected_bytes=1000,
    )
    return hist_path, lhs_path


def _coulon2024_download_ssp585():
    """
    Step 4: download SSP585_ENSEMBLE_DATA.mat, the SSP5-8.5 continuation
    (2015-3014) of the same 100-member ensemble, per the archive's own
    README.txt -- used here to extend each member's historical (1950-2014)
    trajectory a bit further into the projection period.

    A partial/byte-range download (fetching only the leading portion of the
    file, since its 1.2 GB is almost entirely the gridded H_ensemble/
    MASK_ensemble/Runoff_ensemble fields this module doesn't use, not the
    tiny SLC_ensemble time series it actually needs) was checked first:
        curl -sI -H "Range: bytes=0-1023" \\
            https://zenodo.org/api/records/10812218/files/SSP585_ENSEMBLE_DATA.mat/content
    returns a plain "200 OK" with the full Content-Length (no
    "Accept-Ranges"/"Content-Range" headers, i.e. a 206 Partial Content
    never comes back) -- Zenodo's file-serving endpoint doesn't support
    HTTP Range requests, so there is no way to fetch only part of this file
    over HTTP. Falling back to a full download, as a result. `time`/
    `SLC_ensemble` are read with h5py in Step 5 below, which only pulls
    those two (small) datasets' bytes out of the local file, not the whole
    thing into memory; anything past SSP585_KEEP_THROUGH_YEAR is discarded
    immediately after that read.
    """
    return _download(
        f"{COULON2024_FILES_BASE}/SSP585_ENSEMBLE_DATA.mat/content",
        "coulon2024_SSP585_ENSEMBLE_DATA.mat", min_expected_bytes=1_000_000_000,
    )


def load_coulon2024_ais(keep_through_year=None):
    """
    Loads Coulon et al. (2024)'s Antarctic/Kori-ULB 100-member ensemble as
    a dataframe shaped like ismip6_ais: Year, Cumulative ice sheet mass
    change (Gt), Group, Model, Exp, IS -- plus climate_model/scenario/
    protocol/basal_melt_param columns for classification.

    Step 1 (above): download HIST_ENSEMBLE_DATA.mat and LHSensemble.mat.
    Step 2: read HIST_ENSEMBLE_DATA.mat's SLC_ensemble (cumulative
    sea-level contribution, m, per member per year, 1950-2014).
    Step 3: read LHSensemble.mat's basal-melt-parameterization (column 7)
    and CMIP6-forcing-GCM (column 9) columns, decoded per the archive's own
    README.txt, to classify each of the 100 members.
    Step 4 (see _coulon2024_download_ssp585): download
    SSP585_ENSEMBLE_DATA.mat and read its own SLC_ensemble too, trimmed to
    SSP585_KEEP_THROUGH_YEAR. Its SLC_ensemble is NOT a continuation of
    HIST_ENSEMBLE_DATA's cumulative integral -- inspecting the raw values
    confirms it resets to 0 at 2015 (it's its own standalone 2015-3014
    simulation, re-zeroed at its own start year, same as HIST_ENSEMBLE_DATA
    is re-zeroed at 1950) -- so each member's SSP5-8.5 segment is shifted by
    that member's own HIST_ENSEMBLE_DATA endpoint (its cumulative SLC as of
    2014) before concatenating, restoring one continuous integral. Skipping
    this shift was tried first and produces an unphysical jump at the
    2014/2015 seam (e.g. member000 goes from -13914 Gt in 2014 to -0 Gt in
    2015), which shows up as wildly inflated 2010-2020 rates (mean ~980
    Gt/yr, max ~15000 Gt/yr) -- clearly wrong for a 100-member ensemble
    whose historical rates individually sit in the tens-to-low-hundreds of
    Gt/yr.
    Step 5: concatenate each member's historical and shifted SSP5-8.5
    SLC_ensemble into one continuous 1950-SSP585_KEEP_THROUGH_YEAR
    trajectory and convert to Gt (1 m SLE = 362.5 Gt; positive SLC = mass
    loss, hence the sign flip) -- the same historical+projection
    concatenation load_rahlves2025_gis() does, so the two stay directly
    comparable. Every member's `scenario` is labelled "SSP5-8.5" (the
    forcing every returned trajectory now runs on after 2014), matching how
    load_rahlves2025_gis() labels its own merged runs by their forward
    scenario rather than "Historical".
    """
    hist_path, lhs_path = _coulon2024_download_files()
    ssp585_path = _coulon2024_download_ssp585()

    with h5py.File(hist_path, "r") as f:
        hist_time = np.array(f["time"]).squeeze()  # (65,) years 1950-2014
        hist_slc = np.array(f["SLC_ensemble"])  # (65, 100) meters SLE, cumulative from 1950
        hist_net = -np.array(f["mbcomp_ensemble"])[:, 12, :].T / (1000 * GT_PER_M_SLE)  # (65, 100) m SLE/yr

    with h5py.File(ssp585_path, "r") as f:
        ssp_time = np.array(f["time"]).squeeze()  # years 2015-3014
        ssp_slc = np.array(f["SLC_ensemble"])  # (n_years, 100) meters SLE, re-zeroed at 2015
    keep_through_year = SSP585_KEEP_THROUGH_YEAR if keep_through_year is None else keep_through_year
    keep = ssp_time <= keep_through_year
    ssp_time, ssp_slc = ssp_time[keep], ssp_slc[keep]

    assert ssp_time[0] == hist_time[-1] + 1, (
        f"expected the SSP5-8.5 file to pick up the year after HIST_ENSEMBLE_DATA "
        f"ends, but HIST ends {hist_time[-1]} and SSP585 starts {ssp_time[0]}"
    )
    # SLC_ensemble values are the state at the START of each year:
    # SLC(t+1) - SLC(t) equals that year's net mass balance (mbcomp_ensemble
    # component 13, "rate of HAF change"; r = 0.9999). Both files start at 0,
    # so the historical file's last value (2014) is the state before 2014's
    # change, and the SSP file's 2015 value (0) the state after it. Re-anchor
    # each member on its 2014 value PLUS its own 2014 change: the 2014 net
    # mass balance, scaled by the member's ratio of SLC step to net mass
    # balance over 2004-2013 (median 1.03). Without it one year of mass
    # change (median 130 Gt) was lost (decision C4,
    # docs/metadata_review/06_Coulon2024_KoriULB_AIS.md).
    steps = np.diff(hist_slc, axis=0)
    ratio = np.median(steps[-10:] / hist_net[-11:-1], axis=0)
    ssp_slc = ssp_slc + hist_slc[-1, :] + hist_net[-1, :] * ratio

    lhs_mat = scipy.io.loadmat(lhs_path)
    lhval = np.array(lhs_mat["LHval"])
    if lhval.shape[0] == 9:
        lhval = lhval.T  # README documents this as 100x9; transpose if MATLAB stored it column-major
    assert lhval.shape == (100, 9), f"unexpected LHSensemble.mat LHval shape {lhval.shape}"
    melt_param_col = lhval[:, 6]  # 7th column (1-indexed)
    climate_model_col = lhval[:, 8]  # 9th column

    time = np.concatenate([hist_time, ssp_time])
    rows = []
    exp_meta_rows = []
    for member in range(100):
        slc = np.concatenate([hist_slc[:, member], ssp_slc[:, member]])
        cum_gt = -slc * 1000 * GT_PER_M_SLE  # m SLE -> mm -> Gt, sign-flipped
        exp_code = f"member{member:03d}"
        rows.append(pd.DataFrame({
            "Year": time.astype(int), "Cumulative ice sheet mass change (Gt)": cum_gt,
            "Group": "Coulon2024", "Model": "Kori-ULB", "Exp": exp_code, "IS": "AIS",
        }))
        exp_meta_rows.append({
            "Exp": exp_code,
            "climate_model": CLIMATE_MODEL_MAP.get(int(round(climate_model_col[member])), "Unknown"),
            "scenario": "SSP5-8.5", "protocol": COULON2024_PROTOCOL_LABEL,
            "basal_melt_param": MELT_PARAM_MAP.get(int(round(melt_param_col[member])), "Unknown"),
        })

    df = pd.concat(rows, ignore_index=True)
    exp_meta_df = pd.DataFrame(exp_meta_rows)
    return df.merge(exp_meta_df, on="Exp", how="left")


# ═════════════════════════════════════════════════════════════════════════
# Aschwanden & Brinkerhoff (2022), "Calibrated Mass Loss Predictions for the
# Greenland Ice Sheet", Geophysical Research Letters 49, e2022GL099058,
# https://doi.org/10.1029/2022GL099058.
#
# What the runs are (checked in docs/metadata_review/08_Aschwanden2019_PISM_GIS.md):
# the "les" file loaded here is the large ensemble of Aschwanden et al. (2019),
# "Contribution of the Greenland Ice Sheet to sea level over the next
# millennium", Science Advances 5, eaav9396 -- REAL PISM runs (hybrid
# SIA+SSA, 1.8 km, temperature-index SMB on a HIRHAM5 climatology shifted by
# a Greenland-mean CMIP5 temperature anomaly), 500 Latin-hypercube members
# per RCP, 2008-3007, republished in this archive zeroed at 2008. The
# archive's metadata: the scalar files are "prepared with the Parallel Ice
# Sheet Model (PISM) ... for both the ensemble using the Prior and the
# Posterior (calibrated) parameter distribution". Aschwanden & Brinkerhoff's
# neural-network emulator (trained on ~1000 surface-speed runs) only
# calibrates the parameters; the posterior "mc" file holds PISM runs of
# posterior samples and is NOT used here (the user chose the uncalibrated
# ensemble). Checked: the file's 16th-84th percentiles reproduce A19 Table 1
# (e.g. 2100: 6-19, 8-23, 14-34 cm vs 5-19, 8-23, 14-33 cm).
#
# Archive: Aschwanden & Brinkerhoff (2022), Arctic Data Center,
# https://doi.org/10.18739/A2KW57K4R -- a plain Apache directory listing
# (https://arcticdata.io/data/10.18739/A2KW57K4R/pism_scalars/), no
# API/DOI-resolution archaeology needed the way Coulon2024's Zenodo record
# or Rahlves2025's NIRD table-of-contents did.
#
# Per-member climate_model (which of 4 CMIP5 GCMs forced that member) comes
# from a SEPARATE, related Arctic Data Center project instead: Aschwanden's
# earlier (2019) "Contribution of the Greenland Ice Sheet to sea-level over
# the next millennium" study, https://arcticdata.io/catalog/view/urn%3Auuid%
# 3Afbca9086-b36a-4526-8289-2aa2622f0e7a -- an NSF-grant-level umbrella
# record (not a dataset with data files itself) whose own "nested" dataset
# doi:10.18739/A2222R58F ("raw scalar time series part 1") contains
# lhs_samples_gcm.csv, a 500-row (id 0-499) Latin Hypercube parameter table
# that includes a numeric GCM column -- and whose ids are the SAME ids used
# as "Experiment" in aschwanden_et_al_2019_les_2008_norm.csv (matching
# filename convention -- "et_al_2019", "les" -- confirms this is the same
# underlying LHS ensemble the calibrated-paper archive reuses). See
# _aschwanden2022_download_lhs_gcm()'s docstring for the GCM-code decoding.
# ═════════════════════════════════════════════════════════════════════════

ASCHWANDEN2022_LES_URL = (
    "https://arcticdata.io/data/10.18739/A2KW57K4R/pism_scalars/"
    "aschwanden_et_al_2019_les_2008_norm.csv.gz"
)
ASCHWANDEN2022_LHS_GCM_URL = "https://cn.dataone.org/cn/v2/resolve/urn:uuid:fe6bf612-5cc3-48de-bc72-231c3a97a91f"
ASCHWANDEN2022_RCP_TO_SCENARIO = {26: "RCP2.6", 45: "RCP4.5", 85: "RCP8.5"}
ASCHWANDEN2022_KEEP_THROUGH_YEAR = 2100  # archive year (end of 2100 = app Year 2101); trims the 2008-3007 file

# The methods PDF for the 2019 millennium study (linked from the arcticdata.io
# catalog page cited above -- https://cn.dataone.org/cn/v2/resolve/urn:uuid:
# e9780902-453b-48bf-8d18-b5ed151b9526) documents the GCM parameter as:
# "We select the four GCMs that extend to year 2300: GISS-E2-H, GISS-E2-R,
# IPSL-CM5A-LR, and MPI-ESM-LR. We select the four GCM projections with
# equal probability" (Table 1 lists the GCM parameter's distribution as
# "uniform (1-4)"). The code-to-name order below is the one the authors' own
# run script uses to pick each member's forcing file: pism/pism-gris,
# stability/lhs_ensemble.py, gcm_dict = {0.0: "GISS-E2-H", 1.0: "GISS-E2-R",
# 2.0: "IPSL-CM5A-LR", 3.0: "MPI-ESM-LR"} (confirmed 2026-11-23).
ASCHWANDEN2022_GCM_CODE_MAP = {0: "GISS-E2-H", 1: "GISS-E2-R", 2: "IPSL-CM5A-LR", 3: "MPI-ESM-LR"}


def _aschwanden2022_download_les():
    """
    Step 1: download the archive's uncalibrated prior ensemble file
    (~56 MB gzipped CSV) -- one row per (Experiment, RCP, Year), zero-
    referenced at 2008 (its own "_norm" filename suffix).

    This is a plain CSV, unlike Coulon2024/Rahlves2025's MATLAB/NetCDF
    files, so no h5py/scipy.io/xarray parsing is needed below -- just
    pandas.
    """
    return _download(ASCHWANDEN2022_LES_URL, "aschwanden2022_les_2008_norm.csv.gz", min_expected_bytes=10_000_000)


def _aschwanden2022_download_lhs_gcm():
    """
    Step 1b: download lhs_samples_gcm.csv (~60 KB) from the separate 2019
    millennium-study archive (see the module-level comment above for the
    full provenance chain) -- one row per LHS ensemble member id (0-499),
    with an 11-parameter Latin Hypercube design including a numeric `GCM`
    column decoded by ASCHWANDEN2022_GCM_CODE_MAP.
    """
    return _download(ASCHWANDEN2022_LHS_GCM_URL, "aschwanden2022_lhs_samples_gcm.csv", min_expected_bytes=10_000)


def load_aschwanden2019_gis():
    """
    Loads Aschwanden et al. (2019)'s Greenland/PISM large ensemble (real
    PISM runs, uncalibrated), as archived with Aschwanden & Brinkerhoff
    (2022), as a dataframe shaped like ismip6_gis: Year, Cumulative ice
    sheet mass change (Gt), Group, Model, Exp, IS -- plus
    climate_model/scenario/protocol columns for classification.

    Step 1 (above): download aschwanden_et_al_2019_les_2008_norm.csv.gz.
    Step 1b (above): download lhs_samples_gcm.csv, the 2019 study's own LHS
    parameter table (the ids in the "Experiment" column are its rows), for
    per-member climate_model classification.
    Step 2: read the `Mass (Gt)` column directly (already the exact
    cumulative-mass-change quantity this module's other loaders have to
    derive via unit conversion) for each (Experiment, RCP) realization,
    trimmed to ASCHWANDEN2022_KEEP_THROUGH_YEAR (the file runs to year
    3007, like Coulon2024's SSP585 continuation, far past anything this
    figure's year-range slider needs).
    Step 3: label each realization's `scenario` from its RCP, its
    `climate_model` from lhs_samples_gcm.csv's GCM column (joined on
    Experiment == id, decoded via ASCHWANDEN2022_GCM_CODE_MAP), and mark
    `protocol` as "Uncalibrated (prior ensemble)" -- distinguishing it from
    the archive's separate calibrated "mc" (posterior) ensemble, PISM runs
    of posterior parameter samples, which this loader does NOT use.

    Time axis (checked 2026-12-03): the archive's `Mass (Gt)` at Year Y is
    the state at the END of year Y. Its producer script (pism/pism-gris,
    latin_hypercube/nc2csv_les.py) labels record k as 2008 + k, and PISM
    writes each scalar record at the end of its reporting interval, never at
    the run's start time; the data agree (Mass[k] - Mass[k-1] correlates
    r = 0.995 with that row's own SMB + D, 0.69 at a one-year offset). So on
    the app's 1-January axis Year = Y + 1: the zero ("2008", the end of 2008)
    is Year 2009, and the archive's 2100 is Year 2101 (the end of 2100).

    Zero-referenced at the end of 2008 rather than at a common absolute
    ice-sheet mass -- like every other source in this module, only rate
    differences over a selected year window are ever computed from this, so
    the absolute reference year doesn't matter, but it does mean a rate
    window starting before 2009 will have no Aschwanden2019 points.
    """
    les_path = _aschwanden2022_download_les()
    df = pd.read_csv(les_path)
    df = df[df["Year"] <= ASCHWANDEN2022_KEEP_THROUGH_YEAR].copy()

    lhs_gcm_path = _aschwanden2022_download_lhs_gcm()
    lhs_gcm = pd.read_csv(lhs_gcm_path, index_col=0)  # index = LHS ensemble member id, matches "Experiment" below
    gcm_by_id = lhs_gcm["GCM"].round().astype(int).map(ASCHWANDEN2022_GCM_CODE_MAP)

    rcp = df["RCP"].astype(int)
    exp = df["Experiment"].astype(int)
    df["Exp"] = [f"les{e:03d}_rcp{r}" for e, r in zip(exp, rcp)]
    # The app's 1-January axis (2026-12-03): the archive's Year Y is the state
    # at the END of Y (see this function's docstring), so Year = Y + 1.
    df["Year"] = df["Year"].astype(int) + 1
    df["Cumulative ice sheet mass change (Gt)"] = df["Mass (Gt)"]
    # "Aschwanden2019", not "...2022" -- matches the archive's own dataset
    # naming ("aschwanden_et_al_2019_les_2008_norm.csv"), which is what's
    # shown to users (checkboxes, legend, hover text); the paper itself
    # (Aschwanden & Brinkerhoff) was published in 2022, unchanged above.
    df["Group"] = "Aschwanden2019"
    df["Model"] = "PISM"
    df["IS"] = "GIS"
    df["climate_model"] = exp.map(gcm_by_id).fillna("Unknown")
    df["scenario"] = rcp.map(ASCHWANDEN2022_RCP_TO_SCENARIO)
    df["protocol"] = "Uncalibrated (prior ensemble)"

    return df[[
        "Year", "Cumulative ice sheet mass change (Gt)", "Group", "Model", "Exp", "IS",
        "climate_model", "scenario", "protocol",
    ]]


# ═════════════════════════════════════════════════════════════════════════
# Goelzer, Berends, Boberg, Durand, Edwards, Fettweis, Gillet-Chaulet,
# Glaude, Huybrechts, Le clec'h, Mottram, Noël, Olesen, Rahlves, Rohmer, van
# den Broeke & van de Wal (2025), "Extending the range and reach of
# physically-based Greenland ice sheet sea-level projections", The
# Cryosphere 19, 6887, https://doi.org/10.5194/tc-19-6887-2025 (PROTECT
# project). An ISMIP6-protocol-extending, multi-model GrIS ensemble: 4 ice
# sheet models (one per group below) x up to 14 CMIP6/CMIP5 GCMs x up to 3
# regional climate models x 3 SSP/RCP scenarios x 5 ocean-retreat
# percentiles x (for NORCE specifically) several CISM grid
# resolutions/tuning variants, 1472 simulations total in the full archive.
#
# Archive: NIRD Research Data Archive, https://doi.org/10.11582/2025.lf9m2wd0
# ("Greenland ice sheet projections for EU-project PROTECT", Heiko
# Goelzer/NORCE) -- 74.3 MB across 4 per-group tarballs (IGE.tgz, IMAU.tgz,
# NORCE.tgz, VUB.tgz), found via the paper's own Data Availability
# statement. The archive's README (bundled in each tarball's info_p11/,
# also fetched directly during development) states the processing is
# "largely identical to the ISMIP6 GrIS projections" -- confirmed directly:
# files are named scalars_mm_GIS_<group>_<model>_<exp>.nc with the same
# variables (ivaf, rhoi, sle, ...) load_ismip6_gis() already reads for the main
# ISMIP6 ensemble, and each model directory includes matching historical/
# and ctrl-proj/ runs, the same pieces ismip6_gis_to_csv() combines.
#
# Scope and processing choices below were confirmed with the user (2026-08-02)
# rather than assumed:
# - Main 2015-2100 ensemble ONLY -- excludes the archive's ~2300-extension
#   variants (scenario suffixes -r2300/-o2300/-x2300/-e2200: repeated-
#   forcing, overshoot, and other idealized post-2100 continuations), which
#   would otherwise roughly triple the row count and mix incompatible time
#   horizons into one "rate over a selected window" comparison.
# - Every archive "model" directory is its own model configuration (the
#   paper's Table B1 "Model" column: ElmerIce2/3, IMAUICE1-8, the NORCE
#   CISM variants, GISMHOMv1/GISMSIAv1), which differ in sliding law,
#   resolution, stress balance, spin-up forcing or retreat sensitivity.
#   Group="Goelzer2025-<lab>", Model=<configuration>, Exp=<gcm>_<scenario>_
#   <rcm>_<percentile>; each configuration's metadata is in
#   dash_app/metadata/Goelzer2025_models.csv (metadata review 3, 2026-11-23).
# - Raw values used -- NOT the ctrl-proj-subtracted correction
#   ismip6_gis_to_csv() applies to the main ISMIP6 ensemble (per Goelzer's
#   own stated preference for how ISMIP6 numbers specifically should be
#   communicated); despite this archive including matching ctrl-proj files
#   per model, the user asked for the exp files' own values as reported.
# ═════════════════════════════════════════════════════════════════════════

GOELZER2025_DATASET_UUID = "19bb9a66-19b6-4029-8979-3e1fc9442f6a"
GOELZER2025_BASE_URL = f"https://data.archive.sigma2.no/dataset/{GOELZER2025_DATASET_UUID}/download/p11"
GOELZER2025_LABS = ["IGE", "IMAU", "NORCE", "VUB"]

# Group -> ice sheet model, per the paper's Sect. 2 (Table 1): IGE runs
# Elmer/Ice, IMAU runs IMAU-ICE, NORCE runs CISM (at many resolutions/tuning
# variants -- see module comment above), VUB runs GISM. Naming matches the
# `ice_model` strings ism_meta already uses elsewhere in this project (e.g.
# VUB's ISMIP6-GIS entry also reports ice_model "GISM").
GOELZER2025_LAB_ICE_MODEL = {"IGE": "Elmer/Ice", "IMAU": "IMAU-ICE", "NORCE": "CISM", "VUB": "GISM"}  # code base per lab

# An experiment directory name is <gcm>_<scenario>_<rcm>_<percentile> (4
# underscore-separated tokens; GCM/RCM names themselves may contain hyphens
# but never underscores, e.g. "UKESM1-0-LL-Robin", "MARv3.12" -- confirmed
# by enumerating every experiment directory name across all 4 archives
# during development: 311 of 313 non historical/ctrl-proj directories split
# into exactly 4 "_"-separated tokens; the other 2 ("ctrl", "ctrl-proj-x2300")
# are one-off control variants already excluded by the historical/ctrl-proj
# skip below). Only these 5 bare scenario tokens are the main 2015-2100
# ensemble; anything else (rcp85-r2300, ssp585-o2300, ssp585-x2300,
# ssp585-e2200, ...) is a post-2100-extension variant excluded per the
# scope decision above.
GOELZER2025_MAIN_SCENARIOS = {"rcp26", "rcp85", "ssp126", "ssp245", "ssp585"}
GOELZER2025_SCENARIO_LABEL = {
    "rcp26": "RCP2.6", "rcp85": "RCP8.5",
    "ssp126": "SSP1-2.6", "ssp245": "SSP2-4.5", "ssp585": "SSP5-8.5",
}

# Every historical run's LAST entry and every projection run's FIRST entry
# represents "end of 2014" / "end of 2015" respectively, per the archive's
# own README ("The first entry for the projections corresponds to the end
# of the year 2015") -- confirmed to hold for every one of the 59 historical
# and 1472 projection files in the archive by decoding each file's own
# `time` units (despite the README's warning that those units aren't
# reliable for exact calendar dates, they're consistently off by the same
# ~5 days for every file -- a noleap-calendar artifact, not meaningful
# per-file variation). So Year is assigned by counting annual steps from
# these two fixed anchors and each file's own array length, exactly like
# data_loader.py's own ISMIP6 loader does for historical runs of varying
# length ("Historical simulations start at different years since
# initialization was left up to the modelers") -- NOT from the file's own
# time values, which the README explicitly says not to trust.
#
# Year follows the app's time axis (user decision 2026-12-03): a value at
# Year t is the state on 1 January of t, as for IMBIE. "End of 2014" is
# therefore Year 2015 and "end of 2015" is Year 2016; the 86-entry projections
# end at Year 2101 (end of 2100). Before 2026-12-03 these were labelled one
# year earlier (2014 / 2015), which put every run a year ahead of IMBIE.
GOELZER2025_HIST_LAST_YEAR = 2015
GOELZER2025_PROJ_FIRST_YEAR = 2016
GOELZER2025_LAST_YEAR = 2101  # end of 2100; nothing later is kept

# NORCE ran some experiments at several CISM grid resolutions (2-16 km).
# Each resolution is its own configuration (decision G2 of metadata review
# 3, 2026-11-23), so every resolution's runs are kept.


def _goelzer2025_download_labs():
    """Downloads (if not cached) the 4 per-group tarballs (~74 MB total)
    and extracts each into CACHE_DIR/goelzer2025_p11/ -- extraction is
    skipped for a group whose directory already exists, so a second run
    doesn't re-extract. Returns the extraction root."""
    extract_dir = os.path.join(CACHE_DIR, "goelzer2025_p11")
    os.makedirs(extract_dir, exist_ok=True)
    for lab in GOELZER2025_LABS:
        if os.path.isdir(os.path.join(extract_dir, lab)):
            continue
        tar_path = _download(f"{GOELZER2025_BASE_URL}/{lab}.tgz", f"goelzer2025_{lab}.tgz", min_expected_bytes=1000)
        with tarfile.open(tar_path) as tf:
            tf.extractall(extract_dir)
    return extract_dir


def _goelzer2025_read_mass_af_gt(nc_path, first_year):
    """Reads one scalars_mm_GIS_*.nc file's ice mass ABOVE FLOTATION, as
    `ivaf` (m3) x the file's own `rhoi` (kg/m3), in Gt -- the same quantity
    load_ismip6_gis() uses. (Grounded mass, `limgr`, was used before
    2026-10-09; it also counts ice below flotation, which doesn't change sea
    level.) Year is assigned as `first_year + arange(len(...))` -- see
    GOELZER2025_HIST_LAST_YEAR/GOELZER2025_PROJ_FIRST_YEAR's docstring above
    for why this ignores the file's own (unreliable) time metadata."""
    ds = xr.open_dataset(nc_path)
    mass_gt = ds["ivaf"].values * float(ds["rhoi"].values) / 1e12
    ds.close()
    years = first_year + np.arange(len(mass_gt))
    return years, mass_gt


def load_goelzer2025_gis():
    """
    Loads Goelzer et al. (2025)'s Greenland PROTECT ensemble (main
    2015-2100 scenarios only, per the scope decision in this module's
    Goelzer2025 header comment) as a dataframe shaped like ismip6_gis:
    Year, Cumulative ice sheet mass change (Gt), Group, Model, Exp, IS --
    plus climate_model/scenario/protocol/retreat_percentile columns for
    classification.

    Step 1 (_goelzer2025_download_labs): download and extract the 4
    per-group tarballs.
    Step 2: for each group's each archive "model" directory (a resolution/
    tuning variant for NORCE, the model itself for the other 3 groups),
    read its historical/ run once (reused across every experiment under
    that variant) and, for each experiment directory matching
    <gcm>_<scenario>_<rcm>_<percentile> with scenario in
    GOELZER2025_MAIN_SCENARIOS, read its own scalars file and concatenate
    historical + projection into one continuous trajectory (historical
    back from Year 2015, projection 2016-2101 on the app's 1-January axis)
    -- the same historical+projection concatenation load_rahlves2025_gis()
    does, with no overlap/seam adjustment needed here (historical ends at
    end of 2014 = Year 2015, projection starts at end of 2015 = Year 2016,
    see GOELZER2025_HIST_LAST_YEAR above).
    Step 3: label each run Group="Goelzer2025-<lab>", Model=the archive
    configuration directory (Table B1's model name), Exp=<gcm>_<scenario>_
    <rcm>_<percentile>, with climate_model=GCM, scenario=the mapped scenario
    label, regional_climate_model=RCM, and retreat_percentile=the archive's
    own p05-p95 token.
    """
    extract_dir = _goelzer2025_download_labs()

    rows = []
    for lab in GOELZER2025_LABS:
        lab_dir = os.path.join(extract_dir, lab)
        for variant in sorted(os.listdir(lab_dir)):
            variant_dir = os.path.join(lab_dir, variant)
            if not os.path.isdir(variant_dir):
                continue

            hist_nc = os.path.join(variant_dir, "historical", f"scalars_mm_GIS_{lab}_{variant}_historical.nc")
            if os.path.exists(hist_nc):
                hist_len = len(xr.open_dataset(hist_nc)["time"])
                hist_years, hist_gt = _goelzer2025_read_mass_af_gt(
                    hist_nc, first_year=GOELZER2025_HIST_LAST_YEAR - hist_len + 1,
                )
            else:
                hist_years, hist_gt = np.array([], dtype=int), np.array([])

            for exp_dir_name in sorted(os.listdir(variant_dir)):
                if exp_dir_name == "historical" or exp_dir_name.startswith("ctrl"):
                    continue
                parts = exp_dir_name.split("_")
                if len(parts) != 4:
                    continue  # not a <gcm>_<scenario>_<rcm>_<percentile> experiment dir
                gcm, scenario, rcm, percentile = parts
                if scenario not in GOELZER2025_MAIN_SCENARIOS:
                    continue  # excludes -r2300/-o2300/-x2300/-e2200 extension variants

                proj_nc = os.path.join(
                    variant_dir, exp_dir_name, f"scalars_mm_GIS_{lab}_{variant}_{exp_dir_name}.nc",
                )
                if not os.path.exists(proj_nc):
                    continue
                proj_years, proj_gt = _goelzer2025_read_mass_af_gt(proj_nc, first_year=GOELZER2025_PROJ_FIRST_YEAR)
                keep = proj_years <= GOELZER2025_LAST_YEAR
                proj_years, proj_gt = proj_years[keep], proj_gt[keep]

                years = np.concatenate([hist_years, proj_years])
                mass_gt = np.concatenate([hist_gt, proj_gt])

                rows.append(pd.DataFrame({
                    "Year": years.astype(int), "Cumulative ice sheet mass change (Gt)": mass_gt,
                    "Group": f"Goelzer2025-{lab}", "Model": variant,
                    "Exp": exp_dir_name, "IS": "GIS",
                    "climate_model": gcm, "scenario": GOELZER2025_SCENARIO_LABEL[scenario],
                    "protocol": "PROTECT (ISMIP6-extended)", "regional_climate_model": rcm,
                    "retreat_percentile": percentile,
                }))

    return pd.concat(rows, ignore_index=True)


# ═════════════════════════════════════════════════════════════════════════
# Edwards, Nowicki, Marzeion, Hock, Goelzer, Seroussi, Jourdain, Slater,
# Turner, Smith, McKenna, Simon, Abe-Ouchi, Gregory, Larour, Lipscomb,
# Payne, Shepherd et al. (2021), "Projected land ice contributions to
# twenty-first-century sea level rise", Nature 593, 74-82,
# https://doi.org/10.1038/s41586-021-03302-y.
#
# Not a set of discrete labeled ice-sheet-model runs like every other source
# in this module -- `emulandice`, the paper's own Gaussian-process emulator
# (calibrated against the same ISMIP6/GlacierMIP ensembles this project
# already uses), produces a full Monte Carlo POSTERIOR SAMPLE per SSP
# scenario (500 draws/scenario/year). Per explicit user decision
# (2026-09-29): use BOTH ice sheets (AIS and GIS, i.e. the paper's Antarctic
# and Greenland totals), ALL 6 published scenarios, and draw genuine PDFs
# from these samples (not a distribution fitted to published quantiles).
# Each of the 500 x 6 = 3000 samples per ice sheet is treated as its own
# synthetic Exp, exactly the trick load_coulon2024_ais()/
# load_aschwanden2019_gis() already use for their own large ensembles --
# this reuses 100% of the existing merge/row_weight/KDE/checklist pipeline,
# including the pre-existing "Group by climate scenario" dropdown to split
# by SSP, with no new rendering code needed.
#
# Archive: the paper's own Nature Supplementary Information (a small zip,
# static-content.springer.com/esm/art%3A10.1038%2Fs41586-021-03302-y/
# MediaObjects/41586_2021_3302_MOESM1_ESM.zip) only bundles 2100-snapshot
# summaries -- but its own Supplementary_Information.docx states "Full time
# series files (2016-2100) and Monte Carlo samples ... are available in
# results directory of https://github.com/tamsinedwards/emulandice", which
# is what's used here: results/proj_MAIN_TIMESERIES/projections_FAIR_
# SSP*.csv, one file per scenario, columns ice_source/region/year/sample/
# GSAT/melt/collapse/SLE (confirmed directly by inspecting the raw files).
# "MAIN" (not the archive's alternate "S11_RISK", a risk-averse-Antarctica
# sensitivity variant) is the paper's headline/default result -- the same
# choice every other source in this module makes (use the paper's primary
# result, not a named sensitivity test). The risk-averse Antarctic variant
# (results/proj_S11_RISK_TIMESERIES/, same file layout) is also available via
# load_edwards2021_ais(variant="S11_RISK"), added at the user's request
# (2026-10-08) so the app can show it beside MAIN.
#
# dash_app's bundled CSV derivation note (there is no checked-in script for
# this -- regenerate via the one-liners below if EDWARDS2021_KEEP_THROUGH_YEAR
# or the n_samples choice ever changes; the collapse columns live in
# dash_app/metadata/Edwards2021_experiments.csv instead):
#   from utilities.external_sources import load_edwards2021_ais, load_edwards2021_gis
#   load_edwards2021_ais(keep_through_year=2100).drop(columns=["collapse_regions", "ice_shelf_collapse"]).to_csv(
#       "dash_app/data/external_sources_edwards2021_ais.csv.gz", index=False, compression="gzip")
#   load_edwards2021_gis(keep_through_year=2100).drop(columns=["collapse_regions", "ice_shelf_collapse"]).to_csv(
#       "dash_app/data/external_sources_edwards2021_gis.csv.gz", index=False, compression="gzip")
#   load_edwards2021_ais(keep_through_year=2100, variant="S11_RISK").drop(columns=["collapse_regions", "ice_shelf_collapse"]).to_csv(
#       "dash_app/data/external_sources_edwards2021_ais_risk.csv.gz", index=False, compression="gzip")
# On the `ui-redesign` branch the app bundles ALL 500 samples/scenario through
# 2100: its figures send only one grouping per response and cap drawn dots per
# study (dash_app/figures.py MAX_DRAWN_PER_STUDY), so the full sample no longer
# blows up the response the way it did on main (see _load_edwards2021()'s
# docstring), and n_samples=50 visibly distorted per-scenario 2100 medians
# (up to 45% off the paper's own table vs. <=16% with all samples). The
# `main` branch's app still uses n_samples=50, keep_through_year=2025.
# ═════════════════════════════════════════════════════════════════════════

EDWARDS2021_RESULTS_BASE = "https://raw.githubusercontent.com/tamsinedwards/emulandice/master/results/"
# variant -> protocol label. MAIN is the paper's headline result; S11_RISK is
# its risk-averse Antarctic sensitivity test (Extended Data / Methods).
EDWARDS2021_VARIANTS = {
    "MAIN": "Main projections (Gaussian process emulator)",
    "S11_RISK": "Risk-averse Antarctic projections (Gaussian process emulator)",
}
# scenario_key (matches the raw filename's suffix) -> display label (paper's
# own SSP naming, Fig. 3/Table 1).
EDWARDS2021_SCENARIO_FILES = {
    "SSP119": "SSP1-1.9", "SSP126": "SSP1-2.6", "SSP245": "SSP2-4.5",
    "SSP370": "SSP3-7.0", "SSP585": "SSP5-8.5", "SSPNDC": "NDC (current pledges)",
}
# The raw files run 2016-2100; the app's year-range slider currently only
# ever goes up to 2023 (IMBIE3's last full year), so keeping a small buffer
# past that instead of the full 85-year run keeps the derived data a small
# fraction of the ~45 MB/scenario raw download. Bump this if the slider's
# max year is ever extended.
EDWARDS2021_KEEP_THROUGH_YEAR = 2025
EDWARDS2021_CLIMATE_MODEL_LABEL = "FAIR-forced GSAT (no discrete GCM)"
EDWARDS2021_REGION_NAMES = {"WAIS": "West Antarctica", "EAIS": "East Antarctica", "PEN": "Antarctic Peninsula"}


def _edwards2021_download_scenario(scenario_key, variant="MAIN"):
    """Downloads results/proj_<variant>_TIMESERIES/projections_FAIR_<scenario_key>.csv
    (~45 MB) -- one row per (ice_source, region, year, sample), 500 samples/
    year, 2016-2100."""
    url = f"{EDWARDS2021_RESULTS_BASE}proj_{variant}_TIMESERIES/projections_FAIR_{scenario_key}.csv"
    # MAIN keeps its original cache name so existing caches stay valid.
    prefix = "edwards2021" if variant == "MAIN" else f"edwards2021_{variant}"
    return _download(url, f"{prefix}_projections_FAIR_{scenario_key}.csv", min_expected_bytes=10_000_000)


EDWARDS2021_ZERO_YEAR = 2015  # the raw files' implied zero row (before the GrIS +1 shift)


def _load_edwards2021(ice_source, n_samples=None, keep_through_year=None, variant="MAIN"):
    """Loads Edwards et al. (2021)'s full Monte Carlo sample set for the
    given ice_source ("AIS" or "GrIS") across all 6 scenarios, as a
    dataframe shaped like ismip6_ais/ismip6_gis: Year, Cumulative ice sheet
    mass change (Gt), Group, Model, Exp, IS -- plus climate_model/scenario/
    protocol columns for classification (see this section's module comment
    for the full provenance/scope).

    AIS's total isn't a precomputed column in the raw file (unlike GrIS's
    own "ALL" region row) -- summed here per (year, sample) from the WAIS +
    EAIS + PEN region rows, the same 3 regions the paper's own Extended
    Data Table 3 sums to report its Antarctic total.

    SLE is CUMULATIVE, in cm, relative to the raw files' (absent) 2015 row;
    the first row, 2016, is already one year of change -- the archive's own
    summary_FAIR_*.csv gives a nonzero 2016 spread, e.g. GrIS median
    0.032 cm. emulandice inherits each ice sheet's year labels from the
    ISMIP6 archive it was trained on, and the two differ (checked
    2026-12-03 against the training table, 20201106_SLE_SIMULATIONS.csv,
    from github.com/tamsinedwards/emulandice):
    - AIS: the training value for year Y is the ComputedScalarsPaper value
      at time Y.0, the state on 1 January of Y -- already the app's axis. The
      zero ("2015") is 1 January 2015.
    - GrIS: the training value for year Y is the v7_CMIP5_pub scalars_mm_cr
      entry k = Y - 2015, re-zeroed at entry 0 (all 135 training rows match
      to 5e-5 cm), and entry 0 is the end of 2015. So year Y is the state at
      the end of Y: Year = Y + 1 on the app's 1-January axis, the zero is
      Year 2016 and raw 2100 is Year 2101.
    Each sample's zero is written as its own row (Year 2015 for AIS, 2016 for
    GrIS), the state the emulated change is measured from. Converted to Gt via
    the same expression load_coulon2024_ais() uses (there: m SLE; here: cm
    SLE, so an extra /100 first), sign-flipped since rising SLE = ice loss
    = negative Gt. The absolute baseline doesn't matter -- like every other
    source in this module, only rate differences over a selected year
    window are ever computed from this (see load_aschwanden2019_gis()'s
    docstring).

    `n_samples`: if given, keep only this many of the 500 samples per
    scenario (evenly spaced across sample ids 1-500, via np.linspace, so
    the subset is deterministic/reproducible rather than randomly seeded)
    instead of all 500. Each of the 500 x 6 scenarios = 3000 samples
    becomes its own synthetic Exp (see load_coulon2024_ais()'s docstring
    for why -- the same trick every large-ensemble source in this module
    uses); 3000 Exps/ice-sheet caused a real production OOM crash on
    Render (2026-09-30) the first time this shipped at full sample count.

    The actual culprit, confirmed directly with `plotly.utils.
    PlotlyJSONEncoder` (the same encoder Dash uses for its real HTTP
    response -- a naive `json.dumps(..., default=str)` UNDER-reports this
    badly: numpy silently truncates str() of arrays over ~1000 elements,
    so it looked deceptively small during the first round of measurement)
    isn't raw memory so much as response PAYLOAD SIZE: every "Group by ..."
    dimension is pre-built into EVERY response for client-side toggling
    (see plot_interactive_rate_comparison's docstring), and Edwards2021 has
    almost no metadata diversity of its own (one ice_model, one
    sliding_law, one initialization, one climate_model value across ALL
    scenarios) -- so unlike Aschwanden2019/Goelzer2025 (whose points spread
    across many GCM/RCP categories), nearly all of Edwards2021's points
    pile into ONE undivided category per dimension, 4-5 times over. At the
    full 3000 Exps/ice-sheet this measured 67 MB for one response with
    both Edwards checkboxes on (vs. 2.8 MB with none checked) -- at
    n_samples=50 (300 Exps/ice-sheet) it's 9.4 MB, in the same ballpark as
    Aschwanden2019's own ~13 MB contribution alone, while checking ALL SIX
    sources at once (a realistic worst case) only grows from ~22 MB
    (pre-Edwards) to ~28 MB. n_samples=50 is what dash_app's bundled CSV
    derivation actually uses -- see the derivation note in this module's
    Edwards2021 header comment. A KDE's shape and quantiles stay
    reasonably stable at n_samples=50 vs. the full 500 (spot-checked
    directly: 2023 SSP5-8.5 median/[5,95] percentiles shift by less than
    ~25%, well within what 50-vs-500-sample estimation noise alone would
    produce). The notebook's own load_edwards2021_ais()/_gis() calls still
    default to every sample, since it runs locally without Render's memory
    ceiling and the user explicitly asked for true, full-sample PDFs.

    `keep_through_year`: overrides EDWARDS2021_KEEP_THROUGH_YEAR (2025,
    sized for the app's own "Years:" slider, which never exceeds 2023) --
    pass e.g. 2100 for a full-century projection plot, the raw files'
    own natural end year.
    """
    keep_through_year = EDWARDS2021_KEEP_THROUGH_YEAR if keep_through_year is None else keep_through_year
    rows = []
    exp_meta_rows = []
    for scenario_key, scenario_label in EDWARDS2021_SCENARIO_FILES.items():
        path = _edwards2021_download_scenario(scenario_key, variant)
        raw = pd.read_csv(path)
        raw = raw[raw["year"] <= keep_through_year]
        if n_samples is not None:
            keep_samples = set(np.linspace(1, 500, n_samples, dtype=int))
            raw = raw[raw["sample"].isin(keep_samples)]

        if ice_source == "GrIS":
            sub = raw[(raw["ice_source"] == "GrIS") & (raw["region"] == "ALL")][["year", "sample", "SLE"]]
        else:
            sub = (
                raw[(raw["ice_source"] == "AIS") & (raw["region"].isin(["WAIS", "EAIS", "PEN"]))]
                .groupby(["year", "sample"], as_index=False)["SLE"].sum()
            )

        # The app's 1-January axis: GrIS year Y is the end of Y (see docstring).
        offset = 1 if ice_source == "GrIS" else 0
        zero = pd.DataFrame({"year": EDWARDS2021_ZERO_YEAR, "sample": np.sort(sub["sample"].unique()), "SLE": 0.0})
        sub = pd.concat([zero, sub[["year", "sample", "SLE"]]], ignore_index=True).sort_values(
            ["sample", "year"], kind="stable")
        exp = scenario_key + "_s" + sub["sample"].astype(int).astype(str).str.zfill(3)
        sle_m = sub["SLE"].to_numpy() / 100  # cm -> m
        cum_gt = -sle_m * 1000 * GT_PER_M_SLE  # m SLE -> mm -> Gt, sign-flipped

        rows.append(pd.DataFrame({
            "Year": sub["year"].astype(int) + offset, "Cumulative ice sheet mass change (Gt)": cum_gt,
            "Group": "Edwards2021", "Model": "emulandice",
            "Exp": exp, "IS": "AIS" if ice_source == "AIS" else "GIS",
        }))
        meta = pd.DataFrame({
            "Exp": exp.unique(),
            "climate_model": EDWARDS2021_CLIMATE_MODEL_LABEL,
            "scenario": scenario_label, "protocol": EDWARDS2021_VARIANTS[variant],
        })
        # Antarctic ice-shelf collapse: emulandice's per-sample, per-region
        # `collapse` switch (0/1, constant in time; NA for Greenland). A sample
        # with it on in any region emulates ISMIP6's imposed-collapse runs
        # (exp11/exp12), so the app leaves it out of the bias analysis like
        # them (audit item XE2, user decision 2026-12-03). Written into
        # dash_app/metadata/Edwards2021_experiments.csv as "Ice shelf
        # collapse" (Yes/No) and "Collapse regions".
        if ice_source == "AIS":
            sw = raw[(raw["ice_source"] == "AIS") & raw["region"].isin(["WAIS", "EAIS", "PEN"])]
            on = sw[sw["collapse"] == 1].groupby("sample")["region"].agg(
                lambda r: ", ".join(EDWARDS2021_REGION_NAMES[x] for x in ["WAIS", "EAIS", "PEN"] if x in set(r)))
            regions = (scenario_key + "_s" + on.index.astype(int).astype(str).str.zfill(3)).to_series(index=on.index)
            on_by_exp = dict(zip(regions, on))
            meta["collapse_regions"] = meta["Exp"].map(on_by_exp).fillna("None")
            meta["ice_shelf_collapse"] = np.where(meta["collapse_regions"] != "None", "Yes", "No")
        else:
            meta["collapse_regions"] = "Not applicable (Greenland)"
            meta["ice_shelf_collapse"] = "No"
        exp_meta_rows.append(meta)

    df = pd.concat(rows, ignore_index=True)
    exp_meta_df = pd.concat(exp_meta_rows, ignore_index=True)
    return df.merge(exp_meta_df, on="Exp", how="left")


def load_edwards2021_ais(n_samples=None, keep_through_year=None, variant="MAIN"):
    """Loads Edwards et al. (2021)'s Antarctic full-sample projections (500
    Monte Carlo samples/scenario by default, or `n_samples` evenly-spaced
    of them -- see _load_edwards2021()'s docstring for why dash_app's own
    derivation script passes a smaller n_samples) x 6 SSP scenarios, through
    `keep_through_year` (default 2025; pass 2100 for the full projection).
    `variant`: "MAIN" (the paper's headline result) or "S11_RISK" (its
    risk-averse Antarctic sensitivity test)."""
    return _load_edwards2021("AIS", n_samples=n_samples, keep_through_year=keep_through_year, variant=variant)


def load_edwards2021_gis(n_samples=None, keep_through_year=None):
    """Loads Edwards et al. (2021)'s Greenland full-sample projections (500
    Monte Carlo samples/scenario by default, or `n_samples` evenly-spaced
    of them -- see _load_edwards2021()'s docstring for why dash_app's own
    derivation script passes a smaller n_samples) x 6 SSP scenarios, through
    `keep_through_year` (default 2025; pass 2100 for the full projection)."""
    return _load_edwards2021("GrIS", n_samples=n_samples, keep_through_year=keep_through_year)


# ═════════════════════════════════════════════════════════════════════════
# DeConto & Pollard (2016), "Contribution of Antarctica to past and future
# sea-level rise", Nature 531, 591-597, https://doi.org/10.1038/nature17145
# (PSU3D-ICE with hydrofracturing and ice-cliff failure, i.e. MICI).
#
# The paper's own archive doesn't include its run time series; the Edwards
# et al. (2019) Code Ocean capsule (0349088) has only per-run snapshots
# (1992-2017 and 2100). The time series used here are Data Set S1 of Kopp
# et al. (2017), "Evolving understanding of Antarctic ice-sheet physics and
# ambiguity in probabilistic sea-level projections", Earth's Future 5,
# 1217-1233, https://doi.org/10.1002/2017EF000663 (DeConto and Pollard are
# co-authors): file eft2271-sup-0002-2017ef000663-ds01.tsv, downloaded by
# hand from the article's Supporting Information (Wiley refuses scripted
# downloads), licensed CC BY-NC-ND 4.0 with the article.
#
# Layout: one row per (ensemble member, ice sheet AIS/WAIS/EAIS, scenario),
# columns OCFAQ (sic; OCFAC), CREVLIQ, VCLIF, Pliocene/LIG sea level (m),
# then contribution to GMSL in mm at 2000, 2010, ..., 2300, zeroed at 2000.
# 29 members: the DP16 runs passing the Pliocene (5-15 m) and LIG targets.
# Scenarios come uncorrected ("RCP 8.5") and with DP16's own ocean-temperature
# bias correction ("RCP 8.5 (BC)"): +3 degC added to the CCSM4 ocean
# temperatures in the Amundsen and Bellingshausen seas (DP16 Methods). The
# (BC) runs are DP16 as published; the uncorrected ones are the sensitivity
# case of Kopp et al.'s Supporting Information S1. Checked: WAIS + EAIS == AIS
# exactly; the uncorrected 2050 values reproduce Kopp et al.'s "Without this
# correction" numbers (RCP8.5 median -3 cm, range -9 to +12 cm; RCP2.6 median
# -2 cm, range -10 to +6 cm), and the (BC) RCP8.5 2050 median (+5 cm)
# reproduces their DP16 value.
#
# Per user decisions: the (BC) runs only (2026-11-23, decision DP1 of
# docs/metadata_review/04_DeConto2016_PSU3D_AIS.md), AIS total only, linearly
# interpolated from the decadal values to annual so the source works with any
# averaging window (2026-10-08). ND licence: dash_app bundles the original
# file unmodified and converts it at startup (dash_app/data.py
# _load_deconto2016) instead of shipping a reformatted derivative.
#
# Time axis (checked 2026-12-03): the data set's columns are bare decadal
# years (2000, 2010, ...), every member 0 at 2000. Neither Kopp et al. (2017)
# nor the file says whether a column is the state at the start or the end of
# that year (the Wiley SI could not be fetched); FACTS's own DP16 module
# treats them as point values. They are placed at the labelled year, i.e. as
# states on 1 January, like the app's other series -- an assumption that
# could be off by up to one year.
# ═════════════════════════════════════════════════════════════════════════

DECONTO2016_FILENAME = "eft2271-sup-0002-2017ef000663-ds01.tsv"
DECONTO2016_SCENARIOS = {"RCP 2.6 (BC)": "RCP2.6", "RCP 4.5 (BC)": "RCP4.5", "RCP 8.5 (BC)": "RCP8.5"}  # DP16 as published
DECONTO2016_PROTOCOL_LABEL = ("DP16 alternative calibration (29 of 64 members pass Pliocene 5-15 m and LIG targets); "
                              "CCSM4 ocean +3 degC in the Amundsen and Bellingshausen seas")
DECONTO2016_CLIMATE_MODEL_LABEL = "CCSM4 (ocean); GENESIS v3 (atmosphere)"  # dash_app/metadata/DeConto2016_experiments.csv


def load_deconto2016_ais(path=None, keep_through_year=2100):
    """Loads DeConto & Pollard (2016)'s Antarctic runs from Kopp et al.
    (2017) Data Set S1 (see the section comment above for provenance and
    scope) as a dataframe shaped like the other loaders: Year (annual,
    linearly interpolated from the decadal values), Cumulative ice sheet
    mass change (Gt; mm GMSL x -362.5, so ice loss is negative), Group,
    Model, Exp, IS, plus climate_model/scenario/protocol and a
    `mici_params` text column with each run's parameters.

    `path`: the downloaded TSV; defaults to the copy bundled in
    dash_app/data/. The file can't be fetched automatically."""
    if path is None:
        path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                            "dash_app", "data", DECONTO2016_FILENAME)
    raw = pd.read_csv(path, sep="\t")
    raw = raw[(raw["Ice Sheet"] == "AIS") & raw["Scenario"].isin(DECONTO2016_SCENARIOS)]
    dec_years = np.array([int(c) for c in raw.columns if c.isdigit()])
    years = np.arange(dec_years.min(), min(dec_years.max(), keep_through_year) + 1)
    rows, meta = [], []
    for _, r in raw.iterrows():
        scen = DECONTO2016_SCENARIOS[r["Scenario"]]
        exp = f"{scen.replace('.', '')}_m{int(r['Ensemble Member']):02d}"  # e.g. RCP85_m07
        mm = np.interp(years, dec_years, r[[str(y) for y in dec_years]].to_numpy(dtype=float))
        rows.append(pd.DataFrame({
            "Year": years, "Cumulative ice sheet mass change (Gt)": -mm * GT_PER_M_SLE,
            "Group": "DeConto2016", "Model": "PSU3D-ICE", "Exp": exp, "IS": "AIS",
        }))
        meta.append({
            "Exp": exp, "climate_model": DECONTO2016_CLIMATE_MODEL_LABEL, "scenario": scen,
            "protocol": DECONTO2016_PROTOCOL_LABEL,
            "mici_params": (f"OCFAC {r['OCFAQ']:g}, CREVLIQ {r['CREVLIQ']:g}, VCLIF {r['VCLIF']:g} km/yr; "
                            f"Pliocene {r['Pliocene SL (m)']:.1f} m, LIG {r['LIG SL (m)']:.1f} m"),
        })
    return pd.concat(rows, ignore_index=True).merge(pd.DataFrame(meta), on="Exp", how="left")


# ═════════════════════════════════════════════════════════════════════════
# DeConto, Pollard, Alley, Velicogna, Gasson, Gomez, Sadai, Condron,
# Gilford, Ashe, Kopp, Li & Dutton (2021), "The Paris Climate Agreement and
# future sea-level rise from Antarctica", Nature 593, 83-89,
# https://doi.org/10.1038/s41586-021-03427-0 (PSU3D-ICE, updated since DP16).
#
# Source: the paper's Source Data for Figure 1 (41586_2021_3427_MOESM2_ESM.xlsx
# on static-content.springer.com, which unlike Wiley/Code Ocean serves
# scripted downloads). Four sheets -- "+1.5 ºC", "+2.0 ºC", "+3.0 ºC" and
# "RCP8.5 sea level equiv. (m)" -- each with Year (annual, 2000-2300) and one
# column per run: Antarctic contribution to sea level in METRES, zeroed at
# 2000. The same 109 runs appear in every sheet, named param_<a>_<b> with
# a = CALVLIQ (hydrofracturing, 15..195 m-1 yr2, step 15) and b = VCLIFF
# (maximum ice-cliff calving rate, 2..13 km/yr), the paper's names. Checked
# (docs/metadata_review/05_DeConto2021_PSU3D_AIS.md): the parameter means and
# medians (107.1, 7.65; 105, 7) are Extended Data Table 1's calibrated values
# (107, 7.7; 105, 7), and every sheet's 2100 median and 17-83% range
# reproduce Table 1 (+1.5 °C 0.08 (0.06-0.10) m ... RCP8.5 0.34 (0.20-0.53)).
# The 109 are the calibrated ensemble: 196 runs scored on IMBIE 1992-2017
# dM/dt, LIG and Pliocene targets.
#
# Licence: the article is not open access (Crossref lists only Springer
# Nature's text-and-data-mining terms, no Creative Commons licence).
#
# dash_app's bundled CSV (annual 2000-2100, all 436 runs):
#   load_deconto2021_ais().to_csv(
#       "dash_app/data/external_sources_deconto2021_ais.csv.gz", index=False, compression="gzip")
# ═════════════════════════════════════════════════════════════════════════

DECONTO2021_SOURCE_DATA_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-021-03427-0/"
    "MediaObjects/41586_2021_3427_MOESM2_ESM.xlsx"
)
DECONTO2021_PROTOCOL_LABEL = "Figure 1 source data (calibrated ensemble, 109 of 196 members)"
DECONTO2021_CLIMATE_MODEL_LABEL = "CCSM4 (ocean); RegCM3 CO2 snapshots (atmosphere)"  # decision DC1
# Time axis (checked 2026-12-03): the Figure 1 source data are annual,
# "relative to 2000" (every run is 0 at 2000), with no note on whether a year
# is the state at its start or end. Placed at the labelled year (as states
# on 1 January, like the app's other series), an assumption that could be
# off by up to one year. The last year kept is 2100.


def _deconto2021_scenario(sheet_name):
    """Sheet name -> scenario label: "+1.5 ºC sea level equiv. (m)" -> "+1.5 °C"."""
    head = sheet_name.strip().split(" sea level")[0].strip()
    return head.replace("º", "°")


def load_deconto2021_ais(keep_through_year=2100):
    """Loads DeConto et al. (2021)'s Antarctic runs from the paper's Figure 1
    source data (see the section comment above) as a dataframe shaped like
    the other loaders: Year (annual), Cumulative ice sheet mass change (Gt;
    m SLE x -362,500, so ice loss is negative), Group, Model, Exp, IS, plus
    climate_model/scenario/protocol and `mici_params` (the run's CALVLIQ and
    VCLIFF). 109 runs x 4 warming scenarios = 436 Exps."""
    path = _download(DECONTO2021_SOURCE_DATA_URL, "deconto2021_fig1_source_data.xlsx", min_expected_bytes=500_000)
    rows, meta = [], []
    for sheet, d in pd.read_excel(path, sheet_name=None).items():
        scen = _deconto2021_scenario(sheet)
        d = d[d["Year"] <= keep_through_year]
        tag = scen.replace("+", "").replace(" °C", "C").replace(".", "")  # e.g. 15C, RCP85
        for col in [c for c in d.columns if str(c).startswith("param_")]:
            crev, clif = (int(v) for v in str(col).split("_")[1:3])
            exp = f"{tag}_c{crev:03d}_v{clif:02d}"
            rows.append(pd.DataFrame({
                "Year": d["Year"].astype(int).to_numpy(),
                "Cumulative ice sheet mass change (Gt)": -d[col].to_numpy(dtype=float) * 1000 * GT_PER_M_SLE,
                "Group": "DeConto2021", "Model": "PSU3D-ICE", "Exp": exp, "IS": "AIS",
            }))
            meta.append({"Exp": exp, "climate_model": DECONTO2021_CLIMATE_MODEL_LABEL, "scenario": scen,
                         "protocol": DECONTO2021_PROTOCOL_LABEL,
                         "mici_params": f"CALVLIQ {crev}, VCLIFF {clif} km/yr (run {col})"})
    return pd.concat(rows, ignore_index=True).merge(pd.DataFrame(meta), on="Exp", how="left")


# ═════════════════════════════════════════════════════════════════════════
# Golledge, Keller, Gomez, Naughten, Bernales, Trusel & Edwards (2019),
# "Global environmental consequences of twenty-first-century ice-sheet melt",
# Nature 566, 65-72, https://doi.org/10.1038/s41586-019-0889-9 (PISM 0.7.3,
# Antarctica at 5 km and Greenland at 2.5 km, forced 1860-2100 by the CMIP5
# multi-model mean, with and without LOVECLIM meltwater feedback).
#
# Source: the author's Open Science Framework project https://osf.io/3edxf/
# ("Ice sheet model outputs as described in Golledge et al., 2019"; no
# licence stated -- see docs/metadata_review/11_Golledge2019_PISM.md):
# - G19_Fig2-data.zip: sl_cont_<AIS|GIS>-<45|85>-<2100|MWA-cdo>-bc.txt, the
#   Figure 2 series, sea-level contribution in m every 5 years 2000-2100,
#   "bias-corrected using a control run" (control subtracted). "2100" =
#   standard forcing, "MWA" = with meltwater feedback (RCP8.5 MWA reaches
#   0.140 + 0.112 = 0.25 m in 2100, the paper's "up to 25 cm").
# - AIS-CTRL.nc, GIS-CTRL.nc: the control runs, 31 snapshots every 5 years
#   1950-2100 of thk, topg, mask.
# Per user decision (2026-11-24) the control is added back, as for the app's
# ISMIP6 runs: the control's ice mass above flotation is computed from each
# snapshot (grounded cells, H - max(0,-topg) x 1028/910 > 0, x dx dy x 910
# kg/m3, PISM 0.7's default densities) and its change since 2000 added to
# each series (m SLE x -362.5 Gt/mm). Totals check: 56.8 m SLE (AIS) and
# 7.0 m (GIS) in 2000. The controls drift: AIS gains ~9.6 mm SLE per decade,
# GIS loses ~1.4 mm per decade, so restoring them changes 2015-2023 rates a
# lot. Then linearly interpolated from 5-yearly to annual, as for DP16.
# ═════════════════════════════════════════════════════════════════════════

GOLLEDGE2019_FILES = {"fig2": "https://osf.io/download/g2df3/", "AIS": "https://osf.io/download/kgscv/",
                      "GIS": "https://osf.io/download/2e5y8/"}
GOLLEDGE2019_RHO_ICE, GOLLEDGE2019_RHO_SW = 910.0, 1028.0


# Time axis (checked 2026-12-03): the control files are instantaneous PISM
# snapshots at model time t (seconds since 1-1-1, 365_day, exactly t x 365 d;
# the runs use model years as calendar years), so year t is most likely the
# state on 1 January of t -- the app's axis, with no shift. The OSF Figure 2
# series share the same 5-year grid and are taken to be the same snapshots.


def _golledge2019_control_vaf(path):
    """(years, ice mass above flotation in Gt) of one control file's snapshots."""
    ds = xr.open_dataset(path, decode_times=False)
    years = np.round(ds.time.values / (365 * 86400)).astype(int)  # seconds since 1-1-1, 365_day
    area = float(ds.x[1] - ds.x[0]) * float(ds.y[1] - ds.y[0])
    out = []
    for k in range(len(years)):
        H, b, m = ds.thk[k].values.astype(float), ds.topg[k].values.astype(float), ds.mask[k].values
        haf = H - np.maximum(0.0, -b) * GOLLEDGE2019_RHO_SW / GOLLEDGE2019_RHO_ICE
        out.append(np.sum(np.where((m == 2) & (haf > 0), haf, 0.0)) * area * GOLLEDGE2019_RHO_ICE / 1e12)
    ds.close()
    return years, np.array(out)


def load_golledge2019(keep_through_year=2100):
    """Golledge et al. (2019)'s 8 runs (AIS/GIS x RCP4.5/8.5 x with/without
    meltwater feedback) with the control added back (see above), annual
    2000-2100, zeroed at 2000: Year, Cumulative ice sheet mass change (Gt),
    Group "Golledge2019", Model "PISM", Exp, IS."""
    import zipfile, io
    fig2 = _download(GOLLEDGE2019_FILES["fig2"], "golledge2019_G19_Fig2-data.zip", min_expected_bytes=1000)
    ctrl = {ice: _golledge2019_control_vaf(_download(GOLLEDGE2019_FILES[ice], f"golledge2019_{ice}-CTRL.nc",
                                                     min_expected_bytes=100_000_000)) for ice in ("AIS", "GIS")}
    rows = []
    with zipfile.ZipFile(fig2) as z:
        for n in sorted(z.namelist()):
            m = re.match(r"sl_cont_(AIS|GIS)-(45|85)-(2100|MWA-cdo)-bc\.txt$", os.path.basename(n))
            if not m:
                continue
            ice, rcp, kind = m.groups()
            arr = np.loadtxt(io.StringIO(z.read(n).decode()))
            yrs, slc = arr[:, 0].astype(int), arr[:, 1]  # m SLE, + = loss, control subtracted
            cy, cm = ctrl[ice]
            dctrl = np.array([cm[list(cy).index(y)] for y in yrs]) - cm[list(cy).index(2000)]
            mass = -slc * 1000 * GT_PER_M_SLE + dctrl  # Gt, control restored
            mass_cr = -slc * 1000 * GT_PER_M_SLE  # Gt, as published (control removed)
            years = np.arange(yrs.min(), min(yrs.max(), keep_through_year) + 1)
            exp = f"RCP{rcp}" + ("_MWA" if kind.startswith("MWA") else "")
            rows.append(pd.DataFrame({
                "Year": years, "Cumulative ice sheet mass change (Gt)": np.interp(years, yrs, mass),
                "Cumulative ice sheet mass change, control removed (Gt)": np.interp(years, yrs, mass_cr), "Group": "Golledge2019", "Model": "PISM", "Exp": exp, "IS": ice,
            }))
    return pd.concat(rows, ignore_index=True)


# ═════════════════════════════════════════════════════════════════════════
# Payne, Nowicki, Abe-Ouchi et al. (2021), "Future sea level change under
# Coupled Model Intercomparison Project phase 5 and phase 6 scenarios from
# the Greenland and Antarctic ice sheets", GRL 48, e2020GL091741,
# https://doi.org/10.1029/2020GL091741: ISMIP6 runs forced by CMIP6 ESMs,
# by the same model configurations as Seroussi et al. (2020) and Goelzer et
# al. (2020).
#
# Source: https://doi.org/10.5281/zenodo.4498331 (CC BY 4.0),
# CMIP5_CMIP6_Scalars_Paper.zip:
#   AIS/Ice/computed_limnsw_minus_ctrl_proj_AIS_<group>_<model>_expB<n>.nc  (Gt)
#   GrIS/Ice/scalars_mm_cr_GIS_<group>_<model>_expb<nn>.nc (ivaf x rhoi; "cr" =
#   control removed, per the ISMIP6-Greenland archive README)
# Both are published with each configuration's control run subtracted. The
# app's other ISMIP6 runs are raw, so (user decision, 2026-11-24) the control
# is added back from the ISMIP6 2100 archives the app already uses, and each
# run is joined to that configuration's historical run, exactly as
# data_loader.ismip6_ais_to_csv / ismip6_gis_to_csv build Seroussi 2020 and
# Goelzer 2020 (rebased to 0 at 2015):
#   AIS: raw = Payne + ctrl_proj_<std|open> ivaf x rhoi (ComputedScalarsPaper,
#        zenodo 3940766); in that archive raw - minus_ctrl == ctrl exactly.
#   GIS: raw = Payne cr + (ctrl_proj - historical[-1]) (v7_CMIP5_pub, zenodo
#        3939037), the same construction as ismip6_gis_to_csv since 2026-12-03.
# Time axis (2026-12-03): states on 1 January of each Year, as everywhere in
# the app. AIS runs whose first projection value repeats the historical end
# are moved back a year (as in ismip6_ais_to_csv); GIS projection entry k is
# the end of 2015 + k, i.e. Year 2016 + k, so the runs end at Year 2101.
# Experiments (Payne Sect. 3): 1 CNRM-CM6-1 SSP5-8.5, 2 CNRM-CM6-1 SSP1-2.6,
# 3 UKESM1-0-LL, 4 CESM2, 5 CNRM-ESM2-1 (SSP5-8.5). AIS expB1-5 are the open
# framework and expB6-10 standard (Table 1; VUB, standard 1-3 only, has
# exactly B6-B8); GIS expb01-05 standard and expb06-10 open (Table 2).
# Configuration names: the archive keeps four pre-publication names, mapped
# to the published ones by the ISMIP6-Greenland analysis code's own
# imod -> papmod table (github.com/ismip/ismip6-gris-analysis, define_set.m)
# and, for Antarctica, Seroussi 2020's single SICOPOLIS configuration.
# ═════════════════════════════════════════════════════════════════════════

PAYNE2021_URL = "https://zenodo.org/api/records/4498331/files/CMIP5_CMIP6_Scalars_Paper.zip/content"
PAYNE2021_EXPS = {1: ("CNRM-CM6-1", "SSP5-8.5"), 2: ("CNRM-CM6-1", "SSP1-2.6"), 3: ("UKESM1-0-LL", "SSP5-8.5"),
                  4: ("CESM2", "SSP5-8.5"), 5: ("CNRM-ESM2-1", "SSP5-8.5")}
PAYNE2021_AIS_CONFIGS = {  # archive <group>_<model> -> (group, model) in Seroussi 2020's archive
    "AWI_PISM1": ("AWI", "PISM1"), "ILTS_PIK_SICOPOLIS1": ("ILTS_PIK", "SICOPOLIS"), "JPL1_ISSM": ("JPL1", "ISSM"),
    "LSCE_GRISLI": ("LSCE", "GRISLI"), "NCAR_CISM": ("NCAR", "CISM"), "UCIJPL_ISSM": ("UCIJPL", "ISSM"),
    "VUB_AISMPALEO": ("VUB", "AISMPALEO"),
}
PAYNE2021_GIS_CONFIGS = {  # archive <group>_<model> -> (group, model) in Goelzer 2020's v7_CMIP5_pub
    "AWI_ISSM1": ("AWI", "ISSM1"), "AWI_ISSM2": ("AWI", "ISSM2"), "AWI_ISSM3": ("AWI", "ISSM3"),
    "BGC_BISICLES": ("BGC", "BISICLES"), "GSFC_ISSM": ("GSFC", "ISSM"),
    "ILTS_PIK_SICOPOLIS2": ("ILTS_PIK", "SICOPOLIS1"), "ILTS_PIK_SICOPOLIS3": ("ILTS_PIK", "SICOPOLIS2"),
    "IMAU_IMAUICE2": ("IMAU", "IMAUICE2"), "JPL_ISSM": ("JPL", "ISSM"), "JPL_ISSMPALEO": ("JPL", "ISSMPALEO"),
    "LSCE_GRISLI2": ("LSCE", "GRISLI"), "NCAR_CISM": ("NCAR", "CISM"), "UAF_PISM1": ("UAF", "PISM1"),
    "UAF_PISM2": ("UAF", "PISM2"), "UCIJPL_ISSM1": ("UCIJPL", "ISSM1"), "VUB_GISMHOMv1": ("VUB", "GISM"),
}


def _payne2021_nc(path, var):
    """(values, rhoi or None, time) from one netCDF file, read without
    fill-value masking (some of these files declare conflicting fill values)."""
    ds = xr.open_dataset(path, decode_times=False, mask_and_scale=False)
    v = ds[var].values.astype(float)
    rhoi = float(ds["rhoi"].values.ravel()[0]) if "rhoi" in ds else None
    t = ds["time"].values.astype(float)
    ds.close()
    return v, rhoi, t


def load_payne2021(ice_sheet, ais_archive=None, gis_archive=None):
    """Payne et al. (2021)'s ISMIP6 CMIP6-forced runs for one ice sheet
    ("AIS" or "GIS"), raw (control added back) and joined to each
    configuration's historical run, rebased to 0 at 2015; shaped like the
    other loaders (Year, Cumulative ice sheet mass change (Gt), Group
    "Payne2021-<lab>", Model = published configuration name, Exp, IS).
    ais_archive / gis_archive: the unpacked ISMIP6 2100 archives
    (ComputedScalarsPaper, v7_CMIP5_pub) at the repository root by default."""
    import zipfile, tempfile, glob
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ais_archive = ais_archive or os.path.join(root, "ComputedScalarsPaper")
    gis_archive = gis_archive or os.path.join(root, "v7_CMIP5_pub")
    path = _download(PAYNE2021_URL, "payne2021_CMIP5_CMIP6_Scalars_Paper.zip", min_expected_bytes=1_000_000)
    rows = []
    with zipfile.ZipFile(path) as z, tempfile.TemporaryDirectory() as tmp:
        sub = "AIS/Ice/" if ice_sheet == "AIS" else "GrIS/Ice/"
        names = [n for n in z.namelist() if sub in n and n.endswith(".nc") and "__MACOSX" not in n]
        for n in sorted(names):
            z.extract(n, tmp)
            f = os.path.join(tmp, n)
            if ice_sheet == "AIS":
                m = re.match(r".*computed_limnsw_minus_ctrl_proj_AIS_(.+)_expB(\d+)\.nc$", n)
                key, num = m.group(1), int(m.group(2))
                group, model = PAYNE2021_AIS_CONFIGS[key]
                fw = "open" if num <= 5 else "std"
                cdir = os.path.join(ais_archive, group, model)
                ctrl, rhoi, tc = _payne2021_nc(os.path.join(cdir, f"ctrl_proj_{fw}", f"computed_ivaf_AIS_{group}_{model}_ctrl_proj_{fw}.nc"), "ivaf")
                payne, _, t_proj = _payne2021_nc(f, "limnsw_total_antarctica")  # Gt, minus ctrl
                assert np.array_equal(t_proj, tc), (n, t_proj[[0, -1]], tc[[0, -1]])  # same years, state at start of year
                proj = payne + ctrl * rhoi / 1e12  # raw mass above flotation, Gt
                hp = os.path.join(cdir, f"hist_{fw}", f"computed_ivaf_AIS_{group}_{model}_hist_{fw}.nc")
                if os.path.exists(hp):
                    hv, _, th = _payne2021_nc(hp, "ivaf")
                    # Dating as data_loader.ismip6_ais_to_csv: where the first projection
                    # value repeats the historical end state, the run is labelled a year
                    # late, so drop the repeat and move it back a year.
                    if np.isclose(ctrl[0], hv[-1], rtol=1e-12, atol=0) and np.isclose(proj[0], hv[-1] * rhoi / 1e12, rtol=1e-9, atol=0):
                        t_proj, proj, payne = t_proj[1:] - 1, proj[1:], payne[1:]
                    t, mass = np.r_[th, t_proj], np.r_[hv * rhoi / 1e12, proj]
                    # control removed: the historical run (no control exists for it), then
                    # the published minus-control series continuing from its end
                    mass_cr = np.r_[hv * rhoi / 1e12, hv[-1] * rhoi / 1e12 + payne]
                else:
                    t, mass = t_proj, proj
                    mass_cr = payne
                at0 = np.flatnonzero(t == 2015)
                mass = mass - (mass[at0[0]] if at0.size else mass[0])
                mass_cr = mass_cr - (mass_cr[at0[0]] if at0.size else mass_cr[0])
                exp = f"expB{num}"
            else:
                m = re.match(r".*scalars_mm_cr_GIS_(.+)_expb(\d+)\.nc$", n)
                key, num = m.group(1), int(m.group(2))
                group, model = PAYNE2021_GIS_CONFIGS[key]
                fw = "standard" if num <= 5 else "open"
                ivaf, rhoi, tp = _payne2021_nc(f, "ivaf")
                cr = ivaf * rhoi / 1e12
                cf = glob.glob(os.path.join(gis_archive, group, model, "ctrl_proj_05", f"scalars_mm_GIS_{group}_{model}_ctrl_proj.nc"))[0]
                civ, crho, tcf = _payne2021_nc(cf, "ivaf")
                # Same annual steps and start; day counts can differ by calendar (UAF_PISM1)
                assert len(tp) == len(tcf) and tp[0] == tcf[0], (n, tp[[0, -1]], tcf[[0, -1]])
                ctrl = civ * crho / 1e12
                hf = glob.glob(os.path.join(gis_archive, group, model, "historical_05", f"scalars_mm_GIS_{group}_{model}_historical.nc"))[0]
                hiv, hrho, _ = _payne2021_nc(hf, "ivaf")
                hist = hiv * hrho / 1e12
                # Dating as data_loader.ismip6_gis_to_csv: the historical run's last
                # entry is the end of 2014 (2015.0), the projection's first the end of
                # 2015 (2016.0); the control's change is counted from the historical end.
                proj = cr + (ctrl - hist[-1])
                proj_cr = cr  # the published, control-removed series
                hist = hist - hist[-1]
                t = np.r_[np.arange(2015 - len(hist) + 1, 2016), np.arange(2016, 2016 + len(proj))].astype(float)
                mass = np.r_[hist, proj]
                mass = mass - np.interp(2015, t, mass)
                mass_cr = np.r_[hist, proj_cr]
                mass_cr = mass_cr - np.interp(2015, t, mass_cr)
                exp = f"expb{num:02d}"
            gcm, scen = PAYNE2021_EXPS[(num - 1) % 5 + 1]
            rows.append(pd.DataFrame({
                "Year": t, "Cumulative ice sheet mass change (Gt)": mass, "Cumulative ice sheet mass change, control removed (Gt)": mass_cr,
                "Group": f"Payne2021-{group}",
                "Model": model, "Exp": exp, "IS": ice_sheet, "climate_model": gcm, "scenario": scen,
                "protocol": f"{'open' if fw == 'open' else 'standard'} framework",
            }))
    return pd.concat(rows, ignore_index=True)


# ═════════════════════════════════════════════════════════════════════════
# Seroussi, Pelle, Lipscomb et al. (2024), "Evolution of the Antarctic Ice
# Sheet over the next three centuries from an ISMIP6 model ensemble",
# Earth's Future 12, e2024EF004561, https://doi.org/10.1029/2024EF004561
# (ISMIP6 Antarctica 2300; 43 model configurations).
#
# Source: the paper's Zenodo record of "Scalars computed from two dimensional
# fields" (https://doi.org/10.5281/zenodo.10528582, CC BY 4.0),
# ComputedScalars.zip: ComputedScalars/<exp>/<var>/computed_<var>_AIS_<model>_<exp>.nc,
# annual, 2015-2300 for the projections. Uses `ivaf`, which despite its name
# ("ice volume above floatation") is stored in Gt (its units attribute; the
# values, ~2.1e7 Gt, are Antarctica's ~58 m SLE), so no density conversion.
#
# Checked (docs/metadata_review/09_Seroussi2024_ISMIP6_AIS2300.md):
# - The histAE files' time axis is mislabelled: every one starts at 2015 and
#   counts forward (PIK_PISM "2015-2179"). Their last value equals the
#   projection's first (2015) to <1e-6 Gt and their lengths match each
#   model's initial year (Table 3), so the true years are 2015-(n-1)..2015;
#   they're rebuilt here and joined to each projection without the
#   duplicate 2015 point.
# - Values are states at the start of each labelled year (projection 2015 =
#   end of the historical run), as for Coulon 2024 and Rahlves 2025.
# - expAE06/08/09 (repeat forcing after 2100) equal expAE05/03/04 exactly
#   through 2100, so they're left out by default (decision S3).
# Group names are "Seroussi2024-<lab>" so these configurations never pool
# with Seroussi 2020's.
#
# dash_app's bundled CSV (projections from 2015 through Year 2101, i.e. the
# end of 2100 on the app's 1-January axis, with historical lead-ins):
#   load_seroussi2024_ais().to_csv(
#       "dash_app/data/external_sources_seroussi2024_ais.csv.gz", index=False, compression="gzip")
# ═════════════════════════════════════════════════════════════════════════

SEROUSSI2024_SCALARS_URL = "https://zenodo.org/api/records/10528582/files/ComputedScalars.zip/content"
SEROUSSI2024_EXPS = ["expAE01", "expAE02", "expAE03", "expAE04", "expAE05", "expAE07", "expAE10",
                     "expAE11", "expAE12", "expAE13", "expAE14"]  # expAE06/08/09 duplicate 05/03/04 to 2100


def load_seroussi2024_ais(exps=SEROUSSI2024_EXPS, keep_through_year=2101):
    """Seroussi et al. (2024)'s ISMIP6 Antarctica 2300 runs as a dataframe
    shaped like the other loaders: Year, Cumulative ice sheet mass change
    (Gt; the archive's ivaf, stored in Gt), Group ("Seroussi2024-<lab>"), Model (archive name
    after the lab), Exp, IS -- each projection preceded by the model's
    historical run where there is one (time axis rebuilt; see above)."""
    path = _download(SEROUSSI2024_SCALARS_URL, "seroussi2024_ComputedScalars.zip", min_expected_bytes=100_000_000)
    import zipfile, tempfile
    rows = []
    with zipfile.ZipFile(path) as z, tempfile.TemporaryDirectory() as tmp:
        names = [n for n in z.namelist() if "/ivaf/" in n and n.endswith(".nc") and not n.startswith("__MACOSX")]

        def read(name):
            z.extract(name, tmp)
            ds = xr.open_dataset(os.path.join(tmp, name), decode_times=False)
            assert ds["ivaf"].attrs.get("units") == "Gt", ds["ivaf"].attrs
            t, v = ds.time.values.astype(float), ds["ivaf"].values.astype(float)
            ds.close()
            return t, v  # already Gt

        hist = {}
        for n in names:
            if "/histAE/" in n:
                model = re.match(r".*computed_ivaf_AIS_(.+)_histAE\.nc$", n).group(1)
                t, gt = read(n)
                hist[model] = (np.arange(2015 - (len(t) - 1), 2016, dtype=float), gt)  # rebuilt years
        for n in names:
            m = re.match(r".*/(expAE\d\d)/ivaf/computed_ivaf_AIS_(.+)_expAE\d\d\.nc$", n)
            if not m or m.group(1) not in exps:
                continue
            exp, model = m.groups()
            t, gt = read(n)
            if model in hist:
                ht, hg = hist[model]
                t, gt = np.concatenate([ht[:-1], t]), np.concatenate([hg[:-1], gt])  # hist's 2015 = proj's 2015
            keep = t <= keep_through_year
            lab, rest = model.split("_", 1)
            rows.append(pd.DataFrame({
                "Year": t[keep].astype(int), "Cumulative ice sheet mass change (Gt)": gt[keep],
                "Group": f"Seroussi2024-{lab}", "Model": rest, "Exp": exp, "IS": "AIS",
            }))
    return pd.concat(rows, ignore_index=True)


# ═════════════════════════════════════════════════════════════════════════
# IPCC AR6 WG1 sea-level projections of the ice sheets: Fox-Kemper et al.
# (2021), Chapter 9 of Climate Change 2021: The Physical Science Basis, with
# the FACTS framework (Kopp et al., 2023, GMD) and the data set Garner et al.
# (2021), "IPCC AR6 Sea Level Projections", Zenodo,
# https://doi.org/10.5281/zenodo.5914710 (CC-BY-4.0).
#
# Files used: ar6.zip -> ar6/global/confidence_output_files/
# {medium,low}_confidence/<ssp>/{AIS,GIS}_<ssp>_<conf>_confidence_values.nc,
# the report's assessed projections. Each holds global-mean sea-level
# contribution in mm, relative to 2005 (the 1995-2014 baseline), at 107
# quantiles x 2020, 2030, ..., 2150. Only those ~16 small members are read,
# via HTTP range requests on the 890 MB zip (its central directory, then
# each member), never the whole archive.
#
# Per user decisions (2026-10-09, revised 2026-12-16):
# - Medium AND low confidence, shown in the app as separate studies per ice
#   sheet ("IPCC AR6 (AIS med. conf.)", "IPCC AR6 (AIS low conf.)", and the
#   same for GIS). Medium: SSP1-1.9, 1-2.6, 2-4.5, 3-7.0, 5-8.5. Low (a p-box
#   that adds the Bamber et al. 2019 expert judgement and, for AIS, DeConto et
#   al. 2021 MICI): SSP1-2.6 and SSP5-8.5 only, the two scenarios Chapter 9
#   shows (Fig. 9.27, Tables 9.8, 9.9, 9.11). The data set also has a low-
#   confidence SSP2-4.5 that the chapter never shows; its tails repeat
#   SSP1-2.6's (the 2 degC expert judgement reused), so it is left out.
#   Scenario labels are plain "SSPx-y.z": the study name carries the confidence.
# - Checked 2026-12-16 against Chapter 9: the 2100 medians, 17-83% and 5-95%
#   ranges round to Tables 9.2, 9.3 and 9.9 except two Antarctic medium-
#   confidence upper tails, 0.01 m above the printed values (SSP5-8.5 83rd
#   percentile 0.346 m vs 0.34; SSP1-2.6 95th 0.419 m vs 0.41). The data are
#   kept as released; dash_app/tests/test_ar6.py holds the comparison.
# - Each "run" is one quantile path (the 1st, 2nd, ..., 99th percentile
#   traced across years), so the 99 paths sample each distribution evenly
#   and medians/boxes reproduce the AR6 values. They are NOT physical
#   trajectories: rates between paths don't form a true ensemble spread.
# - 2005 is set to 0 and the decadal values are interpolated linearly to
#   annual steps; 2005-2020 is therefore a straight line from the baseline,
#   not a projection, but lets AR6 join the rate comparisons.
# - Time axis (checked 2026-12-03): each value is FACTS's value for the
#   target year Y (not a decadal mean), relative to a 1995-2014 baseline that
#   FACTS implements as the single year 2005. Where inside year Y it falls
#   isn't documented, so Y and 2005 are placed at the labelled year (as
#   states on 1 January, the app's axis) -- uncertain by up to a year.
# Conversion: mm GMSL x -362.5 Gt/mm (ice loss negative), as for Edwards.
#
# dash_app's bundled CSVs:
#   load_ar6_icesheet("AIS").to_csv("dash_app/data/external_sources_ar6_ais.csv.gz", index=False, compression="gzip")
#   load_ar6_icesheet("GIS").to_csv("dash_app/data/external_sources_ar6_gis.csv.gz", index=False, compression="gzip")
# ═════════════════════════════════════════════════════════════════════════

AR6_ZIP_URL = "https://zenodo.org/api/records/5914710/files/ar6.zip/content"
AR6_SCENARIOS = {  # (ssp code, confidence) -> scenario label
    **{(s, "medium"): lab for s, lab in (("ssp119", "SSP1-1.9"), ("ssp126", "SSP1-2.6"), ("ssp245", "SSP2-4.5"),
                                         ("ssp370", "SSP3-7.0"), ("ssp585", "SSP5-8.5"))},
    **{(s, "low"): lab for s, lab in (("ssp126", "SSP1-2.6"), ("ssp585", "SSP5-8.5"))},
}


def _ordinal(n):
    """1 -> "1st", 2 -> "2nd", 11 -> "11th", 23 -> "23rd"."""
    return f"{n}{'th' if 10 <= n % 100 <= 20 else {1: 'st', 2: 'nd', 3: 'rd'}.get(n % 10, 'th')}"
AR6_PERCENTILES = np.arange(1, 100)  # 1st..99th quantile paths
AR6_BASE_YEAR = 2005
AR6_CLIMATE_MODEL_LABEL = "AR6 emulated warming (no discrete GCM)"


def _remote_zip_member(url, member, cache_name):
    """Fetches one member of a remote zip into CACHE_DIR/cache_name using HTTP
    range requests (the zip's central directory, cached, then the member
    alone), and returns the local path. Handles zip64 and deflate."""
    import struct
    import zlib

    os.makedirs(CACHE_DIR, exist_ok=True)
    out = os.path.join(CACHE_DIR, cache_name)
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return out

    def get(start, end):
        req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end}"})
        with urllib.request.urlopen(req, timeout=120) as r:
            return r.read()

    cd_path = os.path.join(CACHE_DIR, "ar6_zip_central_directory.bin")
    if not os.path.exists(cd_path):
        with urllib.request.urlopen(urllib.request.Request(url, headers={"Range": "bytes=0-0"}), timeout=120) as r:
            size = int(r.headers["Content-Range"].split("/")[-1])
        tail = get(size - 400_000, size - 1)
        z64 = tail.rfind(b"PK\x06\x06")
        if z64 >= 0:
            cd_size, cd_off = struct.unpack("<QQ", tail[z64 + 40:z64 + 56])
        else:
            i = tail.rfind(b"PK\x05\x06")
            cd_size, cd_off = struct.unpack("<II", tail[i + 12:i + 20])
        with open(cd_path, "wb") as f:
            f.write(get(cd_off, cd_off + cd_size - 1))
    cd = open(cd_path, "rb").read()
    p = 0
    while p < len(cd) and cd[p:p + 4] == b"PK\x01\x02":
        method = struct.unpack("<H", cd[p + 10:p + 12])[0]
        csize, usize = struct.unpack("<II", cd[p + 20:p + 28])
        nlen, elen, clen = struct.unpack("<HHH", cd[p + 28:p + 34])
        off = struct.unpack("<I", cd[p + 42:p + 46])[0]
        name = cd[p + 46:p + 46 + nlen].decode()
        if name == member:
            extra = cd[p + 46 + nlen:p + 46 + nlen + elen]
            vals = []
            if extra[:2] == b"\x01\x00":  # zip64 extra field
                n = struct.unpack("<H", extra[2:4])[0] // 8
                vals = list(struct.unpack("<" + "Q" * n, extra[4:4 + 8 * n]))
            if usize == 0xFFFFFFFF:
                usize = vals.pop(0)
            if csize == 0xFFFFFFFF:
                csize = vals.pop(0)
            if off == 0xFFFFFFFF:
                off = vals.pop(0)
            hdr = get(off, off + 29)
            n2, e2 = struct.unpack("<HH", hdr[26:30])
            data = get(off + 30 + n2 + e2, off + 30 + n2 + e2 + csize - 1)
            data = zlib.decompress(data, -15) if method == 8 else data
            assert len(data) == usize, (member, len(data), usize)
            with open(out, "wb") as f:
                f.write(data)
            return out
        p += 46 + nlen + elen + clen
    raise FileNotFoundError(f"{member} not found in {url}")


def load_ar6_icesheet(ice_sheet, keep_through_year=2100):
    """Loads the IPCC AR6 projections for `ice_sheet` ("AIS" or "GIS") as a
    dataframe shaped like the other loaders: Year (annual from 2005),
    Cumulative ice sheet mass change (Gt), Group "IPCCAR6", Model "FACTS",
    Exp (one per scenario x confidence x percentile path), IS, plus
    climate_model/scenario/protocol. See the section comment above."""
    from netCDF4 import Dataset

    rows, meta = [], []
    for (ssp, conf), label in AR6_SCENARIOS.items():
        member = (f"ar6/global/confidence_output_files/{conf}_confidence/{ssp}/"
                  f"{ice_sheet}_{ssp}_{conf}_confidence_values.nc")
        path = _remote_zip_member(AR6_ZIP_URL, member, f"ar6_{ice_sheet}_{ssp}_{conf}_confidence_values.nc")
        ds = Dataset(path)
        q = np.asarray(ds.variables["quantiles"][:], dtype=float)
        dec_years = np.asarray(ds.variables["years"][:], dtype=int)
        slc = np.asarray(ds.variables["sea_level_change"][:, :, 0], dtype=float)  # (quantile, year), mm
        ds.close()
        keep = dec_years <= keep_through_year
        x = np.r_[AR6_BASE_YEAR, dec_years[keep]]
        years = np.arange(AR6_BASE_YEAR, x.max() + 1)
        for pct in AR6_PERCENTILES:
            i = int(np.argmin(np.abs(q - pct / 100)))
            assert abs(q[i] - pct / 100) < 1e-4, (member, pct, q[i])
            mm = np.interp(years, x, np.r_[0.0, slc[i, keep]])
            exp = f"{ssp}_{conf}_p{pct:02d}"
            rows.append(pd.DataFrame({
                "Year": years, "Cumulative ice sheet mass change (Gt)": -mm * GT_PER_M_SLE,
                "Group": "IPCCAR6", "Model": "FACTS", "Exp": exp, "IS": ice_sheet,
            }))
            meta.append({"Exp": exp, "climate_model": AR6_CLIMATE_MODEL_LABEL, "scenario": label,
                         "protocol": f"AR6 {conf} confidence, {_ordinal(pct)} percentile path"})
    return pd.concat(rows, ignore_index=True).merge(pd.DataFrame(meta), on="Exp", how="left")


def exp_meta_from_df(df, extra_cols):
    """Builds a get_exp_meta()-style {Exp: {...}} dict from one of this
    module's loaded dataframes, whose exp-level classification (scenario,
    climate_model, protocol, and either ocean_sensitivity or
    basal_melt_param) is already attached as columns -- unlike ISMIP6's
    hand-transcribed gis_exp_meta/ais_exp_meta, there's no separate lookup
    table to maintain here."""
    cols = ["Exp", "climate_model", "scenario", "protocol"] + extra_cols
    unique = df[cols].drop_duplicates("Exp").set_index("Exp")
    return unique.to_dict(orient="index")
