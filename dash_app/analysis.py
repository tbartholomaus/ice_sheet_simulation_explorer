"""
Numerical layer: per-window rates, run weights, KDEs, time-series bands,
2100 values, and weighted ANOVA. Pure numpy/scipy (no statsmodels -- keeps
the Render free-tier memory budget intact); checked against the notebook's
statsmodels results (see the verification notes in the redesign plan).
"""

from functools import lru_cache

import numpy as np
import scipy.stats
from scipy.stats import linregress

from data import (
    CATEGORY_ORDER, CTRL_OPTIONS, CUM, DEFAULT_CTRL, DEFAULT_OBS, ICE_SHEET_AREA_M2, IMBIE, IS_ISMIP6, RUN_ID,
    RUN_VALS, RUN_YEARS, RUNS, SOURCE_LABELS, YEAR_GRID, proj_start,
)

_ICE = RUNS["ice_sheet"].to_numpy()
_PUB = RUNS["publication"].to_numpy()
_GROUP = RUNS["group"].to_numpy()
# One id per model configuration: every (group, model) is independent.
_CONFIG = (RUNS["group"].astype(str) + "/" + RUNS["model"].astype(str)).to_numpy()


def stacked_rates(lo, hi, run_id, years, vals, n_runs):
    """Per-run rate (Gt/yr): least-squares slope of the points with
    lo <= year <= hi. NaN where a run has fewer than 2 points there. Callers
    pass hi + 1 for a window of whole years "lo-hi" (see run_rates).

    All runs are fitted at once from data.py's stacked layout: run_id[k] is
    the run (0..n_runs-1) point k belongs to, so runs may differ in length
    and time step. Each run's rate equals scipy.stats.linregress on its own
    windowed points (checked in tests/test_analysis.py). Used for the
    bundled runs (run_rates) and for uploads (user_data.rates). Missing
    (NaN) values are skipped."""
    m = (years >= lo) & (years <= hi) & np.isfinite(vals)
    rid, x, y = run_id[m], years[m], vals[m]
    cnt = np.bincount(rid, minlength=n_runs)
    with np.errstate(invalid="ignore", divide="ignore"):  # runs with no points: 0/0, masked below
        xd = x - (np.bincount(rid, x, n_runs) / cnt)[rid]
        yd = y - (np.bincount(rid, y, n_runs) / cnt)[rid]
        sxx = np.bincount(rid, xd * xd, n_runs)
        out = np.bincount(rid, xd * yd, n_runs) / sxx
    out[(cnt < 2) | (sxx == 0)] = np.nan
    return out


@lru_cache(maxsize=64)
def run_rates(lo, hi, ctrl=DEFAULT_CTRL):
    """Per-run rate (Gt/yr) over the whole years lo..hi, one per RUNS row,
    with control runs removed or kept (`ctrl`, a data.CTRL_OPTIONS value).

    Every series is on the app's time axis: a value at Year t is the state
    on 1 January of t (data.py). The years lo..hi therefore run from the
    state at lo to the state at hi + 1, so the fit uses points
    lo <= Year <= hi + 1 -- the same span, Jan lo to Dec hi, as imbie_rate.
    (Before 2026-12-03 the fit stopped at the state at hi, one year short of
    IMBIE's window.) Cached so a
    window a visitor returns to costs nothing (~4 ms otherwise); at most 64
    windows x ~14,000 floats, ~7 MB. Read-only, since every request shares
    the cached array."""
    out = stacked_rates(lo, hi + 1, RUN_ID, RUN_YEARS, RUN_VALS[ctrl], len(RUNS))
    out.setflags(write=False)
    return out


def imbie_rate(ice_sheet, lo, hi, obs=DEFAULT_OBS):
    """(slope, stderr) of IMBIE cumulative mass over Jan lo .. Dec hi (monthly
    values, Year = year + (month - 1)/12), from
    observation product `obs` (a data.OBS_PRODUCTS key). A few hundred
    monthly values, so not cached (~0.3 ms)."""
    d = IMBIE[obs][ice_sheet]
    m = (d["year"] >= lo) & (d["year"] < hi + 1)
    r = linregress(d["year"][m], d["mass"][m])
    return r.slope, r.stderr


def checked_mask(checked):
    return np.isin(_PUB, list(checked))


def run_weights(valid):
    """Weight per run (0 where not valid). ISMIP6 runs count 1 each; every
    run of another study counts typical_model_n / n_study, so a whole study
    weighs about as much as one typical ISMIP6 model configuration. A
    configuration is one (group, model) pair -- every model version counts
    on its own. Without ISMIP6 in a panel, everything is 1."""
    w = np.zeros(len(RUNS))
    for ice_sheet in ("AIS", "GIS"):
        m = valid & (_ICE == ice_sheet)
        ism = m & IS_ISMIP6
        n_ism = ism.sum()
        typical = max(1.0, n_ism / max(1, len(set(_CONFIG[ism])))) if n_ism else None
        w[ism] = 1.0
        for pub in set(_PUB[m & ~IS_ISMIP6]):
            sel = m & (_PUB == pub)
            w[sel] = typical / sel.sum() if typical else 1.0
    return w


def weighted_quantiles(values, weights, qs):
    values = np.asarray(values, dtype=float)
    weights = np.asarray(weights, dtype=float)
    ok = np.isfinite(values) & (weights > 0)
    values, weights = values[ok], weights[ok]
    if len(values) == 0:
        return np.full(len(qs), np.nan)
    if len(values) == 1:
        return np.full(len(qs), values[0])
    order = np.argsort(values)
    values, weights = values[order], weights[order]
    cdf = (np.cumsum(weights) - 0.5 * weights) / weights.sum()
    return np.interp(qs, cdf, values)


def kde_curve(values, weights, xs):
    """Weighted Gaussian KDE normalized to a peak of 1 (each curve is
    self-normalized -- see the user's 2026-10-01 decision); flat if
    degenerate."""
    if len(values) < 2 or np.std(values) == 0:
        return np.zeros_like(xs)
    try:
        dens = scipy.stats.gaussian_kde(values, weights=weights)(xs)
    except np.linalg.LinAlgError:
        return np.zeros_like(xs)
    peak = dens.max()
    return dens / peak if peak > 0 else dens


def category_masks(valid, ice_sheet, dim):
    """[(category, bool mask)] for runs valid in this panel; one pooled
    entry when dim is None."""
    m = valid & (_ICE == ice_sheet)
    if dim is None:
        return [("All simulations", m)] if m.any() else []
    col = RUNS[dim].to_numpy()
    cats = set(col[m])
    # Studies in their display order (ISMIP6, then by date, emulators last);
    # reviewed class vocabularies in their natural order (CATEGORY_ORDER);
    # anything else alphabetically.
    if dim == "publication":
        order = [c for c in SOURCE_LABELS if c in cats]
    else:
        known = [c for c in CATEGORY_ORDER.get(dim, []) if c in cats]
        order = known + sorted(c for c in cats if c not in known)
    return [(c, m & (col == c)) for c in order]


# ── time series ───────────────────────────────────────────────────────────

TS_PAD_YEARS = 6
TS_QUANTILES = (0.05, 0.25, 0.5, 0.75, 0.95)


TS_END_YEAR = 2101  # the state at the end of 2100 (1 January 2101)


def timeseries(valid, ice_sheet, dim, lo, hi, ctrl=DEFAULT_CTRL):
    """Per category: years and weighted 5/25/50/75/95 % of cumulative change
    rebased to 0 at `lo`, for every year with data through TS_END_YEAR (the
    figure opens on [lo - 6, hi + 6] and the rest is there to pan to). A run with no value at
    `lo` but one at `lo + 1` is rebased there instead -- the same one-year
    fallback change_2015_2100 uses; runs with neither are left out. (Edwards
    2021 Greenland starts from its zero at 2016, the end of 2015, so it uses
    the fallback when `lo` is 2015.)"""
    years = np.arange(YEAR_GRID[0], TS_END_YEAR + 1)
    cols = years - YEAR_GRID[0]
    cum = CUM[ctrl]
    base = cum[:, lo - YEAR_GRID[0]].copy()
    missing = ~np.isfinite(base)
    base[missing] = cum[missing, lo + 1 - YEAR_GRID[0]]
    ok = valid & np.isfinite(base)
    w = run_weights(ok)
    out = []
    for cat, m in category_masks(ok, ice_sheet, dim):
        sub = cum[m][:, cols] - base[m][:, None]
        q = np.full((len(TS_QUANTILES), len(years)), np.nan)
        n = np.isfinite(sub).sum(axis=0)
        for j in range(len(years)):
            if n[j]:
                q[:, j] = weighted_quantiles(sub[:, j], w[m], TS_QUANTILES)
        out.append({"category": cat, "years": years, "q": q, "n_runs": int(m.sum())})
    return out


def imbie_timeseries(ice_sheet, lo, hi, obs=DEFAULT_OBS):
    """IMBIE's whole record, as cumulative change rebased to 0 at Jan `lo`, with 1-sigma
    uncertainty of that change. IMBIE accumulates its cumulative uncertainty
    in quadrature (checked: the file's end value matches annual errors summed
    in quadrature), so the uncertainty of change since `lo` is
    sqrt(|U(t)^2 - U(lo)^2|)."""
    d = IMBIE[obs][ice_sheet]
    at0 = np.flatnonzero(d["year"] == lo)
    if not len(at0):
        return None
    i = at0[0]
    return {
        "years": d["year"],
        "value": d["mass"] - d["mass"][i],
        "sigma": np.sqrt(np.abs(d["sigma"] ** 2 - d["sigma"][i] ** 2)),
    }


# ── 2100 ──────────────────────────────────────────────────────────────────

# The change over 2015-2100 is the state at the end of 2100 (Year 2101 on the
# app's 1-January axis) minus the state at the start of 2015 (Year 2015).
END_YEAR = 2101
# A run whose archived output stops short uses its last state among these,
# in this order: some ISMIP6 Antarctic projections stop at Year 2100, and ten
# Seroussi 2020 runs (UCIJPL ISSM, UTAS ElmerIce: projections that begin with
# a copy of the 2015 state) at Year 2099. Kept rather than dropped (user
# decision 2026-12-03), so those runs' "2015-2100" change is one or two
# years short.
END_YEARS = (END_YEAR, END_YEAR - 1, END_YEAR - 2)


def end_columns(*cums):
    """Per row, the YEAR_GRID column of its end: the first of END_YEARS with
    a value in every matrix given (so a run's end is the same with the
    control kept or removed), or -1 if none."""
    col = np.full(cums[0].shape[0], -1)
    for y in reversed(END_YEARS):
        c = y - YEAR_GRID[0]
        ok = np.logical_and.reduce([np.isfinite(m[:, c]) for m in cums])
        col[ok] = c
    return col


def end_minus_start(cum, end_col=None):
    """Per-row change over 2015-2100 from an (n x YEAR_GRID) cumulative
    matrix: the state at the row's end (end_columns: Year 2101, else 2100,
    else 2099) minus the state at Year 2015, or at 2016 for a series without
    a 2015 value. NaN where there is no end or no start."""
    if end_col is None:
        end_col = end_columns(cum)
    end = np.where(end_col >= 0, cum[np.arange(len(cum)), np.maximum(end_col, 0)], np.nan).astype(float)
    base = cum[:, proj_start - YEAR_GRID[0]].astype(float)
    missing = ~np.isfinite(base)
    base[missing] = cum[missing, proj_start + 1 - YEAR_GRID[0]]
    return end - base


# Each run's end, the same for both toggle values, so the toggle changes the
# control alone, never the end year. (ULB fETISh's minus-control files end at
# 2100 while its raw files reach 2101, so both of its views end at 2100.)
_END_COL = end_columns(*(CUM[c] for c in CTRL_OPTIONS))
END_OF_RUN = np.where(_END_COL >= 0, _END_COL + YEAR_GRID[0], -1)  # Year each run's 2100 change ends at


def change_2015_2100(ctrl=DEFAULT_CTRL):
    """Per-run change over 2015-2100 (Gt; end_minus_start), NaN where
    unavailable, with control runs removed or kept (`ctrl`). Edwards 2021's
    Antarctic samples start from their zero at 2015; its Greenland samples
    from their zero at 2016 (the end of 2015), through the start fallback."""
    return end_minus_start(CUM[ctrl], _END_COL)


# One array per toggle value: CHANGE_2100[ctrl].
CHANGE_2100 = {c: change_2015_2100(c) for c in CTRL_OPTIONS}


# ── simulations that match observations ───────────────────────────────────

def obs_match(valid, lo, hi, obs, tol_frac, ctrl=DEFAULT_CTRL):
    """Runs whose rate over the years lo..hi (run_rates) lies within +/- tol_frac x |observed
    rate| of the IMBIE rate for their ice sheet (a fraction, not an absolute
    tolerance, so one setting suits Antarctica and Greenland, whose rates
    differ about twofold). Returns (bool mask over RUNS, {ice sheet:
    (observed rate, lower bound, upper bound)} in Gt/yr)."""
    rates = run_rates(lo, hi, ctrl)
    keep = np.zeros(len(RUNS), dtype=bool)
    bounds = {}
    for ice_sheet in ("AIS", "GIS"):
        r_obs = imbie_rate(ice_sheet, lo, hi, obs)[0]
        tol = tol_frac * abs(r_obs)
        bounds[ice_sheet] = (r_obs, r_obs - tol, r_obs + tol)
        m = valid & (_ICE == ice_sheet) & np.isfinite(rates)
        keep[m] = np.abs(rates[m] - r_obs) <= tol
    return keep, bounds


# ── bias & ANOVA ──────────────────────────────────────────────────────────

def bias(valid, lo, hi, obs=DEFAULT_OBS, area_normalized=False, ctrl=DEFAULT_CTRL):
    """Run rate minus the IMBIE rate for the run's ice sheet (Gt/yr), or
    per unit area (mm/yr water equivalent: 1 Gt/yr / area[m^2] * 1e12 ==
    mm/yr w.e.) so AIS and GIS can be pooled."""
    rates = run_rates(lo, hi, ctrl)
    b = np.full(len(RUNS), np.nan)
    for ice_sheet in ("AIS", "GIS"):
        m = valid & (_ICE == ice_sheet)
        b[m] = rates[m] - imbie_rate(ice_sheet, lo, hi, obs)[0]
        if area_normalized:
            b[m] *= 1e12 / ICE_SHEET_AREA_M2[ice_sheet]
    return b


def _design(cols, levels):
    """Treatment-coded dummies for each categorical column."""
    blocks = []
    for col, lv in zip(cols, levels):
        blocks.append(np.column_stack([(col == l).astype(float) for l in lv[1:]]) if len(lv) > 1 else
                      np.zeros((len(col), 0)))
    return blocks


def _wls_rss(X, y, sw):
    Xw, yw = X * sw[:, None], y * sw
    beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    r = yw - Xw @ beta
    return float(r @ r), int(np.linalg.matrix_rank(Xw))


def anova(y, w, factors):
    """Weighted (WLS) ANOVA of y on categorical factors.

    Returns (one_way, combined):
      one_way  -- per factor, fit alone: R^2, F, p, n categories (sorted by R^2)
      combined -- all factors together, Type II (drop-one-term) SS, df, F, p,
                  plus the model's R^2. With main effects only, Type II equals
                  the drop-one-term comparison, as in statsmodels' anova_lm.
    """
    ok = np.isfinite(y) & (w > 0)
    y, w = y[ok], w[ok]
    factors = {k: np.asarray(v)[ok] for k, v in factors.items()}
    factors = {k: v for k, v in factors.items() if len(set(v)) >= 2}
    n = len(y)
    sw = np.sqrt(w)
    ones = np.ones((n, 1))
    ybar = np.average(y, weights=w)
    tss = float(np.sum(w * (y - ybar) ** 2))

    one_way = []
    for k, col in factors.items():
        lv = sorted(set(col))
        X = np.hstack([ones] + _design([col], [lv]))
        rss, rank = _wls_rss(X, y, sw)
        df_m, df_r = rank - 1, n - rank
        if df_m < 1 or df_r < 1 or tss == 0:
            continue
        f = ((tss - rss) / df_m) / (rss / df_r)
        one_way.append({"characteristic": k, "r2": 1 - rss / tss, "F": f,
                        "p": float(scipy.stats.f.sf(f, df_m, df_r)), "n_categories": len(lv), "n": n})
    one_way.sort(key=lambda r: -r["r2"])

    combined = {"terms": [], "r2": np.nan, "n": n}
    if factors and tss > 0:
        keys = list(factors)
        levels = [sorted(set(factors[k])) for k in keys]
        blocks = _design([factors[k] for k in keys], levels)
        X_full = np.hstack([ones] + blocks)
        rss_full, rank_full = _wls_rss(X_full, y, sw)
        df_r = n - rank_full
        combined["r2"] = 1 - rss_full / tss
        for i, k in enumerate(keys):
            X_red = np.hstack([ones] + [b for j, b in enumerate(blocks) if j != i])
            rss_red, rank_red = _wls_rss(X_red, y, sw)
            df_t = rank_full - rank_red
            if df_t < 1 or df_r < 1:
                combined["terms"].append({"characteristic": k, "SS": 0.0, "df": 0, "F": np.nan, "p": np.nan})
                continue
            ss = rss_red - rss_full
            f = (ss / df_t) / (rss_full / df_r)
            combined["terms"].append({"characteristic": k, "SS": ss, "df": df_t, "F": f,
                                      "p": float(scipy.stats.f.sf(f, df_t, df_r))})
    return one_way, combined


def low_bias_enrichment(b, w, col, frac=0.10):
    """For the `frac` lowest-|bias| runs (by weight), each category's
    weighted share among them vs. its weighted share overall."""
    ok = np.isfinite(b) & (w > 0)
    b, w, col = np.abs(b[ok]), w[ok], np.asarray(col)[ok]
    if len(b) == 0:
        return [], np.nan
    cut = weighted_quantiles(b, w, [frac])[0]
    top = b <= cut
    rows = []
    for c in sorted(set(col)):
        m = col == c
        rows.append({"category": c,
                     "share_low_bias": w[m & top].sum() / w[top].sum(),
                     "share_all": w[m].sum() / w.sum()})
    return rows, cut
