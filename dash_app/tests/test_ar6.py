"""The app's IPCC AR6 studies against the numbers printed in AR6 WG1 Chapter 9
(Fox-Kemper et al., 2021): Table 9.9 (median and likely range in 2100, all
SSPs, and the SSP5-8.5 low-confidence column), Table 9.2 (Greenland 5-95%)
and Table 9.3 (Antarctic 5-95%), all in metres relative to 1995-2014.

The released data (Garner et al. 2021, Zenodo) are in whole mm; the chapter
prints metres to two decimals. Two Antarctic medium-confidence upper tails in
the data are 0.01 m above the printed value and are listed in KNOWN_OFF_BY_ONE
rather than silently tolerated (checked 2026-12-16; the data are kept as
released).

Run from dash_app/:  ../.venv/bin/python -m pytest
"""

from decimal import ROUND_HALF_UP, Decimal

import numpy as np
import pytest

from data import CUM, GT_TO_MM_SLE, RUNS, SOURCE_LABELS, YEAR_GRID

AR6 = {("AIS", "medium"): "IPCC AR6 (AIS med. conf.)", ("AIS", "low"): "IPCC AR6 (AIS low conf.)",
       ("GIS", "medium"): "IPCC AR6 (GIS med. conf.)", ("GIS", "low"): "IPCC AR6 (GIS low conf.)"}

# (ice sheet, confidence, SSP) -> {percentile: metres in 2100}, as printed.
CHAPTER9 = {
    # Table 9.9, medium confidence: median (17th-83rd)
    ("GIS", "medium", "SSP1-1.9"): {50: 0.05, 17: 0.00, 83: 0.09},
    ("GIS", "medium", "SSP1-2.6"): {50: 0.06, 17: 0.01, 83: 0.10},
    ("GIS", "medium", "SSP2-4.5"): {50: 0.08, 17: 0.04, 83: 0.13},
    ("GIS", "medium", "SSP3-7.0"): {50: 0.11, 17: 0.07, 83: 0.16},
    ("GIS", "medium", "SSP5-8.5"): {50: 0.13, 17: 0.09, 83: 0.18},
    ("AIS", "medium", "SSP1-1.9"): {50: 0.10, 17: 0.03, 83: 0.25},
    ("AIS", "medium", "SSP1-2.6"): {50: 0.11, 17: 0.03, 83: 0.27},
    ("AIS", "medium", "SSP2-4.5"): {50: 0.11, 17: 0.03, 83: 0.29},
    ("AIS", "medium", "SSP3-7.0"): {50: 0.11, 17: 0.03, 83: 0.31},
    ("AIS", "medium", "SSP5-8.5"): {50: 0.12, 17: 0.03, 83: 0.34},
    # Table 9.9, SSP5-8.5 low confidence: median (17th-83rd of the p-box)
    ("GIS", "low", "SSP5-8.5"): {50: 0.18, 17: 0.09, 83: 0.59},
    ("AIS", "low", "SSP5-8.5"): {50: 0.19, 17: 0.02, 83: 0.56},
}
# Table 9.2 ("This assessment: emulated ISMIP6 total") and Table 9.3 ("This
# assessment: combination of emulated ISMIP6 and LARMIP-2"): [5th, 95th].
for (ice, ssp), (p5, p95) in {("GIS", "SSP1-2.6"): (-0.02, 0.15), ("GIS", "SSP2-4.5"): (0.01, 0.18),
                              ("GIS", "SSP5-8.5"): (0.05, 0.23), ("AIS", "SSP1-2.6"): (-0.01, 0.41),
                              ("AIS", "SSP2-4.5"): (-0.01, 0.46), ("AIS", "SSP5-8.5"): (0.00, 0.57)}.items():
    CHAPTER9[(ice, "medium", ssp)].update({5: p5, 95: p95})

# Where the released data round to 0.01 m above the printed value.
KNOWN_OFF_BY_ONE = {("AIS", "medium", "SSP5-8.5", 83): (0.346, 0.34),
                    ("AIS", "medium", "SSP1-2.6", 95): (0.419, 0.41)}


def _app_2100_m(label, ssp, pct):
    """The app's value for one AR6 percentile path in 2100, in metres SLE."""
    rows = RUNS.index[(RUNS["publication"] == label) & (RUNS["scenario"] == ssp)
                      & RUNS["exp"].str.endswith(f"_p{pct:02d}")]
    assert len(rows) == 1, (label, ssp, pct, len(rows))
    gt = CUM["kept"][rows[0], int(np.flatnonzero(YEAR_GRID == 2100)[0])]
    return float(gt) * GT_TO_MM_SLE / 1000


def _round2(x):
    return float(Decimal(repr(x)).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))


@pytest.mark.parametrize("key", sorted(CHAPTER9))
def test_ar6_2100_matches_chapter9(key):
    ice, conf, ssp = key
    for pct, printed in CHAPTER9[key].items():
        got = _app_2100_m(AR6[(ice, conf)], ssp, pct)
        if (ice, conf, ssp, pct) in KNOWN_OFF_BY_ONE:
            data, chap = KNOWN_OFF_BY_ONE[(ice, conf, ssp, pct)]
            assert (abs(got - data) < 5e-4 and printed == chap), (key, pct, got)
            continue
        # The data are whole mm, so the rounding of an exact half (e.g. 45 mm -> 0.05 m) is half-up.
        assert _round2(round(got, 4)) == printed, (key, pct, got, printed)


def test_ar6_studies_and_scenarios():
    assert all(lab in SOURCE_LABELS for lab in AR6.values())
    assert not {"IPCC AR6 (AIS)", "IPCC AR6 (GIS)"} & set(SOURCE_LABELS)
    expect = {"medium": {"SSP1-1.9", "SSP1-2.6", "SSP2-4.5", "SSP3-7.0", "SSP5-8.5"},
              "low": {"SSP1-2.6", "SSP5-8.5"}}
    for (ice, conf), label in AR6.items():
        r = RUNS[RUNS["publication"] == label]
        assert set(r["ice_sheet"]) == {ice}
        assert set(r["scenario"]) == expect[conf], label
        assert r["exp"].str.contains(f"_{conf}_p").all(), label
        assert len(r) == 99 * len(expect[conf])  # 1st..99th percentile paths


def test_ar6_low_confidence_contains_medium_at_2100():
    """The low-confidence p-box takes the outer edges of its members, medium
    confidence among them, so its likely range can't be narrower."""
    for ice in ("AIS", "GIS"):
        for ssp in ("SSP1-2.6", "SSP5-8.5"):
            lo = [_app_2100_m(AR6[(ice, "low")], ssp, p) for p in (17, 83)]
            md = [_app_2100_m(AR6[(ice, "medium")], ssp, p) for p in (17, 83)]
            assert lo[0] <= md[0] + 1e-9 and lo[1] >= md[1] - 1e-9, (ice, ssp, lo, md)
