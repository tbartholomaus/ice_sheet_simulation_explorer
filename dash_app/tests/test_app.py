"""The note under "Mass change by 2100" about runs left out of it."""

import numpy as np

import analysis as A
import app as APP
from data import DEFAULT_OBS, RUNS

GOELZER2025 = "Goelzer 2025 (PROTECT GIS)"


def _note(sources, match_on=(), years=(2015, 2023), tol_pct=25):
    return APP._change2100(list(years), list(sources), "publication", "gt", DEFAULT_OBS, [], None,
                           list(match_on), tol_pct, "kept")[2]


def test_only_bundled_run_without_a_2100_change_is_the_short_goelzer2025_run():
    # Its archived projection stops at 2085 (70 values instead of 86).
    for ctrl in A.CHANGE_2100:
        short = np.flatnonzero(~np.isfinite(A.CHANGE_2100[ctrl]))
        assert len(short) == 1
        r = RUNS.iloc[short[0]]
        assert (r["publication"], r["model"], r["exp"]) == (
            GOELZER2025, "CISM02-MAR39-p50", "UKESM1-0-LL-Robin_ssp585_MARv3.9_p25")


def test_note_names_the_short_run_only_beside_its_own_study():
    assert _note([GOELZER2025]) == f"Omitted (simulation ends before 2099): 1 of 1270 {GOELZER2025} runs."
    assert _note(["Goelzer 2020 (ISMIP6 GIS)", "Seroussi 2020 (ISMIP6 AIS)"]) is None


def test_note_follows_the_observation_filter():
    # 2015-2023 at 5 %: the short run's rate (-180 Gt/yr) misses IMBIE3's -220, so it
    # wouldn't have been drawn and isn't mentioned; 2000-2010 at 5 % it matches.
    assert _note([GOELZER2025], ["on"], (2015, 2023), 5) is None
    assert _note([GOELZER2025], ["on"], (2000, 2010), 5).startswith("Omitted (simulation ends before 2099): 1 of ")


def test_each_study_name_links_to_its_paper_in_a_new_tab():
    from data import SOURCE_LABELS, SOURCE_URL
    links = {}
    for opt in APP._source_options():
        if opt["value"].startswith("__heading_"):
            continue
        swatch, name = opt["label"].children
        assert "swatch" in swatch.className
        links[opt["value"]] = name
    assert set(links) == set(SOURCE_LABELS)
    for s, a in links.items():
        assert (a.children, a.href, a.target) == (s, SOURCE_URL[s], "_blank")
        assert a.href.startswith("https://doi.org/10.")
