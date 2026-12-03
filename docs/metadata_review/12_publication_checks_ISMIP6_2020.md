# Check: the app's ISMIP6 2020 results against the published papers (2026-12-03)

The app's per-run 2015–2100 changes, with the control subtracted, were compared with the numbers published in
Goelzer et al. (2020) and Seroussi et al. (2020). Sea level uses 1 mm SLE = 362.5 Gt throughout.

## Goelzer et al. 2020 (ISMIP6 Greenland): matches

- **Table B1, per run:** all 165 runs match within ±0.05 mm, the table's rounding.
  - With the control kept, each run matches the paper's value plus ctrl_proj within ±0.08 mm.
- **RCP8.5:** 89.5 mm, 2σ 50 (n = 144). The paper gives 90 ± 50 mm.
- **RCP2.6:** 31.7 mm, 2σ 17 (n = 21). The paper gives 32 ± 17 mm.
- **Per-experiment means:** match the Table B1 "Mean" row (largest gap: exp10, 97.5 vs 97.4).
- **Fig. 9 ocean-sensitivity runs:** low 97.5 and high 116.2 mm, against the paper's 97 and 116 (n = 18).
  - The paper's medium value, 101, is the exp05 mean over all 21 models (101.4). The 18-model subset gives 104.8.

## Seroussi et al. 2020 (ISMIP6 Antarctica): matches, with three caveats

| Published statistic | Paper | App |
|---|---|---|
| HadGEM2-ES (expA1 + expA5) | 96 mm, SD 72, n = 15 | 96.6, SD 72.5, n = 14 |
| CCSM4 (exp04 + exp08) | −37 mm, SD 34, n = 21 | −37.3, SD 34.0, n = 20 |
| MIROC-ESM-CHEM (exp02 + exp06) | about 3 mm | 3.3 |
| NorESM1-M RCP8.5 / RCP2.6 | about 25 mm, SD 49 / 37 | 25.7, SD 49.7 / 23.2, SD 37.5 |
| IPSL-CM5A-MR RCP8.5 / RCP2.6 | −33 ± 15 / 1 ± 9 mm | −33.3 ± 14.6 / 0.8 ± 9.4 |
| γ0 median / 95th / 5th percentile (12 models with all three) | 6.9 / 12.0 / −0.7 mm | 6.9 / 12.0 / −0.7 |
| Ice-shelf collapse minus no collapse (14 pairs) | 28 mm | 28.8 |
| PIGL (exp13), largest run | "up to 30 cm" | 29.2 cm |
| PIGL mean, relative to MeanAnt | "12 times larger" | 11.9 times (82.1 vs 6.9 mm) |
| All RCP8.5, range (abstract) | −7.8 to 30.0 cm | −7.6 to 29.2 cm |
| Table B2 ctrl_proj change in mass above flotation | 21 rows | 16 of 21 match to rounding (see 1) |

The two "n" gaps are not data the app has lost. The app loads every run in the Zenodo archive, and the archive
holds 14 HadGEM2-ES and 20 CCSM4 runs. The means still agree.

### Caveat 1: ULB fETISh 16 km and 32 km are labelled the other way round in the paper's tables

- Table B1 (initial state) and Table B2 (control drift) both give, under "ULB_fETISh_16", the values that the
  archive (and therefore the app) has under `fETISh_32km`, and the reverse.
  - **Table B1:** paper 16 km is 2.42 / 2.07 × 10⁷ Gt (ice mass / above flotation). The archive's 32 km is
    2.42 / 2.07; its 16 km is 2.43 / 2.09.
  - **Table B2:** the paper's 32_std drift is +47,080 Gt; the archive's 16 km std drift is +46,698 Gt.
  - **The text** quotes a control-run range up to "46 700 Gt", which is the archive's 16 km std value.
- The paper's Appendix C10 describes only a 16 km grid, so it doesn't say which label is right.
- **Effect on the app:** the runs themselves are right. Only the "resolution" class of the two ULB configurations
  (16 km → >10–20 km, 32 km → >20 km) would be swapped if the archive labels are the wrong ones.
- **Open question for the authors:** which label is right?

### Caveat 2: the last year counted differently (resolved 2026-12-03; see 13_time_axis_2026-12-03.md)

- In the archive, AIS projections are yearly snapshots. Most models' snapshots run 2016.0–2101.0 (86 values);
  JPL1, UCIJPL, ULB and UTAS run 2016.0–2100.0 (85 values). The historical runs end at 2015.0.
- **The paper:** Table B2 is last snapshot minus first projection snapshot. Its ratio to the archive is 1.000 for
  every model except UTAS (0.989) and the tiny ILTS/IMAU1/NCAR-std drifts, which differ by 1–2 Gt.
- **The app:** reads the 2100.0 value and subtracts the 2015.0 (historical-end) value.
  - For the 86-snapshot models, that leaves out the 2101.0 snapshot.
- **Size of the difference:** median 0.6 mm per run; largest 7 mm (ILTS-PIK SICOPOLIS exp13, 211 vs 218 mm).
  Group means move by at most 1.6 mm.

### Caveat 3: a sentence in the paper doesn't agree with itself

- §4.5 says PIGL gives a "12 times larger mean contribution … reaching a mean SLE contribution of 30 mm".
- 12 × 6.9 mm is 83 mm, which is the app's 82 mm.
- So "30 mm" looks like a slip in the paper.
- The abstract's 30.0 cm maximum is 0.8 cm above the largest run in the archive (ULB 32 km exp13: 29.1 cm by
  the paper's own convention). That gap is unexplained.

**Update 2026-12-03.** Every study is now on one time axis (13_time_axis_2026-12-03.md). The 2015–2100 change
ends at Year 2101 (the end of 2100). Goelzer 2020 still matches Table B1 for all 165 runs. Ten Seroussi 2020 runs
(UCIJPL, UTAS) end at 2099 and are kept with that end (user decision). The group means and SDs rechecked in doc 13
move by at most 1.7 mm; for example, HadGEM2-ES is now 98.3 mm, SD 72.8, n = 14. See doc 13.

Scripts and per-run tables from this check were kept in the session scratchpad. They are not part of the
repository.
