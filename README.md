# Ice Sheet Simulation Explorer

> This tool was only possible through the use of AI. I've done my best to personally double and triple check the outputs of this tool, and review some of the key pieces of code, but that hasn't been possible in every instance. As such, I invite your critical eye as well.  I encourage you to review or clone the code and examine the results, and I welcome all feedback, through git, email, phone, etc.  I hope you find the tool constructive and useful. Thanks for coming and having a look.  - Tim

**How do simulations of ice sheet mass loss compare with observations?**

This repository holds an interactive web app and an accompanying Jupyter notebook. Both compare published
simulations of the Antarctic and Greenland ice sheets with satellite observations of their mass loss. The
simulations come from ISMIP6 and several other ensembles; the observations are the IMBIE assessments.

The tool is meant for **user-motivated investigation**. Choose the studies, time windows and modeling
characteristics you're curious about, and see how each choice changes the comparison. The goal is to help
build intuition for, and understanding of, ice sheet modeling: which simulations reproduce recent observed
mass loss, what the best-matching simulations have in common, and how today's agreement (or disagreement)
relates to projections for 2100.

**Live app:** https://ice-sheet-simulation-explorer.onrender.com/
(on Render's free tier, so the first visit after a quiet spell can take a minute to wake up).

## The web app

The app (`dash_app/`) is a single scrolling page with shared controls in a sidebar:

- **Averaging window:** the years over which rates and bias are computed. Time series are zeroed at the
  window's start.
- **Simulation studies:** which ensembles to include (listed under [Data](#data)), in two groups.
  "Physics-based models" lists the ISMIP6 ensembles first, then the other ice sheet model studies by publication
  date. "Emulations and syntheses" lists the Edwards et al. (2021) emulator results and the IPCC AR6 assessed
  projections, which aren't runs of an ice sheet model.
- **Group by:** split every plot by study, ice sheet model, initialization, sliding law, stress balance,
  resolution (finest grid), ocean forcing, ocean sensitivity, climate scenario, GCM or regional climate model. You can optionally pool
  similar RCP and SSP scenarios into "composite" scenarios. The metadata behind these groupings is in
  `dash_app/metadata/`, as a models file and an experiments file per study, with each source's own
  description beside the encoded value (see `dash_app/metadata/README.md`). Every ice sheet model study has
  been reviewed against its paper and the wider literature (Seroussi et al. 2020 and 2024; Goelzer et al. 2020
  and 2025; Payne et al. 2021; Golledge et al. 2019; DeConto and Pollard 2016; DeConto et al. 2021; Coulon et al. 2024; Rahlves et al. 2025; Aschwanden et
  al. 2019). The Edwards et al. (2021) emulator and the IPCC AR6 assessment have no ice sheet model physics to
  classify, so they are marked "Not applicable".
- **Units:** Gt of ice, or mm of sea-level equivalent.
- **Observations:** IMBIE3 (through 2023) or IMBIE2 (through 2020).
- **Control runs:** "No control subtracted" (the default) shows every study with its model drift included,
  like the observations. "Control run subtracted, as published" shows Seroussi et al. 2020, Goelzer et al. 2020,
  Payne et al. 2021 and Golledge et al. 2019 as their authors present them, with each run's unforced control run
  subtracted to remove model drift. Seroussi et al. 2024, Coulon et al. 2024, Rahlves et al. 2025 and Goelzer et
  al. 2025 don't subtract one, and DeConto and Pollard 2016, DeConto et al. 2021, Aschwanden et al. 2019,
  Edwards et al. 2021 and AR6 have none; these are the same either way.

**Time axis.** Every series is placed so that a value at year *t* is the ice mass on 1 January of *t*, as
for the IMBIE observations, so each year of simulation is compared with the same year of observation. A
window of years *a*–*b* therefore runs from 1 January *a* to the end of December *b*: the simulations' states
at *a* through *b* + 1, and IMBIE's monthly values from January *a* through December *b*. The end of 2100 is
2101, the last point kept for any study.

It has four sections:

1. **Rates of mass change:** the distribution of each simulation's average rate over the window, against
   the observed rate and its ±2σ uncertainty.
2. **Mass change through time:** median and 25–75% / 5–95% ranges of cumulative mass change, against
   the IMBIE observations. The plot covers the averaging window plus six years either side.
3. **Mass change by 2100:** the spread of projected 2015–2100 change for each group: the state at the end
   of 2100 minus the state on 1 January 2015. A simulation whose archived output stops at 1 January 2100 (or,
   for ten Seroussi et al. 2020 runs, 1 January 2099) uses that as its end, and one that starts at 1 January
   2016 uses that as its start.
4. **What drives bias?** Bias is a simulation's rate minus the observed rate. This section uses a weighted
   ANOVA to show how much of the spread in bias each modeling characteristic explains. It also shows the
   bias by category, and which characteristics are over-represented among the best-matching 10% of
   simulations. Simulations with imposed ice-shelf collapse are left out of this section: ISMIP6-Antarctica
   exp11 and exp12, Seroussi et al. 2024's collapse experiments, and Edwards et al. 2021 Antarctic samples
   with the emulator's collapse switch on in any region (2,640 of the 3,000 Main samples and every Risk
   Averse sample).

Large ensembles are weighted so that each study counts about as much as one ISMIP6 model configuration
(one group/model pair of Seroussi et al. 2020 or Goelzer et al. 2020; each model version counts on its own).
Seroussi et al. 2024 and Payne et al. 2021 (each ice sheet) are weighted as one study each. That
keeps a 3,000-member emulator ensemble from swamping the dozen or so modeling groups behind each ISMIP6
ensemble.

### Comparing your own ensemble

Click **"+ Add your own ensemble"** in the sidebar to upload a CSV of your own simulations and see them
beside the published ones. The first column is the year (a value at year *t* is the mass on 1 January of
*t*, so 2101 is the end of 2100), and each other column is one simulation holding
cumulative **ice mass above flotation** (or its change) **in Gt**, with mass loss negative. Values are
read as Gt with no conversion, so convert first: `limnsw` and `limaf` are in kg (÷ 10¹²), `ivaf` is in m³
(× ice density ÷ 10¹²), and sea-level equivalents are in m (× −362,500). An upload with values above 10⁸ is
rejected as almost certainly kg:

```
year,exp01,exp02,exp03
2015,0.0,0.0,0.0
2016,-231.4,-198.7,-260.2
...
```

**Use mass above flotation, not total ice mass.** Changes in floating ice shelves don't change sea level,
and IMBIE's observations of grounded ice don't see them, so they must be left out. Every study in the tool is
compared this way. Which variable to use depends on your model output:

| | ISMIP6-style output | ISMIP7-style output |
|---|---|---|
| **Use** | Ice volume above flotation, `ivaf` (m³), × your model's ice density `rhoi` (kg/m³), ÷ 10¹² → Gt. Equivalently `limaf` (kg; as in the ISMIP6-Greenland recalculated scalars, where `limaf` = `ivaf` × `rhoi`), or `limnsw` (kg) from your own scalar submission, ÷ 10¹² → Gt. | `limnsw` (kg), "land ice mass not displacing seawater", ÷ 10¹² → Gt. The ISMIP7 scalar-processing tool computes it as Σ max(H − h<sub>f</sub>, 0) × cell area × ρ<sub>ice</sub>, i.e. volume above flotation × your model's ice density. |
| **Or, from sea-level contribution** | `sle` (m sea-level equivalent, as in the ISMIP6-Greenland recalculated scalars) × −362,500 Gt per m. Those files derive `sle` from `limaf` with an ocean area of 3.625 × 10¹⁴ m² and fresh-water density, i.e. 362.5 Gt per mm. (The ISMIP6-Antarctica computed scalars have no `sle`; use `ivaf` × `rhoi`.) | `slvaf` (m sea-level equivalent, from the ISMIP7 scalar-processing tool) × −362,500 Gt per m; it is derived from volume above flotation with the same 3.625 × 10¹⁴ m² ocean area. Avoid `slg20` and `sla20` here: they add bedrock and density corrections the other studies don't include. |
| **Don't use** | Total ice volume or mass, `ivol` or `lim`, or summed thickness `lithk`: these include floating ice shelves. Grounded mass `limgr` also counts grounded ice below flotation, which doesn't change sea level. | Total ice mass `lim`, or summed thickness `lithk`: these include floating ice shelves. |

A constant offset doesn't matter: the tool zeroes every series at the start of the averaging window.
If you sum gridded thickness yourself instead, include only grounded ice above flotation, as above; masking
to grounded ice alone isn't enough, because grounded ice below flotation doesn't change sea level either.

After uploading, choose whether the simulations are of Antarctica or Greenland. Uploads stay in your
browser tab; they are not stored on the server or shared with other visitors. A deliberately fake example
to try is in [`dash_app/test_user_ensembles/test_user_ensemble.csv`](dash_app/test_user_ensembles/test_user_ensemble.csv)
(upload it as Greenland).

### Running the app locally

```bash
cd dash_app
pip install -r requirements.txt
python app.py              # then open http://localhost:8050
```

All the data the app needs are bundled in `dash_app/data/`, so no downloads happen at startup.

## The notebook

`exploring_fits/analyze_slr_predictions_interactive.ipynb` is the longer-form companion to the app,
and where most of the analysis was first developed. It:

- loads the ISMIP6 projections and IMBIE observations;
- reproduces and extends the figures of Aschwanden et al. (2021);
- includes interactive versions of the rate comparison, with the app's control-run toggle and study weighting;
- fits ANOVA and regression models of simulation misfit against model characteristics;
- compares the full-century Edwards et al. (2021) emulator projections with ISMIP6, checked against the
  paper's own published 2100 values.

The loaders it uses are in `utilities/`. They download the external datasets on first use and cache them
locally. The notebook needs a recent scientific Python stack: numpy, pandas, scipy, matplotlib, seaborn,
plotly, statsmodels, xarray, netCDF4, h5py, requests and ipywidgets.

## Data

| In the app | Source |
|---|---|
| Seroussi 2020 (ISMIP6 AIS) | Seroussi et al. (2020), *The Cryosphere* 14, 3033–3070, https://doi.org/10.5194/tc-14-3033-2020; computed scalars from https://doi.org/10.5281/zenodo.3940766, each projection joined to its historical run. "Control run subtracted, as published" uses the archive's minus-control series, as in the paper; "No control subtracted" (the default) the raw runs |
| Goelzer 2020 (ISMIP6 GIS) | Goelzer et al. (2020), *The Cryosphere* 14, 3071–3096, https://doi.org/10.5194/tc-14-3071-2020; scalars from https://doi.org/10.5281/zenodo.3939037, each projection joined to its historical run. "Control run subtracted, as published" uses the archive's control-removed ("cr") series, as in the paper; "No control subtracted" (the default) adds the control back |
| DeConto & Pollard 2016 | DeConto & Pollard (2016), *Nature* 531, 591–597, https://doi.org/10.1038/nature17145; time series from Data Set S1 of Kopp et al. (2017), *Earth's Future* 5, 1217–1233, https://doi.org/10.1002/2017EF000663 (CC BY-NC-ND 4.0; bundled unmodified). The 29-member ensemble with DP16's ocean-temperature correction (the "(BC)" rows: +3 °C in the Amundsen and Bellingshausen seas), i.e. DP16 as published; decadal values interpolated to annual |
| Golledge 2019 (AIS / GIS) | Golledge et al. (2019), *Nature* 566, 65–72, https://doi.org/10.1038/s41586-019-0889-9; the author's OSF project https://osf.io/3edxf/ (no licence stated): the 8 Figure 2 series (RCP4.5/8.5, with and without meltwater feedback), published control-subtracted, as shown with "Control run subtracted, as published"; for "No control subtracted" (the default), the control's mass above flotation (from the OSF control runs) is added back; 5-yearly values interpolated to annual |
| Aschwanden 2019 | Aschwanden et al. (2019), *Science Advances* 5, eaav9396, https://doi.org/10.1126/sciadv.aav9396; ensemble as archived with Aschwanden & Brinkerhoff (2022), https://doi.org/10.18739/A2KW57K4R |
| DeConto 2021 | DeConto et al. (2021), *Nature* 593, 83–89, https://doi.org/10.1038/s41586-021-03427-0; runs from the paper's Figure 1 source data (+1.5 °C, +2 °C, +3 °C and RCP8.5): the 109-member calibrated ensemble, whose members were selected partly by matching IMBIE's 1992–2017 Antarctic mass change |
| Payne 2021 (ISMIP6 AIS / GIS, CMIP6) | Payne et al. (2021), *GRL* 48, e2020GL091741, https://doi.org/10.1029/2020GL091741; ISMIP6 runs forced by CMIP6 ESMs from https://doi.org/10.5281/zenodo.4498331 (CC BY 4.0), published control-subtracted, as shown with "Control run subtracted, as published"; for "No control subtracted" (the default), each configuration's control run (from the Seroussi 2020 and Goelzer 2020 archives) is added back; historical runs joined; each ice sheet weighted as one study |
| Coulon 2024 | Coulon et al. (2024), *The Cryosphere* 18, 653, https://doi.org/10.5194/tc-18-653-2024; runs from the Zenodo archive (https://doi.org/10.5281/zenodo.8398771): all 100 members, unweighted, 1950–2014 hindcast joined to the SSP5-8.5 projection |
| Seroussi 2024 (ISMIP6 AIS 2300) | Seroussi et al. (2024), *Earth's Future* 12, e2024EF004561, https://doi.org/10.1029/2024EF004561; ISMIP6 Antarctica 2300 scalars from https://doi.org/10.5281/zenodo.10528582 (CC BY 4.0), 2015–2100 with each model's historical run; 43 model configurations, weighted as one study; no control subtracted (as in the paper) |
| Rahlves 2025 | Rahlves et al. (2025), *The Cryosphere* 19, 1205, https://doi.org/10.5194/tc-19-1205-2025; runs from the NIRD archive (https://doi.org/10.11582/2024.00128) at 4 km: the ERA5-init and ESM-init branches (two model configurations), each historical run joined to its projections; control runs not included |
| Goelzer 2025 (PROTECT GIS) | Goelzer et al. (2025), *The Cryosphere* 19, 6887, https://doi.org/10.5194/tc-19-6887-2025 |
| Edwards 2021 (AIS Main, AIS Risk Averse, GIS) | Edwards et al. (2021), *Nature* 593, 74–82, https://doi.org/10.1038/s41586-021-03302-y; samples from https://github.com/tamsinedwards/emulandice |
| IPCC AR6 (AIS med. conf., AIS low conf., GIS med. conf., GIS low conf.) | Fox-Kemper et al. (2021), IPCC AR6 WG1 Chapter 9; data: Garner et al. (2021), IPCC AR6 Sea Level Projections, https://doi.org/10.5281/zenodo.5914710 (CC-BY-4.0). Medium-confidence projections (all five SSPs) and low-confidence projections (SSP1-2.6 and SSP5-8.5, the scenarios Chapter 9 shows; low confidence adds the Bamber et al. 2019 expert judgement and, for Antarctica, DeConto et al. 2021 marine ice cliff instability), each weighted as its own study; each "run" is one percentile path (1st–99th), decadal values interpolated to annual from the 2005 baseline. The 2100 values match Chapter 9 Tables 9.2, 9.3 and 9.9 to the printed precision, except two Antarctic medium-confidence upper tails 0.01 m higher in the data (SSP5-8.5 83rd percentile, SSP1-2.6 95th) |
| IMBIE3 observations | Otosaka et al. (2026), *Scientific Data*, https://doi.org/10.1038/s41597-026-08088-0 |
| IMBIE2 observations | Otosaka et al. (2023), *Earth System Science Data* 15, 1597, https://doi.org/10.5194/essd-15-1597-2023 |

**All simulated mass changes are ice mass above flotation**, the part of an ice sheet that changes sea level
and that IMBIE's grounded-ice observations track. For Seroussi et al. (2020), Goelzer et al. (2020), Payne et al.
(2021, Greenland) and Goelzer et al. (2025), mass is ice volume above flotation (`ivaf`) × each model's own ice
density (`rhoi`, 900–918 kg/m³). Seroussi et al. (2024) archives `ivaf` already in Gt, and Payne et al. (2021,
Antarctica) archives `limnsw`, land ice mass not displacing seawater, in Gt. Rahlves et al. (2025) provides mass
above flotation directly. The studies published as sea-level contributions (Coulon, Edwards, DeConto,
Golledge, IPCC AR6) are converted to mass at 362.5 Gt per mm, the same factor used by ISMIP6 and IMBIE. Aschwanden
et al. (2019) provides cumulative mass that its authors convert to sea level at the same factor.

`utilities/external_sources.py` documents how each external dataset was obtained and processed, and
the choices made along the way. If you use results from this tool, please cite the original studies
above.

## Simulation metadata: please check it

The comparisons in this tool are only as good as the metadata attached to each simulation: which ice sheet
model, initialization, sliding law, stress balance, resolution, climate model, scenario and ocean forcing
it used. Getting these right means reading each study closely and making judgment calls, and mistakes are
easy to make. **Please review and double-check these encodings**, especially for any model or study you
know well.

All of it is in plain CSV files in [`dash_app/metadata/`](dash_app/metadata/), with no metadata
hard-coded anywhere else:

- `dash_app/metadata/<Study>_models.csv`: one row per model configuration. For each characteristic, the
  source's own description (quoted where possible) and where it comes from sit beside the value the app
  encodes, with notes on any ambiguity.
- `dash_app/metadata/<Study>_experiments.csv`: one row per experiment, transcribed from the study.
- `dash_app/metadata/encoding_rules.csv`: every allowed encoded value and the rule that assigns it.
- `dash_app/metadata/experiment_columns.csv`: how each experiments column is used.

[`dash_app/metadata/README.md`](dash_app/metadata/README.md) explains how to read them, and the review
reports in [`docs/metadata_review/`](docs/metadata_review/) give the sources and reasoning behind each
encoding decision. Every ice sheet model study's files have been reviewed against its paper and the wider
literature: ISMIP6-Antarctica (`Seroussi2020_*.csv`), ISMIP6-Greenland (`Goelzer2020_*.csv`), ISMIP6
Antarctica 2300 (`Seroussi2024_*.csv`), ISMIP6 CMIP6-forced runs (`Payne2021_*.csv`), Golledge et al. 2019 (`Golledge2019_*.csv`), PROTECT Greenland (`Goelzer2025_*.csv`), DeConto & Pollard 2016
(`DeConto2016_*.csv`), DeConto et al. 2021 (`DeConto2021_*.csv`), Coulon et al. 2024 (`Coulon2024_*.csv`),
Rahlves et al. 2025 (`Rahlves2025_*.csv`) and Aschwanden et al. 2019 (`Aschwanden2019_*.csv`). If you find an encoding you disagree with, please
[open an issue](https://github.com/tbartholomaus/ice_sheet_simulation_explorer/issues) naming the file,
the row and your source.

## Repository layout

```
dash_app/        the web app: app.py (layout + callbacks), data.py, analysis.py, figures.py,
                 user_data.py, assets/, and the bundled data/
dash_app/metadata/  the simulation metadata: a models and an experiments CSV per study, plus the
                 encoding rules (read by metadata.py, shared by the app and the notebook)
docs/metadata_review/  one review report per reviewed study: sources, discrepancies, decisions
exploring_fits/  the notebook and the ISMIP6 files it reads
utilities/       data loaders shared by the notebook (and used to build dash_app/data/)
```

## Acknowledgments

This project began as, and was inspired by, Andy Aschwanden's
[ismip6-ipcc](https://github.com/aaschwanden/ismip6-ipcc) repository and its analysis of ISMIP6
projections for Aschwanden et al. (2021, *The Cryosphere*). Thanks also to the ISMIP6, IMBIE and
individual modeling teams whose openly archived results make this kind of comparison possible.

The app and much of the analysis code were developed with the help of Claude, Anthropic's AI assistant.
Tim Bartholomaus (University of Idaho) directed the work and takes responsibility for any errors in the
code or its results.

## Suggestions and corrections

Suggestions for new features, additional datasets, and corrections of any kind (including to the
simulation metadata in `dash_app/metadata/`) are very welcome. Please
[open an issue](https://github.com/tbartholomaus/ice_sheet_simulation_explorer/issues) or contact Tim
Bartholomaus.

## License

GNU General Public License v3.0. See [LICENSE](LICENSE).
