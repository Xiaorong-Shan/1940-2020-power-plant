# Supporting figures S1–S9

Use Python 3.11 or later and Ghostscript with the gs executable on the system path. From the si-figures directory, run

```sh
python -m pip install -r requirements.txt
python source/draw_si.py
```

Append figure numbers to render a subset. The default PNG resolution is 450 dpi. Set DPI in the environment to change the preview resolution. Each figure is also written as a vector PDF. The renderer imports the theme from the sibling main-figures/source/draw.py. The nominal width is 7.5 inches. Figures in the manuscript and SI are placed at 6.5 inches.

## Inputs

Place the project inputs in data/. The repository contains the rendering code. The inputs and the document are maintained separately.

| Figure | Files | Interpretation |
| --- | --- | --- |
| S1 | county_contributions.csv, state_contributions.csv and boundary files | County shares of national PWE use a square-root scale capped at 0.15%. The two rankings use uncapped 1990 values. |
| S2 | S2_paths.json.gz | Archived eGRID and NEI comparison marks. CAMPD is on the horizontal axis. |
| S3 | S3_paths.json.gz | Full-sample observed and fitted regional means. Do not substitute the facility holdout predictions. |
| S4 | S4_paths.json.gz | Archived 2002–2024 EPA fuel series. |
| S5 | county_pm25_pop_1940_2020.csv and boundary files | County means for the six historical years use a linear scale with an upper color limit of 8 µg per cubic meter. |
| S6 | facility-attributes-1995-2020-CAMPD.csv and annual-emissions-facility-aggregation-1995-2020-CAMPD.csv | Facility-year generation in MWh, heat input in MMBtu, SO₂ in short tons and a binary control flag. |
| S7 | Figure_S7_values.csv | County poverty groups and the difference between their population-weighted means. |
| S8 | local_100km.csv | All eligible sites and a fixed set of 36 sites, both under the 2005 quadratic calibration. |
| S9 | TableS4_holdout_predictions.csv and the CAMPD annual facility emissions file | Independent holdout evaluation and annual generation-weighted emissions totals. |

The boundary files are boundaries.csv.gz, county_states.csv and state_boundaries_2020_albers.csv.gz. S1 and S5 use the same projection as the main figures.

## What the renderer reproduces

S1 and S5–S9 draw from tabular data. S6 calculates ratios of sums and the first facility value at which cumulative activity weight reaches each quartile. The ribbons describe variation among facilities. They are not confidence intervals.

S2–S4 retain the plotted marks from the earlier SI. The exact plotting tables for that revision were unavailable. The renderer uses vector outlines of the marks, resets the axes using the source scale and applies the common type and color styles. Raster resolution limits the fidelity of outlines. These paths contain no inferred study observations. They reproduce a display and cannot support a new statistical analysis.

The optional command below regenerates the paths from the original embedded PNG files named S2.png, S3.png and S4.png. It requires the ImageMagick convert executable. Use the earlier SI images with their original dimensions.

```sh
python source/archive_layers.py path/to/original_pngs
```

The earlier analytical R scripts remain in the repository. This renderer does not train XGBoost, alter any historical inventory or rerun HyADS.

## Reconcile Figure S6 and Table S6

From the si-figures directory run

```sh
python source/draw_si.py 6
python source/verify_s6.py
```

The renderer calculates the annual curves and the pooled table from the same facility-year rows. The two input files use the original CAMPD column names. The attribute file needs Facility ID, Year, Primary Fuel Type and SO2 Controls. Preserve original row order only when reproducing the former table. The verification script also reverses the unit records and confirms that this leaves the revised flags unchanged.

Using the first unit record per facility-year for fuel and controls reproduces all 25 numerical cells of the earlier table at its printed precision. The previous figure used all units. Combining fuel and control flags across the entire facility-year before a one-to-one join adds 808 facility-years, including 275 with reported controls. It moves another 566 previously retained records into the reporting group. The 8,552 records consist of 4,026 with at least one reported control and 4,526 with none reported. The flags refer to reporting at the facility. A mixed facility is not necessarily fully controlled.

Positive generation and heat input, nonnegative emissions and upper limits of 50 g/kWh for SO₂ and 20 g/kWh for NOₓ reproduce the old and corrected exports. These thresholds are a reproduction choice inferred from records and archived summaries. The original screening script was unavailable. They exclude 39 of 8,591 otherwise eligible observations. This screen is separate from the one used for the prediction models.

Table_S6.csv uses period totals. The percent difference is 100 times the ratio of the reported-control factor to the no-report factor minus 100, before rounding. The earliest period contains 1997–1999, even though some archived filenames and labels begin in 1995. The table gives descriptive differences between groups.

The optional reference checks read the following archived CSV series from reference/.

- coal_annual_emission_factors and coal_period_emission_factors, both original and with the _corrected suffix
- coal_control_status_annual and coal_control_status_by_period
- coal_control_binary_annual_corrected and coal_control_binary_by_period_corrected
- coal_control_status_detailed_annual_corrected and coal_control_status_detailed_by_period_corrected

The verifier checks counts, activity, emissions and rates wherever the archived files supply them. The comparison also checks the three separate groups for facilities reporting controls on all, some or none of their units. S6_reference_tests.csv records maximum absolute residuals for every comparison.
