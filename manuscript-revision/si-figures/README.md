# Supporting figures S1–S9

Use Python 3.11 or later and Ghostscript with the gs executable on the system path. From the si-figures directory, run

```sh
python -m pip install -r requirements.txt
python source/draw_si.py
```

Append figure numbers to render a subset. The default PNG resolution is 450 dpi. Set DPI in the environment to change the preview resolution. Each figure is also written as a vector PDF. The renderer imports the theme from the sibling main-figures/source/draw.py. The nominal width is 7.5 inches. Figures in the manuscript and SI are placed at 6.5 inches.

## Inputs

For public reproduction, run python reproduce.py --draw rebuilt from the parent directory. The following paths describe a full source run.

| Figure | Files | Interpretation |
| --- | --- | --- |
| S1 | county_contributions.csv, state_contributions.csv and boundary files | County shares of national PWE use a square-root scale capped at 0.15%. The two rankings use uncapped 1990 values. |
| S2 | geography_sensitivity.csv | Omitted population and changes in national PWE. |
| S3 | state_sensitivity.csv | Changes in Florida and Virginia relative to direct code matching. |
| S4 | calibrations.csv and training.csv | Historical trajectory and common-transport 1990–2000 comparison. |
| S5 | county_pm25_pop_1940_2020.csv and boundary files | County means for the six historical years use a linear scale with an upper color limit of 8 µg per cubic meter. |
| S6 | facility-attributes-1995-2020-CAMPD.csv and annual-emissions-facility-aggregation-1995-2020-CAMPD.csv | Facility-year generation in MWh, heat input in MMBtu, SO₂ in short tons and a binary control flag. |
| S7 | Figure_S7_values.csv | County poverty groups and the difference between their population-weighted means. |
| S8 | local_100km.csv | All eligible sites and a fixed set of 36 sites, both under the 2005 quadratic calibration. |
| S9 | TableS4_holdout_predictions.csv and the CAMPD annual facility emissions file | Independent holdout evaluation and annual generation-weighted emissions totals. |

The boundary files are boundaries.csv.gz, county_states.csv and state_boundaries_2020_albers.csv.gz. S1 and S5 use the same projection as the main figures.

## What the renderer reproduces

All nine figures use numerical tables. S6 uses ratios of sums and weighted quartiles. In public reproduction mode it reads the published annual table. S9 reads holdout pairs and annual totals. The source-record checks below require the original CAMPD files and reference tables.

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
