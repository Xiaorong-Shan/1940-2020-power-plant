# Supporting figures S1–S8

Use Python 3.11 or later and Ghostscript with the gs executable on the system path. From the si-figures directory, run

```sh
python -m pip install -r requirements.txt
python source/draw_si.py
```

Append figure numbers to render a subset. The default PNG resolution is 450 dpi. Set DPI in the environment to change the preview resolution. Each figure is also written as a vector PDF. The renderer imports the theme from the sibling main-figures/source/draw.py or from an identical copy named source/main_draw.py in a standalone working directory. The nominal width is 7.5 inches. Figures in the manuscript and SI are placed at 6.5 inches.

## Inputs

Place the project inputs in data/. The repository contains the rendering code. The inputs and the document are maintained separately.

| Figure | Files | Interpretation |
| --- | --- | --- |
| S1 | county_contributions.csv, state_contributions.csv and boundary files | County shares of national PWE use a square-root scale capped at 0.15%. The two rankings use uncapped 1990 values. |
| S2 | S2_paths.json.gz | Archived eGRID and NEI comparison marks. CAMPD is on the horizontal axis. |
| S3 | S3_paths.json.gz | Full-sample observed and fitted regional means. Do not substitute the facility holdout predictions. |
| S4 | S4_paths.json.gz | Archived 2002–2024 EPA fuel series. |
| S5 | county_pm25_pop_1940_2020.csv and boundary files | County means for the six historical years use a linear scale with an upper color limit of 8 µg per cubic meter. |
| S6 | S6_facility_years.csv | Facility-year generation in MWh, heat input in MMBtu, SO₂ in short tons and a binary control flag. |
| S7 | Figure_S7_values.csv | County poverty groups and the difference between their population-weighted means. |
| S8 | local_100km.csv | All eligible sites and a fixed set of 36 sites, both under the 2005 quadratic calibration. |

The boundary files are boundaries.csv.gz, county_states.csv and state_boundaries_2020_albers.csv.gz. S1 and S5 use the same projection as the main figures.

## What the renderer reproduces

S1 and S5–S8 draw from tabular data. S6 calculates ratios of sums and the first facility value at which cumulative activity weight reaches each quartile. The ribbons describe variation among facilities. They are not confidence intervals.

S2–S4 retain the plotted marks from the earlier SI. The exact plotting tables for that revision were unavailable. The renderer uses vector outlines of the marks, resets the axes using the source scale and applies the common type and color styles. Raster resolution limits the fidelity of outlines. These paths contain no inferred study observations. They reproduce a display and cannot support a new statistical analysis.

The optional command below regenerates the paths from the original embedded PNG files named S2.png, S3.png and S4.png. It requires the ImageMagick convert executable. Use the earlier SI images with their original dimensions.

```sh
python source/archive_layers.py path/to/original_pngs
```

The earlier analytical R scripts remain in the repository. This renderer does not train XGBoost, alter any historical inventory or rerun HyADS.
