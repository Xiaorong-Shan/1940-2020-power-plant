# Main manuscript figures

Use Python 3.11 or later with Ghostscript on the path. From this directory run

```sh
python -m pip install -r requirements.txt
python source/draw.py
```

Append individual numbers or ga to render selected figures. The renderer writes vector PDFs, 450 dpi PNGs and checks to output/. The table of contents graphic also has a 300 dpi TIFF. The graphic measures 3.25 by 1.75 inches. All numbered figures share a 7.5-inch design width and a 6.5-inch placement width in Word.

## Inputs in data/

- Figure 1 reads Figure2a_national_short_tons.csv and Figure2b_by_fuel_short_tons.csv from the historical emissions analysis. It checks the three fuels against the all-fuel comparison.
- Figures 2 and 3 use county_pm25_pop_1940_2020.csv, national_pwe_by_year.csv, county_states.csv, boundaries.csv.gz and state_boundaries_2020_albers.csv.gz. The renderer checks national PWE using county population weights, then finds the maximum within each jurisdiction using unrounded values. It also writes the runner-up year, its PWE and the difference in State_peak_comparison.csv. These maxima are conditional on the sampled years and the primary exposure series. Four jurisdictions have less than 0.01 µg per cubic meter between their two highest estimates.
- Figure 4 reads Figure4_matched_monitor_data_1980.csv, Figure4_matched_monitor_data_1990.csv, Figure4_regional_statistics.csv and the state boundaries. The renderer recalculates regional Spearman correlations.
- Figure 5 reads ranked_sites_Lucas.csv and rank_comparison.csv. Both rankings measure contributions to national PWE.

## Graphical abstract

The left panel uses coal_records.csv, coal_inventory_vs_hyads.csv and epa_utility_coal.csv. The benchmark is the electric-utility coal series from EPA-454/R-00-002, Table 3-4. Only the utility comparison excludes 1990 nonutility emissions. It uses 14.598 million short tons from modeled utility sources and 15.220 million short tons in the EPA series. The simulated inventory retains 15.756 million short tons from all eligible sources in 1990. The 1940 and 1950 EPA benchmarks for this graphic are 2.276 and 4.056 million short tons. The historical reference series in the note to Table S8 is different.

The right panel uses ranked_sites_Lucas.csv. The first width is the fraction of modeled sites in the highest-ranked tenth, rounded up to 86 of 852. The second is their share of mean national PWE across the six historical study years, 59.1%. The right panel includes all eligible sources and has no state map.
