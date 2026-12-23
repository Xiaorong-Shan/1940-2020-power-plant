# Figure S7. Coal PM₂.₅ exposure by county poverty status

Run `python figure_s7.py` with Python 3, pandas, NumPy and matplotlib. The script writes the PDF, PNG and two CSV tables next to itself. Copy the four files in data/ from Figure_S7_Replication.zip into the adjacent data/ directory before running the script.

The Figure 3 county data supply decennial county means (µg/m³), county identifiers and population counts. The script retains eligible counties with positive population and finite concentration. It checks county counts, population totals and national weighted means against the archived Figure 3 summary before linking to the year-specific poverty classification.

A county is high poverty when its rate is at least 20%. County population weights determine each group's mean. The difference column equals the high-poverty mean minus the other mean. Unmatched and unclassified county-years are excluded from the group means and reported separately.

The primary classification uses the September 2025 USDA ERS edition. The November 2022 edition provides a sensitivity check through 2010. Its classifications do not cover the 2017–2021 period used for 2020. The 2025 edition does not match the eight historical Connecticut county identifiers in the exposure inputs.

- [USDA ERS Poverty Area Measures](https://www.ers.usda.gov/data-products/poverty-area-measures)
- [September 2025 data](https://www.ers.usda.gov/media/5041/poverty-area-measures-september-2025-edition.csv)
- [November 2022 data](https://www.ers.usda.gov/media/5045/poverty-area-measures-november-2022-edition.csv)
