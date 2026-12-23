# Figure S7

For reproduction from the public tables use python reproduce.py in the parent directory. It checks the population denominators, both group means and bounds over all possible assignments of missing labels. The public group panel uses the study counties.

For a source run, populate data/ with Figure3_counties.csv and Figure3_national.csv from the population pipeline, and ERS_2022_county_flags.csv and ERS_2025_county_flags.csv from USDA ERS Poverty Area Measures. The original Figure3 file prefix refers to the county series now plotted in Figure 2. The flags retain the published hipov fields and five-digit fips. Connecticut uses the eight county identifiers in November 2022 through 2010. The 2020 classification uses the 2017–2021 ACS table for those same eight counties. The threshold compares B17001_E002 with 20% of B17001_E001. No planning region is assigned to an old county.

```sh
curl -fL https://www2.census.gov/programs-surveys/acs/summary_file/2021/table-based-SF/data/5YRData/acsdt5y2021-b17001.dat -o b17001.dat
python extract_ct.py b17001.dat
python figure_s7.py
```

The source script writes a classification audit, the bounds and two edition-only checks. Unavailable ERS flags affect only the poverty comparison. The uncertainty range conditions on the concentration surfaces and populations. It is not a statistical confidence interval.
