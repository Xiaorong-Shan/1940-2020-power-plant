# Source workflow for historical county weights and exposure

## Geography

For each year, map the positive A00AA observations in the IPUMS NHGIS nominal county series using GISJOIN. Use [Eckert, Gvirtz, Liang and Peters](https://www.fpeckert.me/eglp/) population weights to the 2010 geography for 1940–2000. Repeat with historical area weights for sensitivity. Build the 2010–2020 bridge from 2010 PL 94-171 block populations and Census relationship files. The 98 URLs and source checksums are in census_sources.csv. Divide each split block by intersecting land area within its state. Keep the source code or its successor for 26 blocks with no positive same-state land overlap (145 people). The 2010 county totals calculated from the blocks must match both PL county records and NHGIS. Use 2020 counts directly. Retain all fractions until display. Boundaries and residence locations within source units remain uncertain.

## Source run

From the manuscript-revision directory, prepare an inputs directory containing the nominal county CSV, the three HyADS archives named below and the saved conversion model. Also supply the original county concentrations in main-figures/data/county_pm25_pop_1940_2020.csv and county_states.csv. The allocation script reads only geoid, year and pm25 from the county panel. It writes updated versions to the main, SI and Figure S7 data folders. Work in an independent copy. The input checksums identify the archival versions.

```sh
mkdir -p calc main-figures/data si-figures/data figure-s7/data
curl -fL https://www.fpeckert.me/eglp/Materials/Crosswalks/county_crosswalk_endyr_2010.csv -o calc/eglp.csv
python population/fetch_census.py calc/states
python population/block_bridge.py calc/states calc/blocks
python population/allocate.py --nhgis inputs/nhgis0014_ts_nominal_county.csv --eglp calc/eglp.csv --bridge calc/blocks/bridge.csv --project . --out calc/estimates
python population/prepare_calibration.py inputs calc/fit
R --vanilla --slave -f population/refit.R --args calc/fit
R --vanilla --slave -f population/archive_check.R --args inputs/hyads_to_cmaq_models20230516.RData calc/fit calc/estimates/archive_check.csv
python population/exposure.py --project . --out calc/estimates --archive inputs/HyADS_Figure5_100km_Reproducibility.zip --calibrations calc/fit
python population/diagnostics.py . inputs calc/fit calc/estimates
python figure-s7/figure_s7.py
python main-figures/source/draw.py
python si-figures/source/draw_si.py
python si-figures/source/verify_s6.py
```

The complete source run also needs the monitor, ERS, inventory, boundary and evaluation files documented in the respective figure directories. Use a new calc/blocks folder when changing source versions. R 4.5.0, data.table 1.17.0 and scam 1.2-23 were used on Linux. The R fits use the same five weather fields and source-scale HyADS. The source archives are HyADS_574_Model_R.zip, HyADS_GAM_R.zip and HyADS_Figure5_100km_Reproducibility.zip. The archived model is used for verification. These files contain training, transport, meteorological and buffer inputs and are not redistributed as part of Data S1. The year-specific population fields embedded in the older calibration archives are used only for regression tests. All manuscript estimates use the harmonized panel.

The [original conversion](https://github.com/lhenneman/HyADS_to_pm25/blob/04a2cba12c5eae0631417066da72adff8e970dbf/RCode/hyads_to_pm25_functions.R) subtracts the zero-emissions baseline following exponentiation. The response may decline beyond its turning point. Site attribution partitions the full calibrated field by each source’s HyADS fraction. Removal applies the conversion anew to the reduced field. The resulting differences are diagnostics.

Run python population/release.py calc/estimates oil_scope_1990.csv only after regenerating the full source outputs. It assembles the derived tables in results/. The source archive paths and versions are intentionally explicit. The extraction script depends on the serialized model layout and checks both training fields against archived cell values.
