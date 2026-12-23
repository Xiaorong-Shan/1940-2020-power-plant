# Figure 1 | U.S. coal, natural gas and fuel oil emissions, 1940–1990

This working reconstruction replaces the capacity-factor estimates for natural gas and fuel oil with observed fuel consumption and explicit combustion factors. The revised coal inventory is unchanged. All numeric emissions files use US short tons per year unless the field name indicates another unit.

## Current numbering

This analysis supplies **Figure 1**. The directory name and the Figure2-prefixed CSV files remain unchanged so existing calculation scripts can still read them. The R graphics are diagnostics. Run [the manuscript renderer](../main-figures/README.md) for the typeset figure.

## Reproduce the figures

Copy the data/ folder from Figure2_Gas_Oil_Recalculation_R.zip into this directory. Then run `Rscript run.R` from a shell, or open the folder in RStudio and run `source("run.R", encoding="UTF-8")`. The scripts use the CSV extracts from that archive and base R with Cairo graphics. The test environment used R 4.5.0 and Liberation Sans. No network access or extra R packages are needed. The run reproduces the emissions summaries and figures from archived data, without refitting the prior machine-learning model or running atmospheric transport.

## Read the outputs

- **Figure1_Revised** shows the reconstruction, EPA inventory and the manuscript’s fixed-sulfur scenario. **Figure1a_National** shows the two national panels separately. Both are supplied as vector PDFs and 360 dpi PNGs.
- **Figure1_Utility_1990** limits the 1990 calculation to utilities for all three fuels. **Figure1_Prior_Comparison** adds the prior CF 0.95 facility estimates. The latter uses millions of short tons throughout to accommodate the very large earlier estimate for gas SO₂.
- **Figure2_Emissions.csv** puts the three fuels and their sum side by side for each year, pollutant and scenario. The 1990 alternative rows are mutually exclusive. Never add these rows together. The final two reference columns are the fixed-sulfur calculation and the prior CF 0.95 model.
- **Figure2a_national_short_tons.csv** and **Figure2b_by_fuel_short_tons.csv** are the plotted data. The two columns for NOₓ coincide until 1980. The 1990 split changes the coal method only. The filled 1992 endpoint is the manuscript estimate. The open 2003 endpoint is the sensitivity estimate.
- The inventory includes all available coal records, even those with no suitable transport match. **coal_inventory_vs_hyads.csv** reconciles 2,103 applied records separately. The revisions to gas and oil do not change the coal sulfate simulations or population-weighted concentrations.
- **gas_oil_ledger.csv** reports the activity, source, factor, firing proxy, sulfur source and estimated emissions for each row. FPC entries are aggregate fuel amounts. Form 759 and 867 row IDs are spreadsheet row numbers, each used once per source and year. **state_estimates.csv** uses US48 for early aggregates. These early estimates do not identify individual noncoal plants.
- **activity_checks.csv**, **combustion_design.csv**, **oil_and_gas_quality.csv** and **independent_EIA_reference_1990.csv** document coverage and reference comparisons. **sensitivity_short_tons.csv** varies one gas or oil assumption at a time. Its subset totals are not national confidence limits.

## Suggested working caption

**Figure 1.** Estimated annual NOₓ and SO₂ emissions from U.S. power plants at ten-year intervals, 1940–1990. Panel (a) compares the sum of reconstructed coal, natural gas and fuel oil emissions with the EPA inventory and an uncontrolled benchmark based on national fuel consumption and fixed sulfur assumptions. Panel (b) shows the reconstruction and benchmark by fuel. Emissions are in million short tons per year, except that natural gas SO₂ is in thousand short tons per year. Early coal records are incomplete. Gas and oil estimates use continental consumption totals through 1960 and plant reports thereafter. The 1990 reconstruction includes nonutility generation and fuel consumed for useful heat at cogeneration plants. For 1990 NOₓ, the filled symbol uses the 1992 yearbook coal factors (primary) and the open symbol uses the 2003 factors (sensitivity).

## Interpretation and scope

In the main 1990 series, natural gas contributes 1,304 short tons of SO₂ and 590,398 short tons of NOₓ. Fuel oil contributes 728,345 and 225,853 short tons, respectively. The total SO₂ estimate is 16.540 million short tons, compared with 15.232 million under the utility-only definition. The 1990 all-record series includes 698 coal plants and all positive NG, RFO and DFO returns in the selected nonutility file, with thermal uses retained. The utility-only alternative removes all three nonutility components together.

The fuel boundary includes natural gas, residual and distillate fuel oil, and coal as already reconstructed. It excludes other manufactured gases, petroleum coke, waste oils, biomass and unrelated fuels. The EIA annual petroleum category is broader than these two oil grades. In 1990 the reconstructed oil SO₂ estimate is about 29.5% below the EIA industry petroleum reference. Among 134 matched state–producer groups reporting only residual and/or distillate petroleum fuels, the reconstruction is 4.9% below EIA, or 2.4% below EIA for the 47 matched utility groups. These 134 groups account for 88.9% of national reconstructed fuel-oil SO₂. EIA reports one petroleum emissions total per group, so the matched percentage cannot be extrapolated to all U.S. fuel oil. The estimates were not scaled to agree with EPA or EIA. When discussing the trend, account for the change in coverage in 1990. The supporting comparison restricted to utilities helps isolate this change.

The old gas SO₂ number came from a primary-fuel model. The new calculation uses the volume of gas actually burned and a fuel-specific rate. In the main 1990 series, 4,346,156.465 million cubic feet multiplied by 0.60 lb per million cubic feet and divided by 2,000 yields 1,303.847 short tons. The EIA US-TOTAL gas reference is 1,109 metric tons, equivalent to 1,222.46 short tons. The large change relative to the prior model is not a unit conversion of that estimate. The orange series retains the manuscript's assumed 0.02% sulfur in natural gas for comparison. That assumption produces much higher SO₂ than EIA's gas factor.

See METHODS.md for input provenance, proxy choices and limitations.

## Reproduce the 1990 fuel-oil comparison

After running the Figure 1 reconstruction, use Python with pandas, xlrd and openpyxl. Supply the original Form 759 workbook, the Form 867 ZIP and the EIA state emissions workbook linked in [METHODS.md](METHODS.md).

```sh
python audit_oil_1990.py --utility f7591990u.xls --nonutility f906nonutil1989.zip --eia emission_annual.xlsx --out oil_audit.csv
```

The output keeps each state and producer type separate, records petroleum-fuel scope, and gives both SO₂ estimates in U.S. short tons. The national check uses EIA’s U.S.-total row. The matched checks sum state-level records. A negative percentage means that the reconstruction is below EIA.
