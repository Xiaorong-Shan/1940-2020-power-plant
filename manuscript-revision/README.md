# Historical U.S. power plant emissions and population exposure to coal PM₂.₅

Use this directory for the revised manuscript. The earlier files in the repository root and the original [Zenodo record](https://zenodo.org/records/24693352) document previous analyses. They include superseded capacity-factor estimates and population summaries. Do not combine their PWE series with this release.

## Verify the results and reproduce the figures

From this directory, use Python 3.12 and Ghostscript (gs on PATH). The commands below require no external data download after installing the packages. The destination must be new.

```sh
python -m pip install -r si-figures/requirements.txt
python reproduce.py
python reproduce.py --draw rebuilt
python table-s12/calibration_comparison.py
```

The checks use the derived tables in [results](results/README.md), also supplied as Data S1. The drawing command regenerates Figures 1–5, S1–S9 and the graphical abstract from those numerical results. Outputs are under rebuilt/main-figures/output and rebuilt/si-figures/output. The full analysis uses unrounded fractional populations. The distribution provides within-year population shares. A common change in units cancels in population-weighted means. The two code paths for S6 and S9 use either source records or the published numerical plotting tables.

## Analytical scope

- [Fuel reconstruction](figure-2/README.md) supplies Figure 1. File prefixes reflect the original numbering. Only coal SO₂ enters HyADS. The generator-based comparison and its XGBoost evaluation are supplementary.
- [Population and exposure](population/README.md) documents the 2020 county geography, original archives required for the full upstream calculation, refitting, calibration checks and plant attribution. The reference is the 2005 quadratic HyADS conversion. The MM and constrained GAM fits use the same transport fields.
- [Poverty analysis](figure-s7/README.md) provides the 2020-boundary Connecticut reconciliation and exact sensitivity bounds for missing classifications.
- [Main graphics](main-figures/README.md) and [supporting graphics](si-figures/README.md) share a drawing library. Figures S2–S4 show geography and calibration sensitivity. The historical vector tracing utility has no role in the current calculations.
- The population revision leaves transport counts, inventory emissions and county concentration surfaces unchanged. The historical reference series and modern county fields use different transport periods. Table S12A separately holds transport fixed in 1990 and 2000.

The public package reproduces published statistics and graphics from derived results. Rebuilding the transport and calibration fields from scratch requires original inputs listed in the methods. This package contains no nominal census extract or private model archives.
