# Historical U.S. power plant emissions and exposure

## Current figure order

| Item | Content | Renderer |
| --- | --- | --- |
| Figure 1 | Reconstructed SO₂ and NOₓ emissions by fuel and across fuels | main-figures/source/draw.py 1 |
| Figure 2 | County concentrations and national population-weighted exposure | main-figures/source/draw.py 2 |
| Figure 3 | State maxima and the years in which they occurred among nine sampled years | main-figures/source/draw.py 3 |
| Figures 4–5 | Monitoring comparison and contributions of coal plant sites | main-figures/source/draw.py 4 5 |
| Graphical abstract | Utility coal SO₂ used by HyADS and the exposure share of the top 86 sites | main-figures/source/draw.py ga |
| Figures S1–S8 | County, inventory, emission factor and local exposure comparisons | si-figures/source/draw_si.py |
| Figure S9 | Independent evaluation of the modern XGBoost models | si-figures/source/draw_si.py 9 |
| Figure S6 and Table S6 | Annual and pooled statistics from one set of facility-years | si-figures/source/draw_si.py 6 |

The historical inventory uses fuel records. Coal SO₂ from this inventory enters HyADS with the original 2005 quadratic calibration. Figure S3 shows full-sample fitted regional means. Figure S9 evaluates the modern emission-factor models on held-out facilities. Neither set of XGBoost predictions is used for the primary inventory or exposure estimates.

## Reproduction

Install Ghostscript and use Python 3.11 or later. The following commands use the input folders described in [main figures](main-figures/README.md) and [supporting figures](si-figures/README.md). The project inputs and documents are maintained separately from the public code.

```sh
python -m pip install -r si-figures/requirements.txt
python main-figures/source/draw.py
python si-figures/source/draw_si.py
python si-figures/source/verify_s6.py
```

The last command compares the regenerated results to the archived reference tables. For a single figure, append its number to the appropriate rendering command. The scripts write the final artwork and numerical checks to each output directory.

The legacy figure-2 directory supplies the emissions calculation for the new Figure 1. Archived CSV names remain stable to preserve existing input paths. The original R files in the repository predate the current figure numbering. Use the mapping above for the current manuscript.
