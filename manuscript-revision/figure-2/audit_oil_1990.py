"""Reproduce the 1990 state-by-producer petroleum SO2 comparison in Table S11."""
import argparse
from math import isclose
from pathlib import Path
from zipfile import ZipFile

import pandas as pd

KEYS = ["state", "producer"]
UTILITY = "Electric Utility"
PRODUCERS = {
    1: UTILITY, 2: "IPP NAICS-22 Non-Cogen", 3: "IPP NAICS-22 Cogen",
    4: "Commercial Non-Cogen", 5: "Commercial Cogen",
    6: "Industrial Non-Cogen", 7: "Industrial Cogen",
}
OIL = {"DFO", "RFO"}
OTHER = {"PC", "WO", "PG"}
METRIC_TONS_PER_SHORT_TON = 0.90718474


def utility_grades(workbook, extract):
    raw = pd.read_excel(workbook)
    raw.index += 2  # Spreadsheet row IDs include the header.
    selected = pd.read_csv(extract).set_index("row_id")
    joined = raw.loc[selected.index]
    if not (joined.PCODE.eq(selected.plant) & joined.FUELDESC.eq(selected.FUELDESC)).all():
        raise ValueError("Utility row IDs do not match the published Figure 2 extract.")
    states = pd.DataFrame({"fips": joined.FIPST, "state": selected.state}).drop_duplicates()
    raw["state"] = raw.FIPST.map(states.set_index("fips", verify_integrity=True).state)
    raw["grade"] = raw.FUELDESC.map({"FO2": "DFO", "FO6": "RFO", "PC": "PC"})
    raw["producer"] = UTILITY
    months = [f"CON{month:02d}" for month in range(1, 13)]
    return raw.loc[raw[months].sum(axis=1).gt(0) & raw.grade.notna(), KEYS + ["grade"]]


def nonutility_records(archive):
    with ZipFile(archive) as z:
        with z.open("1989 to 1998 Nonutility Power Producer Data.xls") as f:
            raw = pd.read_excel(f)
    raw.index += 2
    raw = raw.rename(columns={"State": "state", "Sector": "sector",
                              "Fuel Code Standardized to 2002 Codes": "grade",
                              "Total Fuel Consumpiton (units)": "qty"})
    raw = raw.loc[raw.Year.eq(1990) & raw.qty.gt(0)].copy()
    raw["producer"] = raw.sector.map(PRODUCERS)
    raw["grade"] = raw.grade.str.strip()
    raw["state"] = raw.state.str.strip()
    return raw


def model_by_group(ledger_file, nonutility):
    ledger = pd.read_csv(ledger_file)
    oil = ledger.loc[ledger.year.eq(1990) & ledger.fuel.eq("Oil")].copy()
    if not set(oil.source.astype(str)) <= {"759", "867"}:
        raise ValueError("Unexpected source in the 1990 ledger.")
    oil["producer"] = UTILITY
    nonutil = oil.source.astype(str).eq("867")
    rows = oil.loc[nonutil, "row_id"].astype(int)
    if not all(isclose(x, y, rel_tol=1e-9, abs_tol=1e-9)
               for x, y in zip(oil.loc[nonutil, "qty"], rows.map(nonutility.qty))):
        raise ValueError("Nonutility fuel quantities disagree with the source workbook.")
    for field in ("state", "grade"):
        if not oil.loc[nonutil, field].eq(rows.map(nonutility[field])).all():
            raise ValueError(f"Nonutility row IDs disagree on {field}.")
    oil.loc[nonutil, "producer"] = rows.map(nonutility.producer)
    if oil[KEYS].isna().any().any():
        raise ValueError("Missing state or producer in the reconstructed inventory.")
    return oil.groupby(KEYS).SO2.sum().rename("model_short_tons")


def reference_by_group(workbook):
    eia = pd.read_excel(workbook).rename(columns={
        "State": "state", "Producer Type": "producer", "SO2\n(Metric Tons)": "mass"
    })
    eia = eia.loc[eia.Year.eq(1990) & eia["Energy Source"].eq("Petroleum")]
    national = eia.loc[eia.state.eq("US-TOTAL") & eia.producer.eq("Total Electric Power Industry"), "mass"].item()
    cells = eia.loc[~eia.state.eq("US-TOTAL") & ~eia.producer.eq("Total Electric Power Industry")]
    by_group = cells.set_index(KEYS, verify_integrity=True).mass.div(METRIC_TONS_PER_SHORT_TON)
    return by_group.rename("eia_short_tons"), national / METRIC_TONS_PER_SHORT_TON


def fuel_scope(grades):
    if not grades.intersection(OIL):
        return "other petroleum only"
    return "mixed" if grades.intersection(OTHER) else "distillate/residual only"


def report(label, model, reference):
    print(f"{label}: {model:,.2f} vs {reference:,.2f} short tons "
          f"({100 * (model / reference - 1):+.2f}%)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--utility", required=True, type=Path, help="1990 Form 759 XLS")
    parser.add_argument("--nonutility", required=True, type=Path, help="1989–1998 Form 867 ZIP")
    parser.add_argument("--eia", required=True, type=Path, help="EIA state emissions XLSX")
    parser.add_argument("--figure-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--out", type=Path, required=True, help="State–producer audit CSV to write")
    args = parser.parse_args()
    utility = utility_grades(args.utility, args.figure_dir / "data/form759_1990.csv")
    nonutility = nonutility_records(args.nonutility)
    grades = pd.concat([utility, nonutility.loc[nonutility.grade.isin(OIL | OTHER), KEYS + ["grade"]]])
    if grades[KEYS].isna().any().any():
        raise ValueError("Missing state or producer in a petroleum fuel return.")
    scope = grades.groupby(KEYS).grade.agg(set).map(fuel_scope).rename("fuel_scope")
    model = model_by_group(args.figure_dir / "output/gas_oil_ledger.csv", nonutility)
    reference, national = reference_by_group(args.eia)
    audit = pd.concat([scope, model, reference], axis=1).sort_index()
    audit["model_short_tons"] = audit.model_short_tons.fillna(0)
    audit["fuel_scope"] = audit.fuel_scope.fillna("no petroleum returns")
    audit.to_csv(args.out)
    report("National, broad EIA petroleum category", model.sum(), national)
    matched = audit.loc[audit.fuel_scope.eq("distillate/residual only") & audit.eia_short_tons.notna()]
    for label, frame in [("Matched", matched), ("Matched utilities", matched.xs(UTILITY, level="producer"))]:
        report(f"{label} ({len(frame)} groups)", frame.model_short_tons.sum(), frame.eia_short_tons.sum())
    print(f"Matched share of national reconstructed fuel-oil SO2: {100 * matched.model_short_tons.sum() / model.sum():.1f}%")


if __name__ == "__main__":
    main()
