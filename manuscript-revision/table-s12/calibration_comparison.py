"""Build Table S12 from outputs/annual_diagnostics.csv in HyADS_GAM_R.zip.

Usage: python calibration_comparison.py HyADS_GAM_R.zip Table_S12.csv
The 2000 column uses the 1999 transport proxy and the 2000 county population.
"""
import argparse
import csv
import io
import math
from zipfile import ZipFile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", help="HyADS_GAM_R.zip")
    parser.add_argument("output", help="destination CSV")
    args = parser.parse_args()
    with ZipFile(args.archive) as archive:
        with archive.open("outputs/annual_diagnostics.csv") as stream:
            records = list(csv.DictReader(io.TextIOWrapper(stream, encoding="utf-8-sig")))
    values = {}
    for row in records:
        key = (row["model"], row["trained"], row["year"])
        pwe = float(row["pwe"])
        if key in values or not math.isfinite(pwe) or pwe <= 0:
            raise ValueError(f"Invalid or duplicate national exposure for {key}.")
        values[key] = pwe

    rows = []
    for model, label in [("Lucas", "Quadratic"), ("MM", "Michaelis–Menten"), ("GAM", "Monotone GAM")]:
        for training in ("2005", "2006", "pooled"):
            pwe_1990 = values[model, training, "1990"]
            pwe_2000 = values[model, training, "2000"]
            change = 100 * (pwe_1990 / pwe_2000 - 1)
            years = "2005 + 2006" if training == "pooled" else training
            rows.append([label, years, f"{pwe_1990:.2f}", f"{pwe_2000:.2f}", f"{change:+.1f}"])
    with open(args.output, "w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["calibration", "training_years", "PWE_1990_ug_m3",
                         "PWE_2000_proxy_ug_m3", "difference_percent_of_2000"])
        writer.writerows(rows)


if __name__ == "__main__":
    main()
