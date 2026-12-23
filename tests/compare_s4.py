"""Report all differences against historical aggregate targets. No data fitting."""
from pathlib import Path
from decimal import Decimal
import argparse
import csv

HERE = Path(__file__).resolve().parent
DEFAULT = HERE.parent / "outputs" / "reviewer_analyses" / "paired_prediction_bootstrap"
METRICS = ["SOFA2", "SOFA", "delta", "lower", "upper"]


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def keyed(rows):
    mapping = {(r["series"], int(r["day"])): r for r in rows}
    if len(mapping) != len(rows):
        raise ValueError("Duplicate series and day")
    return mapping


def main(out):
    expected = keyed(read(HERE / "s4_targets.csv"))
    auc = read(out / "Supplementary_Table_4_paired_AUC_bootstrap.csv")
    ci = read(out / "Supplementary_Table_4_MIMIC_paired_Cindex_bootstrap.csv")
    observed = keyed([dict(r, series=r["cohort"]) for r in auc] +
                     [dict(r, series=r["model"], day=0, engine="R") for r in ci])
    if observed.keys() != expected.keys():
        raise ValueError(f"Unexpected or absent rows: {set(observed) ^ set(expected)}")
    differences = []
    for key, ref in expected.items():
        row = observed[key]
        for f in ["n", "events", "seed", "engine", "B"] + METRICS:
            a, b = row[f], ref[f]
            if f in METRICS and "NE" not in (a, b):
                diff = Decimal(a) - Decimal(b)
                same = abs(diff) <= Decimal("1e-10")
                rounded = round(Decimal(a), 3) == round(Decimal(b), 3)
            else:
                diff = ""
                same = rounded = a == b
            if not same:
                differences.append([*key, f, a, b, diff, rounded])
        if key[1] != 1 and int(row["valid"]) != int(ref["B"]):
            differences.append([*key, "valid", row["valid"], ref["B"], "", False])
    report = out / "S4_differences.csv"
    with report.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["series", "day_0_for_C", "metric", "observed", "historical", "delta", "same_at_3dp"])
        w.writerows(differences)
    print(f"Checked {len(auc)} AUC rows (including NE) and {len(ci)} C-index rows. Differences: {len(differences)}")
    print("Check formulas, field mapping and historical row order separately.")
    return int(bool(differences))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path, default=DEFAULT, nargs="?")
    raise SystemExit(main(parser.parse_args().output))
