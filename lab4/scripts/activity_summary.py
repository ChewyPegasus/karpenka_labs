"""Stage 7: pull the measured activities of both inhibitors out of the lab 1 dataset."""
from __future__ import annotations

import csv
import os
import statistics

import common

CSV = os.path.join(common.LAB1, "BCR_ABL_dataset.csv")


def main() -> None:
    with open(CSV, encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh, delimiter=";"))

    out = {"source": os.path.relpath(CSV, common.ROOT), "n_rows": len(rows),
           "compounds_in_dataset": sorted({r["Compound"] for r in rows}),
           "summary": {}}

    for key, cfg in common.VARIANTS.items():
        compound = cfg["compound_in_lab1"]
        for mutation in ("WT", "T315I"):
            sel = [r for r in rows
                   if r["Compound"] == compound and r["Mutation"] == mutation
                   and r["Activity_type"] == "IC50"]
            values, censored = [], 0
            for r in sel:
                v = r["Activity_value"].strip()
                if v.startswith(">"):
                    censored += 1
                    values.append(float(v[1:]))
                else:
                    values.append(float(v))
            out["summary"]["%s/%s" % (compound, mutation)] = {
                "compound": compound,
                "mutation": mutation,
                "n": len(sel),
                "censored_greater_than": censored,
                "median_nM": round(statistics.median(values), 1) if values else None,
                "min_nM": min(values) if values else None,
                "max_nM": max(values) if values else None,
            }

    for name, rec in out["summary"].items():
        if rec["n"]:
            print("%-18s n=%d  median %.1f nM  range %.1f-%.1f nM%s"
                  % (name, rec["n"], rec["median_nM"], rec["min_nM"],
                     rec["max_nM"],
                     "  (%d values given as '>')" % rec["censored_greater_than"]
                     if rec["censored_greater_than"] else ""))
        else:
            print("%-18s no IC50 values in the lab 1 dataset" % name)

    common.save_json("activity.json", out)
    print("\nwritten data/activity.json")


if __name__ == "__main__":
    main()
