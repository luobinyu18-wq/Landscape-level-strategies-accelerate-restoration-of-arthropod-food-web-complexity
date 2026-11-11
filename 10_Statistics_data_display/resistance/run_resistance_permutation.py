




from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
import statistics
from pathlib import Path


ROOT = Path(__file__).resolve().parent
LATEST = ROOT.parent.parent
REFERENCE = LATEST / "06_Continuous_cover/data/reference_raw.csv"
MODEL_ANCHORS = LATEST / "01_Primary_recovery/inputs/fixed_initial_values.csv"
ATTRIBUTES = [
    ("B", "Pollination", False),
    ("C", "Herbivory control", False),
    ("D", "Canopy energy flux", False),
    ("E", "Canopy food-web interactions", False),
    ("F", "Ground-active energy flux", False),
    ("G", "Ground-active food-web interactions", False),
    ("H", "Decomposition", False),
    ("I", "Fungal channel", False),
    ("J", "Bacterial channel", False),
    ("K", "SCC size", False),
    ("M", "Error sensitivity", True),
    ("N", "Attack sensitivity", True),
    ("O", "Directed connectance", False),
    ("P", "Modularity", True),
    ("Q", "Nestedness", False),
    ("R", "AUC", False),
]
HIGH_IDS = [f"ED-{i}" for i in range(1, 6)]
LOW_IDS = [f"ED-{i}" for i in range(6, 11)]
NG_IDS = [f"NG-{i}" for i in range(1, 11)]


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def resistance(ed_mean, ng_mean, inverse):
    return 100 * ng_mean / ed_mean if inverse else 100 * ed_mean / ng_mean


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    before = {str(p): sha256(p) for p in (REFERENCE, MODEL_ANCHORS)}
    raw = read_csv(REFERENCE)
    by_id = {row["plot_id"]: row for row in raw}
    assert len(by_id) == len(raw) == 20
    assert set(by_id) == set(NG_IDS + HIGH_IDS + LOW_IDS)
    model = {row["attribute"]: row for row in read_csv(MODEL_ANCHORS)}
    splits = list(itertools.combinations(range(10), 5))
    assert len(splits) == math.comb(10, 5) == 252
    all_indices = set(range(10))
    output = []
    permutation_rows = []
    plot_rows = []
    audit_rows = []
    for code, label, inverse in ATTRIBUTES:
        ng = [float(by_id[p][code]) for p in NG_IDS]
        ed = [float(by_id[p][code]) for p in HIGH_IDS + LOW_IDS]
        assert all(math.isfinite(x) for x in ng + ed)
        assert all(x > 0 for x in ng + ed) if inverse else all(x >= 0 for x in ng + ed)
        ng_mean = statistics.mean(ng)
        h, l = ed[:5], ed[5:]
        hm, lm = statistics.mean(h), statistics.mean(l)
        hr, lr = resistance(hm, ng_mean, inverse), resistance(lm, ng_mean, inverse)
        observed = hr - lr
        observed_raw = hm - lm
        stats = []
        raw_stats = []
        for k, high_ix in enumerate(splits, start=1):
            low_ix = sorted(all_indices.difference(high_ix))
            hmean = statistics.mean(ed[i] for i in high_ix)
            lmean = statistics.mean(ed[i] for i in low_ix)
            delta = resistance(hmean, ng_mean, inverse) - resistance(lmean, ng_mean, inverse)
            raw_delta = hmean - lmean
            stats.append(delta)
            raw_stats.append(raw_delta)
            permutation_rows.append({
                "attribute": code, "permutation_id": k,
                "high_plot_ids": ";".join((HIGH_IDS + LOW_IDS)[i] for i in high_ix),
                "resistance_difference_percentage_points": delta,
                "raw_mean_difference": raw_delta,
            })
        tolerance = 1e-12 * max(1.0, abs(observed))
        extreme = sum(abs(x) >= abs(observed) - tolerance for x in stats)
        extreme_raw = sum(abs(x) >= abs(observed_raw) - 1e-12 * max(1, abs(observed_raw)) for x in raw_stats)
        exact_p = extreme / len(splits)
        assert math.isclose(stats[0], observed, rel_tol=1e-12, abs_tol=1e-12)
        assert math.isclose(sum(stats), 0.0, rel_tol=0, abs_tol=1e-8)
        output.append({
            "attribute": code, "label": label, "inverse_metric": inverse,
            "n_high": 5, "n_low": 5, "n_intact": 10,
            "high_raw_mean": hm, "high_raw_sample_SD": statistics.stdev(h),
            "low_raw_mean": lm, "low_raw_sample_SD": statistics.stdev(l),
            "intact_raw_mean": ng_mean, "intact_raw_sample_SD": statistics.stdev(ng),
            "resistance_high_percent": hr, "resistance_low_percent": lr,
            "resistance_high_minus_low_percentage_points": observed,
            "raw_high_minus_low_mean": observed_raw,
            "permutation_count": len(splits), "two_sided_extreme_count": extreme,
            "P_exact_two_sided": exact_p,
            "P_raw_mean_difference_exact": extreme_raw / len(splits),
            "county_adjusted": False,
        })
        for i, plot_id in enumerate(HIGH_IDS + LOW_IDS):
            plot_rows.append({
                "plot_id": plot_id, "landscape": "high" if i < 5 else "low",
                "attribute": code, "label": label,
                "raw_value": ed[i], "intact_mean": ng_mean,
                "plot_relative_value_percent": resistance(ed[i], ng_mean, inverse),
                "inverse_metric": inverse,
            })
        mh, ml = float(model[code]["initial_high"]), float(model[code]["initial_low"])
        note = "matches_raw_ratio_of_means"
        if code == "F":
            note = "high_fixed_anchor_rounded_to_1.334"
        if code == "P":
            note = "fixed_model_anchors_80_83; permutation_test_uses_observed_ratio_of_means"
        audit_rows.append({
            "attribute": code, "label": label,
            "observed_high_resistance": hr, "observed_low_resistance": lr,
            "existing_model_high_c": mh, "existing_model_low_c": ml,
            "model_minus_observed_high": mh - hr, "model_minus_observed_low": ml - lr,
            "note": note,
        })

    ordered = sorted(range(len(output)), key=lambda i: output[i]["P_exact_two_sided"])
    previous = 0.0
    for rank, idx in enumerate(ordered):
        adjusted = min(1.0, (len(output) - rank) * output[idx]["P_exact_two_sided"])
        previous = max(previous, adjusted)
        output[idx]["P_Holm_16_attributes"] = previous
        output[idx]["significant_raw_0.05"] = output[idx]["P_exact_two_sided"] < 0.05
        output[idx]["significant_Holm_0.05"] = previous < 0.05
    after = {str(p): sha256(p) for p in (REFERENCE, MODEL_ANCHORS)}
    assert before == after
    write_csv(ROOT / "resistance_exact_permutation_results.csv", output)
    table_rows = []
    for row in output:
        factor = 2.0 if row["attribute"] in {"B", "C", "D", "F", "H", "I", "J"} else 1.0
        table_rows.append({
            "attribute": row["attribute"], "label": row["label"],
            "unit": "μW m⁻²" if factor == 2.0 else "",
            "n_high": row["n_high"], "n_low": row["n_low"],
            "high_mean": row["high_raw_mean"] * factor,
            "high_sample_SD": row["high_raw_sample_SD"] * factor,
            "low_mean": row["low_raw_mean"] * factor,
            "low_sample_SD": row["low_raw_sample_SD"] * factor,
            "high_minus_low_mean": row["raw_high_minus_low_mean"] * factor,
            "P_exact_two_sided": row["P_exact_two_sided"],
            "P_Holm_16_attributes": row["P_Holm_16_attributes"],
        })
    write_csv(ROOT / "Supplementary_Table_5.csv", table_rows)
    write_csv(ROOT / "resistance_all_252_assignments.csv", permutation_rows)
    write_csv(ROOT / "degraded_plot_observations.csv", plot_rows)
    manifest = {
        "high_plot_ids": HIGH_IDS, "low_plot_ids": LOW_IDS,
        "sample_unit": "independent degraded grassland plot",
        "reference_plot_ids": NG_IDS,
        "test": "two-sided exact enumeration of all 252 five-versus-five label assignments",
        "statistic": "high minus low resistance; resistance computed from group raw mean and shared intact raw mean",
        "positive_metric_resistance": "100 * mean(ED_group) / mean(NG)",
        "inverse_metric_resistance": "100 * mean(NG) / mean(ED_group)",
        "inverse_attributes": [x[0] for x in ATTRIBUTES if x[2]],
        "reference_uncertainty": "reference mean held common and fixed for this conditional permutation comparison",
        "P_definition": "count(abs(T_perm) >= abs(T_observed)) / 252; observed assignment included",
        "multiple_testing": "Holm adjustment across all 16 prespecified attributes",
        "county_adjustment": "none; ED county mapping not available",
        "null_assumption": "exchangeability of plot labels under the null; no causal randomized-treatment inference",
        "existing_modularity_anchors": "model c=80/83; observed resistance=88.5169799117/89.0196521577; test uses observed raw data",
        "n_significant_raw_0.05": sum(x["significant_raw_0.05"] for x in output),
        "n_significant_Holm_0.05": sum(x["significant_Holm_0.05"] for x in output),
        "input_sha256": before,
    }
    for row in output:
        print(row["attribute"], row["label"], "T=", row["resistance_high_minus_low_percentage_points"],
              "P=", row["P_exact_two_sided"], "Holm=", row["P_Holm_16_attributes"])


if __name__ == "__main__":
    main()
