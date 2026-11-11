






from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
import statistics
from pathlib import Path


HERE = Path(__file__).resolve().parent
DEFAULT_INPUT = HERE.parents[1] / "01_Primary_recovery/inputs"
ATTRIBUTES = [
    ("B", "Pollination", 2),
    ("C", "Herbivory control", 3),
    ("D", "Canopy energy flux", 2),
    ("E", "Canopy interactions", 2),
    ("F", "Ground-active energy flux", 3),
    ("G", "Ground-active interactions", 2),
    ("H", "Decomposition", 3),
    ("I", "Fungal channel", 3),
    ("J", "Bacterial channel", 4),
    ("K", "SCC size", 2),
    ("M", "Error sensitivity", 3),
    ("N", "Attack sensitivity", 3),
    ("O", "Directed connectance", 3),
    ("P", "Modularity", 3),
    ("Q", "Nestedness", 2),
    ("R", "AUC", 3),
]
FLUX_CODES = {"B", "C", "D", "F", "H", "I", "J"}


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


def main():
    parser = argparse.ArgumentParser(description="Compare intact reference attributes between landscape groups")
    parser.add_argument("--inputs", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    sources = {name: args.inputs / name for name in (
        "intact_plot_values.csv", "intact_landscape.csv", "group_definition.csv"
    )}
    before = {str(path): sha256(path) for path in sources.values()}
    observations = read_csv(sources["intact_plot_values.csv"])
    landscapes = read_csv(sources["intact_landscape.csv"])
    definition = read_csv(sources["group_definition.csv"])
    cutoff = float(definition[0]["cutoff_percent"])
    by_id = {row["plot_id"]: row for row in observations}
    groups = {row["plot_id"]: row for row in landscapes}
    assert len(by_id) == len(observations) == len(groups) == len(landscapes) == 10
    assert set(by_id) == set(groups) == {f"NG-{i}" for i in range(1, 11)}
    assert all(row["state"] == "NG" for row in observations)
    for row in landscapes:
        expected = "high" if float(row["cover_percent"]) >= cutoff else "low"
        assert row["landscape"] == expected
        assert math.isclose(
            sum(float(row[k]) for k in ("Nature", "Shrub", "River")),
            float(row["cover_percent"]), abs_tol=1e-8,
        )
    ordered_ids = sorted(by_id, key=lambda x: int(x.split("-")[1]))
    high_ids = [p for p in ordered_ids if groups[p]["landscape"] == "high"]
    low_ids = [p for p in ordered_ids if groups[p]["landscape"] == "low"]
    assert high_ids == ["NG-2", "NG-5", "NG-6", "NG-9"]
    assert (len(high_ids), len(low_ids)) == (4, 6)
    plot_ids = high_ids + low_ids
    n_high, n_low = len(high_ids), len(low_ids)
    splits = list(itertools.combinations(range(len(plot_ids)), n_high))
    assert len(splits) == math.comb(10, 4) == 210
    all_indices = set(range(len(plot_ids)))
    results, permutation_rows, plot_rows = [], [], []
    for code, label, decimals in ATTRIBUTES:
        factor = 2.0 if code in FLUX_CODES else 1.0
        raw = [float(by_id[p][code]) for p in plot_ids]
        assert all(math.isfinite(x) and x >= 0 for x in raw)
        values = [x * factor for x in raw]
        high, low = values[:n_high], values[n_high:]
        delta = statistics.mean(high) - statistics.mean(low)
        perm = []
        for k, high_ix in enumerate(splits, start=1):
            low_ix = sorted(all_indices.difference(high_ix))
            difference = statistics.mean(values[i] for i in high_ix) - statistics.mean(values[i] for i in low_ix)
            perm.append(difference)
            permutation_rows.append({
                "attribute": code, "permutation_id": k,
                "high_plot_ids": ";".join(plot_ids[i] for i in high_ix),
                "high_minus_low_mean": difference,
            })
        tolerance = 1e-12 * max(1.0, abs(delta))
        extreme = sum(abs(x) >= abs(delta) - tolerance for x in perm)
        p_value = extreme / len(splits)
        assert math.isclose(perm[0], delta, rel_tol=1e-12, abs_tol=1e-12)
        assert math.isclose(statistics.mean(perm), 0.0, abs_tol=1e-10)
        results.append({
            "attribute": code, "label": label,
            "unit": "μW m⁻²" if code in FLUX_CODES else "",
            "n_high": n_high, "n_low": n_low,
            "high_mean": statistics.mean(high),
            "high_sample_SD": statistics.stdev(high),
            "low_mean": statistics.mean(low),
            "low_sample_SD": statistics.stdev(low),
            "high_minus_low_mean": delta,
            "P_exact_two_sided": p_value,
            "permutation_count": len(splits),
            "two_sided_extreme_count": extreme,
            "source_to_display_factor": factor,
            "display_decimals": decimals,
        })
        for i, plot_id in enumerate(plot_ids):
            plot_rows.append({
                "plot_id": plot_id, "landscape": groups[plot_id]["landscape"],
                "cover_percent": float(groups[plot_id]["cover_percent"]),
                "attribute": code, "label": label,
                "source_value": raw[i], "display_value": values[i],
                "source_to_display_factor": factor,
            })
    ordered = sorted(range(len(results)), key=lambda i: results[i]["P_exact_two_sided"])
    previous = 0.0
    for rank, idx in enumerate(ordered):
        previous = max(previous, min(1.0, (len(results) - rank) * results[idx]["P_exact_two_sided"]))
        results[idx]["P_Holm_16_attributes"] = previous
    display = []
    for row in results:
        d = row["display_decimals"]
        label = f'{row["label"]} ({row["unit"]})' if row["unit"] else row["label"]
        display.append({
            "Attribute": label,
            "High cover (n = 4)": f'{row["high_mean"]:.{d}f} ± {row["high_sample_SD"]:.{d}f}',
            "Low cover (n = 6)": f'{row["low_mean"]:.{d}f} ± {row["low_sample_SD"]:.{d}f}',
            "Δ mean": f'{row["high_minus_low_mean"]:.{d}f}',
            "P": f'{row["P_exact_two_sided"]:.3f}',
        })
    after = {str(path): sha256(path) for path in sources.values()}
    assert before == after
    caption = "Supplementary Table 6 | Observed attributes of intact grasslands under high and low semi-natural habitat cover."
    note = (
        "Values are observed plot-level means ±1 s.d. Flux-based attributes use the same unit conversion as Fig. 2. "
        "SCC, strongly connected component; AUC, area under the extinction curve. "
        "Intact plots were classified using the same 31.3% semi-natural habitat-cover cutoff as the primary recovery model "
        "(high cover, n = 4; low cover, n = 6). Δ mean is the high-cover minus low-cover mean. "
        "P values are from two-sided exact permutation tests enumerating all 210 allocations of 10 plots to groups of four and six."
    )
    manifest = {
        "caption": caption, "note": note,
        "columns": list(display[0]), "rows": display,
        "high_plot_ids": high_ids, "low_plot_ids": low_ids,
        "cutoff_percent": cutoff, "sample_unit": "independent intact grassland plot",
        "statistic": "absolute high-cover minus low-cover mean difference on the observed attribute scale",
        "P_definition": "count(abs(T_perm) >= abs(T_observed)) / 210; observed assignment included",
        "multiple_testing": "Holm adjustment across all 16 attributes retained in the numeric results",
        "n_significant_raw_0.05": sum(row["P_exact_two_sided"] < .05 for row in results),
        "n_significant_Holm_0.05": sum(row["P_Holm_16_attributes"] < .05 for row in results),
        "input_sha256": before,
        "input_unchanged": True,
    }
    args.output.mkdir(parents=True, exist_ok=True)
    write_csv(args.output / "Supplementary_Table_6.csv", results)
    write_csv(args.output / "Supplementary_Table_6_display.csv", display)
    write_csv(args.output / "intact_all_210_assignments.csv", permutation_rows)
    write_csv(args.output / "intact_plot_observations.csv", plot_rows)
    (args.output / "table6_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(manifest, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
