#!/usr/bin/env python3








from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from decimal import Decimal, InvalidOperation
from pathlib import Path


def read_csv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        headers = reader.fieldnames or []
        if len(headers) != len(set(headers)):
            raise ValueError(f"Duplicate headers in {path.name}")
        rows = list(reader)
    if any(None in row for row in rows):
        raise ValueError(f"Unlabelled extra fields in {path.name}")
    return headers, rows


def unique_key(rows, key, label):
    ids = [row[key] for row in rows]
    duplicates = [x for x, n in Counter(ids).items() if n > 1]
    if duplicates or any(not x for x in ids):
        raise ValueError(f"Missing or duplicate IDs in {label}: {duplicates}")
    return dict(zip(ids, rows))


def num(text, label):
    try:
        value = Decimal(text.strip())
    except InvalidOperation as exc:
        raise ValueError(f"Nonnumeric value at {label}: {text!r}") from exc
    if not value.is_finite():
        raise ValueError(f"Nonfinite value at {label}: {text!r}")
    return value


def write_csv(path, records, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)


def write_json(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=Path(__file__).resolve().parents[2])
    args = parser.parse_args()
    base = args.base.resolve()
    module = base / "16_Network_covariates_null"
    raw = base / "00_Raw_arthropods/data/Arthropod_abundance_body_length.csv"
    meta = base / "01_Primary_recovery/sources/plot_metadata.csv"
    historical = base / "15_Extended_figures/inputs/Heterogeneity.csv"
    headers, taxa = read_csv(raw)
    meta_headers, metadata_rows = read_csv(meta)
    hist_headers, historical_rows = read_csv(historical)
    metadata = unique_key(metadata_rows, "plot_id", meta.name)
    history = unique_key(historical_rows, "NO", historical.name)
    expected_plots = {f"AG-{i}" for i in range(1, 51)} | {f"NG-{i}" for i in range(1, 11)} | {f"ED-{i}" for i in range(1, 11)}
    plot_columns = [h for h in headers if h.endswith("_Total")]
    plot_ids = [h.removesuffix("_Total") for h in plot_columns]
    if set(plot_ids) != expected_plots or len(plot_ids) != 70:
        raise ValueError("Raw data must contain exactly AG-1..50, NG-1..10 and ED-1..10")
    if set(metadata) != {f"AG-{i}" for i in range(1, 51)}:
        raise ValueError("Recovery metadata does not uniquely cover all 50 restored plots")
    if set(history) != set(metadata):
        raise ValueError("Historical table and recovery metadata differ in restored-plot IDs")
    unique_key(taxa, "Taxon_ID", raw.name)
    unexpected = set(headers) - {"Taxon name", "Taxon_ID"} - set(plot_columns) - {f"{x}_Mean_body_length_mm" for x in plot_ids}
    if unexpected:
        raise ValueError(f"Unexpected source columns: {sorted(unexpected)}")
    out, plot_audit, exceptional_values, blank_with_length = [], [], [], []
    for column, plot_id in zip(plot_columns, plot_ids):
        values, n_blank, n_zero, n_positive = [], 0, 0, 0
        n_noninteger, n_negative, n_blank_with_length = 0, 0, 0
        for row_number, row in enumerate(taxa, start=2):
            text = row[column]
            if not text.strip():
                n_blank += 1
                if row[f"{plot_id}_Mean_body_length_mm"].strip():
                    n_blank_with_length += 1
                    blank_with_length.append({"plot_id": plot_id, "source_row": row_number, "taxon_id": row["Taxon_ID"], "body_length_mm": row[f"{plot_id}_Mean_body_length_mm"]})
                continue
            value = num(text, f"{plot_id}, source row {row_number}")
            values.append(value)
            n_zero += value == 0
            n_positive += value > 0
            n_negative += value < 0
            n_noninteger += value != value.to_integral_value()
            if value < 0 or value != value.to_integral_value():
                exceptional_values.append({"plot_id": plot_id, "source_row": row_number, "taxon_id": row["Taxon_ID"], "value": str(value), "negative": value < 0, "noninteger": value != value.to_integral_value()})
        if not values:
            raise ValueError(f"No recorded abundance values for {plot_id}")
        if n_negative:
            raise ValueError(f"Negative abundances in {plot_id}; no silent correction permitted")
        prefix = plot_id.split("-")[0]
        state = {"AG": "restored", "NG": "intact", "ED": "severely_degraded"}[prefix]
        m = metadata.get(plot_id, {})
        record = {"plot_id": plot_id, "state": state, "county": m.get("county", ""), "age": m.get("age", ""), "cover_percent": m.get("cover_percent", ""), "landscape": m.get("landscape", ""), "taxon_richness": n_positive, "abundance_total": str(sum(values)), "n_total_blank": n_blank, "n_total_zero": n_zero, "n_total_positive": n_positive, "metadata_present": int(bool(m))}
        out.append(record)
        plot_audit.append({"plot_id": plot_id, "source_total_column": column, "taxonomic_records": len(taxa), "n_numeric": len(values), "n_blank": n_blank, "n_explicit_zero": n_zero, "n_positive": n_positive, "n_negative": n_negative, "n_noninteger": n_noninteger, "n_blank_total_with_body_length": n_blank_with_length})
    metadata_checks = []
    for plot_id, m in metadata.items():
        h = history[plot_id]
        equal = {"age": Decimal(m["age"]) == Decimal(h["Age"]), "county": Decimal(m["county"]) == Decimal(h["Block"]), "cover_percent": math.isclose(float(m["cover_percent"]), float(h["All"]), rel_tol=1e-12, abs_tol=1e-10)}
        metadata_checks.append({"plot_id": plot_id, **equal})
        if not all(equal.values()):
            raise ValueError(f"Metadata discrepancy for {plot_id}: {equal}")
    output = module / "inputs/plot_covariates.csv"
    write_csv(output, out, list(out[0]))
    write_csv(module / "results/diagnostics/preparation_plot_audit.csv", plot_audit, list(plot_audit[0]))
    write_csv(module / "results/diagnostics/preparation_exceptional_abundances.csv", exceptional_values, ["plot_id", "source_row", "taxon_id", "value", "negative", "noninteger"])
    write_csv(module / "results/diagnostics/preparation_metadata_checks.csv", metadata_checks, list(metadata_checks[0]))
    write_csv(module / "results/diagnostics/preparation_blank_total_with_length.csv", blank_with_length, ["plot_id", "source_row", "taxon_id", "body_length_mm"])
    counts = Counter(row["state"] for row in out)
    report = {
        "status": "passed", "n_taxonomic_records": len(taxa), "n_source_columns": len(headers), "n_plots": len(out), "state_counts": counts,
        "metadata_rows": len(metadata), "metadata_join_key": "exact plot_id", "metadata_present": sum(r["metadata_present"] for r in out),
        "raw_plots_without_metadata": [r["plot_id"] for r in out if not r["metadata_present"]], "metadata_ids_not_in_raw": sorted(set(metadata) - set(plot_ids)),
        "n_blank_total_cells": sum(r["n_blank"] for r in plot_audit), "n_explicit_zero_total_cells": sum(r["n_explicit_zero"] for r in plot_audit), "n_negative_total_cells": sum(r["n_negative"] for r in plot_audit), "n_noninteger_total_cells": sum(r["n_noninteger"] for r in plot_audit),
        "restored_blank_total_cells": sum(r["n_blank"] for r in plot_audit if r["plot_id"].startswith("AG-")),
        "n_blank_total_with_body_length": sum(r["n_blank_total_with_body_length"] for r in plot_audit),
        "restored_records_with_blank_totals": [{"source_row": i, "taxon_id": r["Taxon_ID"], "blank_restored_plots": [c.removesuffix("_Total") for c in plot_columns if c.startswith("AG-") and not r[c].strip()]} for i, r in enumerate(taxa, 2) if any(not r[c].strip() for c in plot_columns if c.startswith("AG-"))],
        "duplicate_taxon_ids": {x:n for x,n in Counter(r["Taxon_ID"] for r in taxa).items() if n > 1},
        "taxon_name_duplicate_values": sum(n > 1 for x,n in Counter(r["Taxon name"] for r in taxa).items()),
        "historical_metadata_comparison": "All 50 ages, counties and cover values agree; no historical network metrics copied.",
        "definitions": {
            "taxon_richness": "Number of distinct Taxon_ID records with recorded Total > 0.",
            "abundance_total": "Sum of recorded numeric Total values; retained ground-sample conversions and equal method-specific sampling effort are retained. Not absolute density and not necessarily raw individual count.",
            "blank_handling": "Source blanks remain distinguishable from explicit zeros in audit columns. Blank records make no contribution to the sum or positive-record count; they are not declared observed absences or imputed.",
            "reference_metadata": "NG and ED state assigned from explicit plot prefixes; age, county, landscape and cover left blank when absent from metadata.",
            "body_length": "Body-length fields are not included in abundance or richness calculations.",
        },
        "output_schema": {"plot_id": "Exact plot identifier", "state": "restored / intact / severely_degraded", "county": "County code for restored plots only", "age": "Restoration age in years for restored plots only", "cover_percent": "Semi-natural habitat cover in percent, not normalized", "landscape": "Existing high/low assignment copied without redefining threshold", "taxon_richness": "Positive taxonomic record count", "abundance_total": "Recorded total abundance on retained standardized scale", "n_total_blank": "Blank source Total cells", "n_total_zero": "Explicit numeric source zeros", "n_total_positive": "Source positive Total cells", "metadata_present": "1 if exact metadata row exists, 0 otherwise"},
    }
    write_json(module / "results/diagnostics/preparation_report.json", report)
    sources = [raw, meta, historical]
    manifest = [{"path": str(p.relative_to(base)), "sha256": hashlib.sha256(p.read_bytes()).hexdigest(), "bytes": p.stat().st_size, "role": "definition" if p.suffix == ".md" else "source"} for p in sources]
    manifest.append({"path": str(output.relative_to(base)), "sha256": hashlib.sha256(output.read_bytes()).hexdigest(), "bytes": output.stat().st_size, "role": "derived_plot_covariates"})
    write_json(module / "inputs/runtime_metadata/preparation_source_manifest.json", manifest)
    print(json.dumps({"output": str(output), "n_plots": len(out), "state_counts": counts, "restored_blank_total_cells": report["restored_blank_total_cells"], "n_noninteger": report["n_noninteger_total_cells"], "grand_abundance": str(sum(Decimal(r["abundance_total"]) for r in out)), "status": "passed"}, indent=2))


if __name__ == "__main__":
    main()
