







from __future__ import annotations

import argparse
import hashlib
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator

ROOT = Path(__file__).resolve().parents[1]
LATEST = ROOT.parents[1]
LINKS_CSV = ROOT / "inputs/saved_plot_energy_links.csv"
PLOTS = [f"{state}-{i}" for state in ("ED", "NG") for i in range(1, 11)]
CHANNELS = {
    "Living plant": "Resources: Living plant material",
    "Decomposition": "Resources: Leaf and root litter",
    "Fungal channel": "Resources: Fungi",
    "Bacterial channel": "Resources: Bacteria",
    "Soil organic matter": "Resources: Soil organic matter",
    "Predation": None,
}
COLORS = {
    "Living plant": "#5EAD90", "Decomposition": "#DB943F",
    "Predation": "#C44D27", "Fungal channel": "#674A27",
    "Bacterial channel": "#F4DE42", "Soil organic matter": "#A6A6A6",
}


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def extract() -> tuple[pd.DataFrame, dict]:
    for folder in ("inputs", "results", "figures"):
        (ROOT / folder).mkdir(parents=True, exist_ok=True)
    records, audits = [], []
    manifest = {str(p.relative_to(ROOT)): digest(p) for p in (LINKS_CSV,)}
    saved_edges = pd.read_csv(LINKS_CSV, float_precision="round_trip")
    assert set(saved_edges.plot_id) == set(PLOTS)
    for plot in PLOTS:
        edges = saved_edges.loc[saved_edges.plot_id.eq(plot)].drop(columns="plot_id").copy()
        required = ["Predator", "Prey", "Interaction", "Prey.BroadCategory", "Predator.BroadCategory"]
        assert set(required).issubset(edges.columns), (plot, edges.columns.tolist())
        assert not edges.duplicated(["Predator", "Prey"]).any(), plot
        assert np.isfinite(edges.Interaction).all() and (edges.Interaction >= 0).all()
        resource_mask = edges["Prey.BroadCategory"].eq("Resource")
        assert set(edges.loc[resource_mask, "Prey"]).issubset(set(CHANNELS.values())), plot
        assert not edges["Predator.BroadCategory"].eq("Resource").any(), plot
        record = {"plot_id": plot, "state": plot.split("-")[0]}
        for channel, resource in CHANNELS.items():
            mask = ~resource_mask if resource is None else edges.Prey.eq(resource)
            record[channel] = float(edges.loc[mask, "Interaction"].sum())
        record["Total"] = float(edges.Interaction.sum())
        record["Canopy"] = float(edges.loc[edges["Predator.BroadCategory"].eq("Canopy arthropods"), "Interaction"].sum())
        record["Ground-active"] = float(edges.loc[edges["Predator.BroadCategory"].eq("Ground-active arthropods"), "Interaction"].sum())
        channel_sum = sum(record[c] for c in CHANNELS)
        assert np.isclose(channel_sum, record["Total"], rtol=1e-12, atol=1e-10)
        assert np.isclose(record["Canopy"] + record["Ground-active"], record["Total"], rtol=1e-12, atol=1e-10)
        audits.append({"plot_id": plot, "number_of_links": len(edges), "duplicate_links": 0,
                       "component_sum_minus_total": channel_sum-record["Total"],
                       "compartment_sum_minus_total": record["Canopy"]+record["Ground-active"]-record["Total"]})
        records.append(record)
    data = pd.DataFrame(records)
    assert data.plot_id.is_unique and set(data.plot_id) == set(PLOTS)
    assert data.groupby("state").size().to_dict() == {"ED": 10, "NG": 10}
    data.to_csv(ROOT / "results/figure2_plot_values_raw.csv", index=False)
    return data, manifest


def point_segment_distance(point, start, end):
    direction = end-start
    ratio = np.clip(np.dot(point-start, direction)/np.dot(direction, direction), 0, 1)
    return np.linalg.norm(point-(start+ratio*direction))


def audit_points(fig, ax, group, x, y, figure_name, marker_size, marker_linewidth,
                 errorbar_orientation, mean, sd, errorbar_position, capsize, rows,
                 allow_errorbar_overlap=False):
    
    fig.canvas.draw()
    xy = np.column_stack([x, y])
    positions = ax.transData.transform(xy)*72/fig.dpi
    diameter = np.sqrt(marker_size)+marker_linewidth
    distances = np.sqrt(np.sum((positions[:, None, :]-positions[None, :, :])**2, axis=2))
    np.fill_diagonal(distances, np.inf)
    assert len(group) == 10 and group.plot_id.is_unique
    assert np.all(distances > diameter), (figure_name, group.state.iloc[0], distances.min(), diameter)
    flux_values = np.asarray(y if errorbar_orientation == "vertical" else x)
    assert np.array_equal(flux_values, group.Total.to_numpy()), "Flux coordinates changed"
    if errorbar_orientation == "vertical":
        endpoints = np.array([[errorbar_position, mean-sd], [errorbar_position, mean+sd]])
        ends = ax.transData.transform(endpoints)*72/fig.dpi
        capvector = np.array([capsize, 0])
    else:
        endpoints = np.array([[mean-sd, errorbar_position], [mean+sd, errorbar_position]])
        ends = ax.transData.transform(endpoints)*72/fig.dpi
        capvector = np.array([0, capsize])
    segments = [(ends[0], ends[1]), (ends[0]-capvector, ends[0]+capvector),
                (ends[1]-capvector, ends[1]+capvector)]
    for idx, (_, record) in enumerate(group.iterrows()):
        error_clearance = min(point_segment_distance(positions[idx], a, b) for a, b in segments)-diameter/2-0.8
        if not allow_errorbar_overlap:
            assert error_clearance > 0, (figure_name, record.plot_id, error_clearance)
        rows.append({"figure": figure_name, "state": record.state, "plot_id": record.plot_id,
                     "display_flux": record.Total, "point_x": x[idx], "point_y": y[idx],
                     "flux_coordinate": "y" if errorbar_orientation == "vertical" else "x",
                     "flux_coordinate_unchanged": True,
                     "marker_diameter_pt": diameter,
                     "nearest_other_marker_center_pt": distances[idx].min(),
                     "nearest_other_marker_gap_pt": distances[idx].min()-diameter,
                     "minimum_errorbar_clearance_pt": error_clearance,
                     "no_marker_overlap": True, "no_errorbar_overlap": bool(error_clearance > 0)})


def compact_strip_offsets(fig, ax, flux, marker_size=48, marker_linewidth=.8):
    
    fig.canvas.draw()
    candidates = (0.0, .075, -.075)
    separation = np.sqrt(marker_size) + marker_linewidth + .35
    offsets = np.zeros(len(flux), dtype=float)
    placed = []
    for index in np.argsort(flux, kind="stable"):
        for value in candidates:
            position = ax.transData.transform((flux[index], value))*72/fig.dpi
            if all(np.linalg.norm(position-other) > separation for other in placed):
                offsets[index] = value
                placed.append(position)
                break
        else:
            raise AssertionError("Compact point positions would overlap")
    assert np.max(np.abs(offsets)) <= .075
    return offsets


def draw(data: pd.DataFrame, unit_label: str) -> None:
    unit_label = unit_label.replace("m⁻²", r"m$^{-2}$")
    plt.rcParams.update({"font.family": "Arial", "font.size": 18,
                         "axes.linewidth": 1.2, "axes.labelsize": 20,
                         "xtick.labelsize": 18, "ytick.labelsize": 18,
                         "pdf.fonttype": 42, "ps.fonttype": 42,
                         "savefig.facecolor": "white"})
    names = {"ED": "Severely degraded grassland", "NG": "Intact grassland"}
    legend_order = ["Living plant", "Decomposition", "Predation", "Fungal channel", "Bacterial channel", "Soil organic matter"]
    handles = [Patch(facecolor=COLORS[channel], edgecolor="#5B5B5B", linewidth=.6,
                     label=channel) for channel in legend_order]
    
    
    
    layout_rows = []
    fig, axes = plt.subplots(2, 1, figsize=(11, 7.2))
    fig.subplots_adjust(left=.095, right=.955, top=.88, bottom=.27, hspace=.50)
    for ax, state in zip(axes, ("ED", "NG")):
        group = data[data.state.eq(state)].copy()
        left_edge = 0
        for channel in CHANNELS:
            width = group[channel].mean()
            ax.barh(0, width, height=.18, left=left_edge, color=COLORS[channel],
                   edgecolor="#555555", linewidth=.65, zorder=2)
            left_edge += width
        mean, sd = group.Total.mean(), group.Total.std(ddof=1)
        ax.errorbar(mean, 0, xerr=sd, color="black", lw=1.6, capsize=6,
                    capthick=1.4, fmt="none", zorder=3)
        limit = max(group.Total.max(), mean+sd)*1.12
        ax.set_xlim(0, limit)
        ax.set_ylim(-.60, .60)
        ax.set_yticks([])
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=4))
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="x", length=5, width=1.2, labelsize=14)
        ax.set_title(names[state], loc="left", fontsize=16, pad=10)
        ax.text(1, 1.07, f"{mean:.2f} ± {sd:.2f}; $n$ = 10", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=14)
        offsets = compact_strip_offsets(fig, ax, group.Total.to_numpy())
        ax.scatter(group.Total, offsets, s=48, color="black", edgecolors="white",
                   linewidths=.8, zorder=4)
        audit_points(fig, ax, group, group.Total.to_numpy(), offsets, "stacked_columns", 48, .8,
                     "horizontal", mean, sd, 0, 6, layout_rows, allow_errorbar_overlap=True)
    fig.supxlabel(unit_label, x=.53, y=.16, fontsize=16)
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.53, .025), ncol=3,
               frameon=False, handlelength=1.25, handleheight=1, columnspacing=1.6,
               fontsize=13)
    for extension in ("pdf", "png"):
        fig.savefig(ROOT / f"figures/Figure2_stacked_bars_with_individual_points.{extension}", dpi=600)
    plt.close(fig)

    write_layout(layout_rows)


def write_layout(layout_rows):
    layout = pd.DataFrame(layout_rows)
    assert layout.groupby(["figure", "state"]).size().eq(10).all()
    assert not layout.duplicated(["figure", "plot_id"]).any()
    layout.to_csv(ROOT / "results/figure2_point_layout.csv", index=False)
    (ROOT / "results/figure2_point_layout_validation.json").write_text(json.dumps({
        "points_per_figure": {"stacked_columns": 20},
        "points_per_state_per_figure": 10,
        "unique_plot_ids_per_figure": 20,
        "all_flux_coordinates_unchanged": True,
        "all_point_markers_nonoverlapping": True,
        "all_points_clear_of_SD_whiskers": bool(layout.no_errorbar_overlap.all()),
        "stacked_SD_point_overlap_permitted": True,
        "minimum_marker_gap_pt": float(layout.nearest_other_marker_gap_pt.min()),
        "minimum_errorbar_clearance_pt": float(layout.minimum_errorbar_clearance_pt.min()),
        "figure_inches": {"stacked_columns": [11, 7.2]},
        "stacked_orientation": "horizontal; observed flux on x; two states arranged vertically",
        "stacked_point_vertical_extent": [-.075, .075],
        "stacked_bar_vertical_extent": [-.09, .09],
        "stacked_noncentral_points": int((layout.loc[layout.figure.eq('stacked_columns'), 'point_y'].abs() > 1e-12).sum()),
        "stacked_SD_row": 0
    }, indent=2))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--audit-only", action="store_true")
    parser.add_argument("--stacked-only", action="store_true", help="Redraw only absolute-flux stacked bars from unchanged exported display values")
    parser.add_argument("--scale", type=float, default=1.0)
    parser.add_argument("--unit-label", default="Energy flux (standardized sampling effort)")
    args = parser.parse_args()
    if args.stacked_only:
        preserved_paths = [ROOT / "results/figure2_plot_values_display.csv"]
        before = {str(path.relative_to(ROOT)): digest(path) for path in preserved_paths}
        display = pd.read_csv(preserved_paths[0], float_precision="round_trip")
        assert display.plot_id.is_unique and set(display.plot_id) == set(PLOTS)
        draw(display, args.unit_label)
        assert all(digest(ROOT / path) == sha for path, sha in before.items())
        (ROOT / "results/stacked_layout_update_check.json").write_text(json.dumps({
            "figure_inches": [11, 7.2], "bar_height": .18,
            "orientation": "horizontal", "flux_axis": "x",
            "point_vertical_extent": [-.075, .075], "SD_row": 0,
            "all_20_plot_flux_values_preserved": True,
            "display_data_unchanged": True,
            "preserved_sha256": before}, indent=2))
        return
    raw, manifest = extract()
    summary = raw.groupby("state")[[*CHANNELS, "Total", "Canopy", "Ground-active"]].agg(["mean", "std", "min", "max"])
    summary.to_csv(ROOT / "results/figure2_summary_raw.csv")
    display = raw.copy()
    for column in [*CHANNELS, "Total", "Canopy", "Ground-active"]:
        display[column] *= args.scale
    display.to_csv(ROOT / "results/figure2_plot_values_display.csv", index=False)
    display.groupby("state")[[*CHANNELS, "Total", "Canopy", "Ground-active"]].agg(["mean", "std", "min", "max"]).to_csv(ROOT / "results/figure2_summary_display.csv")
    proportions = raw[["plot_id", "state"]].copy()
    for channel in CHANNELS:
        proportions[channel] = raw[channel]/raw.Total*100
    proportions.to_csv(ROOT / "results/figure2_plot_contributions_percent.csv", index=False)
    proportions.groupby("state")[list(CHANNELS)].agg(["mean", "std"]).to_csv(ROOT / "results/figure2_contribution_summary_percent.csv")
    pd.DataFrame([{**row.to_dict(), "raw_scale": 1, "original_figure_scale": 2,
                   "Total_original_figure_scale": row.Total*2} for _, row in raw.iterrows()]).to_csv(
                       ROOT / "results/figure2_original_figure_scale_audit.csv", index=False)
    result = {"sources_sha256": manifest, "plot_counts": {"ED": 10, "NG": 10},
              "display_scale": args.scale, "unit_label": args.unit_label,
              "display_scale_interpretation": "Stored flux values are multiplied by the specified scale for display.",
              "data_source": "Previously saved pairwiseLinks plot files; no network recalculation",
              "stacking": "Six disjoint feeding channels; total is their within-plot sum",
              "SD": "Sample standard deviation of the 10 within-plot totals (ddof=1)"}
    (ROOT / "results/source_and_display_manifest.json").write_text(json.dumps(result, indent=2, ensure_ascii=False))
    print(summary[["Total", "Canopy", "Ground-active"]].to_string())
    if args.audit_only:
        return
    draw(display, args.unit_label)
    assert all(digest(ROOT / path) == before for path, before in manifest.items())
    (ROOT / "results/source_integrity_check.json").write_text(json.dumps({"all_packaged_sources_unchanged": True, "n_plot_points_per_state": 10, "n_states": 2, "n_disjoint_stacked_components": 6}, indent=2))


if __name__ == "__main__":
    main()
