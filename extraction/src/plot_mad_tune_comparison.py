"""Overlay nominal and v4.4.1 MAD predictions on the PRL Errata grids."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D

from extract_event_rates import AXES, TUNE_VERSIONS, load_prl_binning


CURVES = {
    "total": ("Total", "#252525"),
    "true_ccqe": ("True QE", "#0072B2"),
    "true_2p2h": ("True 2p2h", "#D55E00"),
    "true_pion": ("Pion production", "#009E73"),
}
MEC_CURVES = {
    "true_2p2h_pn": ("2p2h pn (pre-FSI)", "#8B3FA8"),
    "true_2p2h_pp": ("2p2h pp (pre-FSI)", "#906600"),
}


def read_prediction(path, boundaries, keys, columns):
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        missing = set(columns) - set(reader.fieldnames)
        if missing:
            raise ValueError(f"{path} lacks {sorted(missing)}")
        rows = {}
        for row in reader:
            b = tuple(float(row[key]) for key in boundaries)
            if b in rows:
                raise ValueError(f"Duplicate bin {b} in {path}")
            rows[b] = {key: float(row[key]) for key in columns}
    if rows.keys() != keys:
        raise ValueError(f"{path} does not match the released PRL bin grid")
    return rows


def plot(tuned_dir, output, nominal_dir=None):
    tuned = json.loads((tuned_dir / "run_report.json").read_text())
    if tuned.get("tune_version") not in TUNE_VERSIONS:
        raise ValueError("Expected a supported MINERvA tune")
    version = tuned["tune_version"]
    nominal = tuned if nominal_dir is None else json.loads((nominal_dir / "run_report.json").read_text())
    if nominal_dir is not None and nominal.get("weight") != "GENIE v2 unit event weights":
        raise ValueError("The separate nominal input must use unit event weights")
    pair_definition = tuned.get("mec_pair_definition")
    if pair_definition and pair_definition != nominal.get("mec_pair_definition"):
        raise ValueError("Use the same pre-FSI 2p2h pair definition for both inputs")
    curves = {**CURVES, **MEC_CURVES} if pair_definition else CURVES
    for key in ("samples", "truth_sample", "reco_cuts", "fiducial_cut", "normalization"):
        if tuned[key] != nominal[key]:
            raise ValueError(f"Reports differ on {key}")
    same_selection = tuned["selection"] == nominal["selection"]
    selection = (f"Both: {tuned['signal_definition']} signal" if same_selection else
                 f"Unweighted: {nominal['signal_definition']} signal | v{version}: {tuned['signal_definition']} signal")
    coverage = f"{tuned['entries']:,} Truth entries"
    if not tuned["complete_sample"]:
        coverage += " (diagnostic)"
    for_plot = []
    for name, (boundaries, data, _) in load_prl_binning(Path(tuned["prl_errata_release"])).items():
        adjusted = read_prediction(tuned_dir / f"{name}.csv", boundaries, data.keys(), curves)
        raw_columns = {key: f"unweighted_{key}" if nominal_dir is None else key for key in curves}
        raw = read_prediction((nominal_dir or tuned_dir) / f"{name}.csv",
                              boundaries, data.keys(), raw_columns.values())
        for_plot.append((name, data, adjusted, raw, raw_columns))

    tuned_label = tuned.get("tuned_plot_label", f"MnvTune v{version}")
    if tuned.get("elastic_fsi_interaction_types") == [1]:
        tuned_label += " (QE-only FSI)"
    legend = [Line2D([0], [0], color=color, label=label) for label, color in curves.values()]
    legend.extend([
        Line2D([0], [0], color="black", linestyle="--", label="Unweighted GENIE v2"),
        Line2D([0], [0], color="black", linestyle="-", label=tuned_label),
        Line2D([0], [0], color="black", marker=".", linestyle="none", label="MINERvA PRL Errata"),
    ])
    with output.open("xb") as stream, PdfPages(stream) as pdf:
        for name, data, adjusted, raw, raw_columns in for_plot:
            axis = {"emu": "Muon energy (GeV)", "pz": "Muon p∥ (GeV/c)",
                    "q0qe": "q₀ QE (GeV)", "pt": "Muon pT (GeV/c)"}
            primary, secondary, _ = AXES[name]
            data_col = next(key for key in next(iter(data.values())) if key.startswith("cross section "))
            error_col = next(key for key in next(iter(data.values())) if key.startswith("total uncertainty "))
            for lower, upper in sorted({b[4:] for b in data}):
                panels = sorted({b[2:4] for b in data if b[4:] == (lower, upper)})
                fig, axes = plt.subplots((len(panels) + 2) // 3, 3, figsize=(12, 9), sharex=True)
                for ax, panel in zip(axes.flat, panels):
                    bins = sorted(b for b in data if b[2:] == (*panel, lower, upper))
                    centers = [(b[0] + b[1]) / 2 for b in bins]
                    for channel, (_, color) in curves.items():
                        ax.plot(centers, [raw[b][raw_columns[channel]] * 1e39 for b in bins],
                                color=color, linestyle="--")
                        ax.plot(centers, [adjusted[b][channel] * 1e39 for b in bins], color=color)
                    ax.errorbar(centers, [float(data[b][data_col]) * 1e39 for b in bins],
                                yerr=[float(data[b][error_col]) * 1e39 for b in bins],
                                color="black", fmt=".", markersize=4, zorder=5)
                    ax.set_title(f"{panel[0]:g}–{panel[1]:g}")
                    ax.tick_params(direction="in", top=True, right=True)
                for ax in list(axes.flat)[len(panels):]:
                    ax.set_visible(False)
                fig.suptitle(f"{axis[primary]} {lower:g}–{upper:g} | Panels in {axis[secondary]}\n"
                             f"{selection} | {coverage}", fontsize=12)
                fig.supxlabel("SumTp (GeV)", y=.10)
                fig.supylabel(f"{data_col} × 10³⁹", x=.02)
                fig.legend(handles=legend, loc="lower center", bbox_to_anchor=(.5, .018),
                           ncol=5 if pair_definition else 4, frameon=False)
                fig.subplots_adjust(left=.10, right=.98, bottom=.16, top=.88, wspace=.32, hspace=.44)
                pdf.savefig(fig)
                plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tuned-dir", required=True, type=Path)
    parser.add_argument("--nominal-dir", type=Path, help="Separate unit-weight export, if needed")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    plot(args.tuned_dir, args.output, args.nominal_dir)
