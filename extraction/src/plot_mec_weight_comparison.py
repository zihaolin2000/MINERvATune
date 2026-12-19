"""Compare standalone FSI, low-recoil, and full tune weights on the PRL 2p2h grids."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D

from extract_event_rates import AXES, MEC_COMPONENT_WEIGHTS, TUNE_VERSIONS, load_prl_binning
from plot_mad_tune_comparison import read_prediction


CHANNEL_LABELS = {
    "inclusive": "True 2p2h",
    "pn": "True 2p2h pn (pre-FSI)",
    "pp": "True 2p2h pp (pre-FSI)",
}
WEIGHTS = {
    "unweighted_": ("Unweighted GENIE v2", "#333333", "--"),
    "fsi_only_": ("Elastic FSI only", "#0072B2", "-."),
    "low_recoil_only_": ("Low-recoil 2p2h only", "#009E73", ":"),
    "": ("Full v4.4.1", "#D55E00", "-"),
}


def plot(directory, output, channels):
    report = json.loads((directory / "run_report.json").read_text())
    if report.get("tune_version") not in TUNE_VERSIONS or report.get("mec_weight_components") != MEC_COMPONENT_WEIGHTS:
        raise ValueError("Expected a supported tune export with standalone 2p2h weights")
    weights = {**WEIGHTS, "": (f"Full v{report['tune_version']}", *WEIGHTS[""][1:])}
    axes_labels = {
        "emu": "Muon energy (GeV)", "pz": "Muon p∥ (GeV/c)",
        "q0qe": "q₀ QE (GeV)", "pt": "Muon pT (GeV/c)",
    }
    channel_columns = {
        channel: "true_2p2h" if channel == "inclusive" else f"true_2p2h_{channel}"
        for channel in channels
    }
    columns = [prefix + column for column in channel_columns.values() for prefix in WEIGHTS]
    grids = load_prl_binning(Path(report["prl_errata_release"]))
    predictions = {
        name: read_prediction(directory / f"{name}.csv", boundaries, data.keys(), columns)
        for name, (boundaries, data, _) in grids.items()
    }
    coverage = f"{report['entries']:,} Truth entries"
    if not report["complete_sample"]:
        coverage += " (diagnostic)"
    legend = [Line2D([0], [0], label=label, color=color, linestyle=style)
              for label, color, style in weights.values()]

    with output.open("xb") as stream, PdfPages(stream) as pdf:
        for channel, column in channel_columns.items():
            for name, (_, data, _) in grids.items():
                primary, secondary, _ = AXES[name]
                rows = predictions[name]
                for lower, upper in sorted({b[4:] for b in data}):
                    panels = sorted({b[2:4] for b in data if b[4:] == (lower, upper)})
                    fig, axes = plt.subplots((len(panels) + 2) // 3, 3, figsize=(12, 9), sharex=True)
                    for ax, panel in zip(axes.flat, panels):
                        bins = sorted(b for b in data if b[2:] == (*panel, lower, upper))
                        centers = [(b[0] + b[1]) / 2 for b in bins]
                        for prefix, (_, color, style) in WEIGHTS.items():
                            ax.plot(centers, [rows[b][prefix + column] * 1e39 for b in bins],
                                    color=color, linestyle=style)
                        ax.set_title(f"{panel[0]:g}–{panel[1]:g}")
                        ax.tick_params(direction="in", top=True, right=True)
                        ax.set_ylim(bottom=0)
                    for ax in list(axes.flat)[len(panels):]:
                        ax.set_visible(False)
                    fig.suptitle(f"{CHANNEL_LABELS[channel]} | {axes_labels[primary]} {lower:g}–{upper:g}"
                                 f" | Panels in {axes_labels[secondary]}\n"
                                 f"{report['signal_definition']} CH signal | {coverage}", fontsize=12)
                    fig.supxlabel("SumTp (GeV)", y=.10)
                    units = "GeV³" if name == "q0qeemusumtp" else "(GeV³/c²)"
                    fig.supylabel(f"d³σ (10⁻³⁹ cm²/nucleon/{units})", x=.02)
                    fig.legend(handles=legend, loc="lower center", bbox_to_anchor=(.5, .025),
                               ncol=4, frameon=False)
                    fig.subplots_adjust(left=.10, right=.98, bottom=.16, top=.88, wspace=.32, hspace=.44)
                    pdf.savefig(fig)
                    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xsec-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--channel", choices=tuple(CHANNEL_LABELS), action="append",
                        help="Include only the specified channel, repeatable")
    args = parser.parse_args()
    plot(args.xsec_dir, args.output, args.channel or tuple(CHANNEL_LABELS))
