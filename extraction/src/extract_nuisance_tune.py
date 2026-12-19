"""Apply the reproducible subset of the MINERvA tune to a GENIE v2 NUISANCE file."""

import argparse
import csv
import json
from math import prod
from os import environ
from pathlib import Path
import sys

import awkward as ak
import numpy as np
import uproot

from extract_event_rates import load_prl_binning, signal_selection
from mnv_tune_components import LowRecoil2p2h, z_expansion_weight

HERE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(HERE.parent / "minerva_3dxsec/grid_workflow"))
try:
    from extract import check_scales, histograms, required, variables
finally:
    sys.path.pop(0)

OBSERVABLES = {"q0qe": "q0qeemusumtp", "ptpz": "ptpzsumtp"}
AXES = {"q0qe": ("emu", "q0qe", "sumtp"), "ptpz": ("pz", "pt", "sumtp")}
PION_MODES = (11, 12, 13, 15, 16, 21)
APPLIED = ("low_recoil_2p2h", "qe_rpa", "qe_z_expansion")
UNAVAILABLE = {
    "genie_pion": "no GENIE Rvn1pi, Rvp1pi, or MaRES variation arrays",
    "elastic_fsi": "no complete GENIE record with status and ancestry for MAT FSI",
}


class FlatTune:
    """MAT calibration functions on flat-tree truth variables in GeV."""

    def __init__(self):
        import ROOT

        install = Path(environ["CODE"]) / "opt"
        calibration = Path(environ["MPARAMFILESROOT"]) / "data/Reweight"
        for library in ("libMAT", "libMAT-MINERvA"):
            if ROOT.gSystem.Load(str(install / "lib" / library)) < 0:
                raise RuntimeError(f"Could not load {library}")
        if not hasattr(ROOT, "NuisanceTuneRpa"):
            ROOT.gInterpreter.AddIncludePath(str(install / "include"))
            if not ROOT.gInterpreter.Declare("""
#include "PlotUtils/weightRPA.h"
double NuisanceTuneRpa(int z, double q0, double q3) {
    return PlotUtils::weightRPA_cv_and_var(true, z, 14, true).getWeight(q0, q3);
}
"""):
                raise RuntimeError("Could not load the MAT RPA calculator")
        self.rpa = ROOT.NuisanceTuneRpa
        self.mec = LowRecoil2p2h.from_file(
            calibration / "fit-mec-2d-noScaleDown-penalty00300-best-fit.txt"
        )
        self.file = ROOT.TFile.Open(str(calibration / "Z_Expansion_Reweight_v2126.root"), "READ")
        if not self.file or self.file.IsZombie():
            raise OSError("Could not read the MAT axial calibration")
        self.axial = self.file.Get("zexpvar")
        if not self.axial:
            raise ValueError("MAT axial calibration lacks zexpvar")

    def weights(self, mode, z, q0, q3, q2):
        if mode == 1:
            rpa = self.rpa(int(z), q0, q3) if z >= 6 else 1.0
            return rpa * z_expansion_weight(1, q2 * 1e6, self.axial)
        if mode == 2:
            return self.mec.weight(8, int(z), q0 * 1e3, q3 * 1e3)
        return 1.0


def extract(args):
    config = json.loads(args.config.read_text())
    if config["branches"]["scale"] != "fScaleFactor" or config["branches"]["weight"] is not None:
        raise ValueError("Expected fScaleFactor as the sole base weight in the flat-tree config")
    selection = signal_selection(config["selection"], "dan")
    # The sibling extractor uses numeric bounds. Infinities impose no energy window.
    config["selection"] = dict(selection, enu_min=-np.inf, enu_max=np.inf)
    release = load_prl_binning(args.release_dir)
    output = args.output.resolve()
    if not output.is_relative_to(HERE) or output.exists():
        raise ValueError("Expected a new output directory inside minerva_tune")

    tune = FlatTune()
    totals = {}
    channels = ("total", "true_ccqe", "true_2p2h", "true_pion", "other", "unweighted_total")
    in_range = dict.fromkeys(OBSERVABLES, 0)
    selected_count = 0
    branches = sorted(set(required(config)) | {"cc", "Mode", "tgta", "tgtz", "Q2", "q0", "q3", "RWWeight"})

    with uproot.open(args.input, handler=uproot.source.file.MemmapSource) as source:
        tree = source[config["tree"]]
        missing = set(branches) - set(tree.keys())
        if missing:
            raise ValueError(f"Flat tree is missing {sorted(missing)}")
        entries = tree.num_entries if args.max_entries is None else min(args.max_entries, tree.num_entries)
        if entries <= 0:
            raise ValueError("Empty input")
        seen = 0
        for arrays in tree.iterate(branches, entry_stop=entries, step_size=config["step_size"],
                                   library="ak", how=dict):
            def column(name):
                return ak.to_numpy(arrays[name])

            values, _, signal = variables(arrays, config)
            base = check_scales(column("fScaleFactor"), seen)
            seen += len(base)
            if np.any(column("RWWeight") != 1):
                raise ValueError("Expected a nominal GENIE v2 file with unit RWWeight")
            z, a = column("tgtz"), column("tgta")
            carbon = (z == 6) & (a == 12)
            hydrogen = (z == 1) & (a == 1)
            target = carbon if args.target == "c12" else carbon | hydrogen
            cosine = column(config["branches"]["cosmu"])
            signal &= (column("cc") == 1) & target & (cosine > np.cos(np.deg2rad(20)))
            selected_count += int(signal.sum())
            mode = column("Mode")
            qe, mec, pion = mode == 1, mode == 2, np.isin(mode, PION_MODES)
            masks = (signal, signal & qe, signal & mec, signal & pion,
                     signal & ~(qe | mec | pion), signal)
            q0, q3, q2 = (column(key) for key in ("q0", "q3", "Q2"))
            if not all(np.isfinite(x[signal]).all() for x in (q0, q3, q2)):
                raise ValueError("Nonfinite signal transfer")
            weighted = base.copy()
            for i in np.flatnonzero(signal & (qe | mec)):
                weighted[i] *= tune.weights(mode[i], z[i], float(q0[i]), float(q3[i]), float(q2[i]))
            if not np.isfinite(weighted[signal]).all():
                raise ValueError("Nonfinite tune weight")

            for key, name in OBSERVABLES.items():
                _, _, edges = release[name]
                bin_config = {"bins": dict(config["bins"], **edges)}
                # Use the existing extractor's bins and upper-edge convention.
                for channel, mask in zip(channels, masks):
                    weights = base if channel == "unweighted_total" else weighted
                    binned, counts = histograms(values, weights, mask, bin_config)
                    accumulated = totals.setdefault(key, {})
                    if channel not in accumulated:
                        accumulated[channel] = binned[key]
                    else:
                        accumulated[channel] += binned[key]
                    if channel == "total":
                        in_range[key] += counts[key]
        if seen != entries:
            raise RuntimeError("Incomplete flat-tree scan")

    output.mkdir()
    for key, name in OBSERVABLES.items():
        boundaries, published_rows, edges = release[name]
        indices = [{edge: i for i, edge in enumerate(edges[axis][:-1])}
                   for axis in reversed(AXES[key])]
        with (output / f"{name}.csv").open("x", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow([*boundaries, *channels])
            for bounds in published_rows:
                index = tuple(lookup[lo] for lookup, lo in zip(indices, bounds[::2]))[::-1]
                volume = prod(hi - lo for lo, hi in zip(bounds[::2], bounds[1::2]))
                writer.writerow([*bounds, *(totals[key][channel][index] / volume for channel in channels)])
    report = dict(
        input=str(args.input.resolve()), tree=config["tree"], generator="geniev2",
        entries=entries, tree_entries=tree.num_entries, complete_sample=entries == tree.num_entries,
        selected=selected_count, in_range=in_range, target=args.target, selection=selection,
        release=str(args.release_dir.resolve()), config=str(args.config.resolve()),
        tune="partial MINERvA generator tune", applied=APPLIED, unavailable=UNAVAILABLE,
        flux="native input flux via fScaleFactor; no additional flux weight",
        normalization="fScaleFactor per event divided by bin volume; no subset rescaling",
        reweighting_enabled=False,
    )
    with (output / "run_report.json").open("x") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
    print(f"Selected {selected_count:,} of {entries:,} flat-tree entries.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--release-dir", required=True, type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--target", choices=("ch", "c12"), default="ch")
    parser.add_argument("--max-entries", type=int)
    args = parser.parse_args()
    if args.max_entries is not None and args.max_entries <= 0:
        parser.error("--max-entries must be positive")
    extract(args)


if __name__ == "__main__":
    main()
