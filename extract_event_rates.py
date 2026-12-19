"""Bin MINERvA master-tuple Truth signal counts and CV weighted event rates."""

import argparse
import csv
import json
from functools import partial
from math import cos, hypot, isfinite, radians, sin, sqrt
from pathlib import Path
import sys

import numpy as np

from genie_mec_pair import pre_fsi_mec_pair
from genie_spline_normalization import REFERENCE_WIDTH_GEV, TARGETS, record_reference
from mnv_tune_v441 import DEFAULT_TUNE, TUNE_VERSIONS, MinervaTune, elastic_fsi_types

AXES = {"q0qeemusumtp": ("emu", "q0qe", "sumtp"), "ptpzsumtp": ("pz", "pt", "sumtp")}
BEAM_ANGLE_RAD = -0.05887  # MAT MinervaUnits::numi_beam_angle_rad
TRACKER_Z_MM = (5980, 8422)
TRACKER_APOTHEM_MM = 850
CH_TARGETS = {(6, 12): "carbon12", (1, 1): "hydrogen1"}


def numu_ch_target(universe, *, require_tracker=False, carbon_only=False):
    """Return the first failed sample cut or the accepted target isotope."""
    if universe.GetInt("mc_incoming") != 14:
        return "sample_flavor", None
    target = CH_TARGETS.get((universe.GetInt("mc_targetZ"), universe.GetInt("mc_targetA")))
    if target is None or (carbon_only and target != "carbon12"):
        return "sample_target", None
    if not require_tracker:
        return None, target
    x, y, z = (universe.GetVecElem("mc_vtx", axis) for axis in range(3))
    if not all(map(isfinite, (x, y, z))):
        raise ValueError("Nonfinite true vertex")
    # Exact boundaries of the 2026 tutorial's truth::ZRange and truth::Apothem.
    if not (
        TRACKER_Z_MM[0] <= z <= TRACKER_Z_MM[1]
        and abs(x) < TRACKER_APOTHEM_MM
        and abs(y) < (2 * TRACKER_APOTHEM_MM - abs(x)) / sqrt(3)
    ):
        return "sample_fiducial", None
    return None, target


def load_prl_binning(directory):
    """Reuse the released-grid reader from the 3D cross-section project."""
    comparison = Path(__file__).resolve().parent.parent / "minerva_3dxsec/comparison"
    sys.path.insert(0, str(comparison))
    try:
        from prl_bins import OBSERVABLES, release_bins
    finally:
        sys.path.pop(0)
    return {name: release_bins(directory, key) for key, name in OBSERVABLES.items()}


def signal_selection(configured_selection, definition):
    if definition == "config":
        return configured_selection
    if definition == "dan-either-muon":
        selection = signal_selection(configured_selection, "dan")
        selection["allowed_pdg"] = [*selection["allowed_pdg"], -13]
        selection["allow_either_muon_charge"] = True
        return selection
    if definition == "final-state":
        return dict(signal_selection(configured_selection, "dan"), angle_max_deg=None)
    if definition == "bdt-paper":
        return dict(signal_selection(configured_selection, "dan"), angle_max_deg=None,
                    allowed_pdg=None)
    return {
        "pdgnu": 14, "pdglep": 13, "angle_max_deg": 20.0, "angle_strict": True,
        "enu_min": None, "enu_max": None, "elep_min": None, "pmu_min": None, "pz_min": None,
        # Keep the two remnant codes from the existing tuple selection.
        "allowed_pdg": [13, 2212, 2112, 22, 1000060120, 2000000101],
        "photon_energy_max_GeV": 0.010,
    }


def signal_observables(universe, selection, masses, *, preselected=False):
    """Return the first failed cut and the observables for selected events."""
    lepton = selection["pdglep"]
    either_charge = selection.get("allow_either_muon_charge", False)
    allowed_leptons = (lepton, -lepton) if either_charge else (lepton,)
    primary_lepton = universe.GetInt("mc_primaryLepton") if either_charge else lepton
    if not preselected and (
        universe.GetInt("mc_incoming") != selection["pdgnu"]
        or universe.GetInt("mc_primaryLepton") not in allowed_leptons
        or universe.GetInt("mc_current") != 1
    ):
        return "flavor_or_current", None

    emu = universe.GetElepTrue() / 1000
    angle = universe.GetThetalepTrue()
    limit = selection["angle_max_deg"]
    max_angle = radians(limit) if limit is not None else float("inf")
    if (
        not all(map(isfinite, (emu, angle)))
        or emu < masses["Mmu"]
        or (angle >= max_angle if selection.get("angle_strict") else angle > max_angle)
    ):
        return "lepton_or_neutrino_phase_space", None
    enu_min, enu_max = selection["enu_min"], selection["enu_max"]
    if enu_min is not None or enu_max is not None:
        enu = universe.GetEnuTrue() / 1000
        if (not isfinite(enu) or (enu_min is not None and enu < enu_min)
                or (enu_max is not None and enu > enu_max)):
            return "lepton_or_neutrino_phase_space", None

    pdgs = list(universe.GetVecInt("mc_FSPartPDG"))
    energies = list(universe.GetVecDouble("mc_FSPartE"))
    count = universe.GetInt("mc_nFSPart")
    if count < 0 or min(len(pdgs), len(energies)) < count:
        raise ValueError("mc_nFSPart exceeds the final-state arrays or is negative")
    pdgs = pdgs[:count]
    energies = [energy / 1000 for energy in energies[:count]]
    if not all(map(isfinite, energies)):
        raise ValueError("Nonfinite final-state particle energy")
    photon_max = selection["photon_energy_max_GeV"]
    if any(
        (selection["allowed_pdg"] is not None and pdg not in selection["allowed_pdg"])
        or (pdg == 22 and photon_max is not None and energy >= photon_max)
        for pdg, energy in zip(pdgs, energies)
    ):
        return "final_state", None

    final_lepton = primary_lepton if primary_lepton in pdgs else -primary_lepton
    if final_lepton not in allowed_leptons:
        return "missing_final_state_muon", None
    muons = [
        tuple(universe.GetVecElem(branch, index) / 1000 for branch in
              ("mc_FSPartPx", "mc_FSPartPy", "mc_FSPartPz"))
        for index, pdg in enumerate(pdgs) if pdg == final_lepton
    ]
    if not muons:
        return "missing_final_state_muon", None
    if not all(isfinite(component) for muon in muons for component in muon):
        raise ValueError("Nonfinite final-state muon momentum")
    _, mu_y, mu_z = max(muons, key=lambda p: hypot(*p))
    pz = mu_y * sin(BEAM_ANGLE_RAD) + mu_z * cos(BEAM_ANGLE_RAD)
    if final_lepton != primary_lepton:
        # The angular cut and energy use the primary lepton. Keep its
        # longitudinal momentum in the exceptional opposite-charge-only case.
        pz = universe.GetPlepTrue() / 1000 * cos(angle)
    pmu = sqrt(max(emu**2 - masses["Mmu"]**2, 0))
    cosine = cos(angle)
    pt = pmu * sqrt(max(1 - cosine**2, 0))
    for key, value in (("elep_min", emu), ("pmu_min", pmu), ("pz_min", pz)):
        threshold = selection[key]
        if threshold is not None and value < threshold:
            return "lepton_or_neutrino_phase_space", None

    sumtp = sum(max(energy - masses["Mp"], 0) for pdg, energy in zip(pdgs, energies) if pdg == 2212)
    effective_neutron = masses["Mn"] - masses["Eb"]
    denominator = 2 * (effective_neutron - emu + pz)
    numerator = masses["Mp"]**2 - effective_neutron**2 - masses["Mmu"]**2 + 2 * emu * (emu - pz)
    q0qe = max(numerator / denominator, 0) if denominator > 0 else 0.0
    values = dict(emu=emu, q0qe=q0qe, pz=pz, pt=pt, sumtp=sumtp)
    if either_charge:
        values["added_by_either_muon_charge"] = primary_lepton != lepton or -lepton in pdgs
    return "selected", values


CHANNELS = ("true_ccqe", "true_2p2h", "true_pion", "other")
MEC_SUBCHANNELS = ("true_2p2h_pn", "true_2p2h_pp", "true_2p2h_other_pair")
MEC_CHANNELS = ("true_2p2h", *MEC_SUBCHANNELS)
MEC_COMPONENT_WEIGHTS = {"fsi_only": "elastic_fsi", "low_recoil_only": "low_recoil_2p2h"}
MEC_COMPONENT_COLUMNS = tuple(
    f"{prefix}_{channel}"
    for prefix in MEC_COMPONENT_WEIGHTS for channel in MEC_CHANNELS
)


def interaction_channel(universe):
    kind = universe.GetInt("mc_intType")
    if kind == 1:
        return "true_ccqe"
    if kind == 8:
        return "true_2p2h"
    # Status 14 identifies hadrons entering intranuclear transport.
    pdgs = universe.GetVecInt("mc_er_ID")
    statuses = universe.GetVecInt("mc_er_status")
    count = universe.GetInt("mc_er_nPart")
    if count < 0 or min(len(pdgs), len(statuses)) < count:
        raise ValueError("Invalid GENIE event record length")
    if any(abs(pdgs[i]) in (111, 211) and
           (statuses[i] == 14 or (kind == 4 and statuses[i] == 1))
           for i in range(count)):
        return "true_pion"
    return "other"


def input_files(inputs, playlists):
    paths = list(inputs or ())
    for playlist in playlists or ():
        for line in playlist.read_text().splitlines():
            entry = line.partition("#")[0].strip()
            if entry:
                paths.append(playlist.parent / entry)
    resolved = [path.resolve(strict=True) for path in paths]
    if not resolved:
        raise ValueError("No master tuple paths were supplied")
    if len(resolved) != len(set(resolved)):
        raise ValueError("Each master tuple may appear only once")
    return resolved


def extract(args, *, open_sample=None, weight_metadata=None):
    config = json.loads(args.config.read_text())
    selection = signal_selection(config["selection"], args.signal_definition)
    restrict_sample = args.truth_sample != "inclusive"
    require_tracker = args.truth_sample == "numu-ch-tracker"
    carbon_only = args.truth_sample == "numu-c12"
    spline_reference = getattr(args, "spline_reference", False)
    if spline_reference and open_sample is not None:
        raise ValueError("Spline reference extraction requires the MAT tune reader")
    if restrict_sample and selection["pdgnu"] != 14:
        raise ValueError(f"{args.truth_sample} requires selection.pdgnu = 14")
    masses = config["constants"]
    release = load_prl_binning(args.release_dir) if args.release_dir is not None else {}
    edges = {}
    for name, axes in AXES.items():
        source_edges = release[name][2] if release else config["bins"]
        edges[name] = {axis: np.asarray(source_edges[axis], dtype=float) for axis in axes}
        for axis, boundaries in edges[name].items():
            if (boundaries.ndim != 1 or len(boundaries) < 2
                    or not np.isfinite(boundaries).all() or not (np.diff(boundaries) > 0).all()):
                raise ValueError(f"Invalid bin edges for {name}/{axis}")
    output = args.output.resolve()
    if not output.is_relative_to(Path(__file__).resolve().parent):
        raise ValueError("The output directory must be inside minerva_tune")
    if output.exists():
        raise FileExistsError(output)

    paths = input_files(args.input, args.playlist_file)
    paper_signal = args.signal_definition == "bdt-paper"
    tree = "MasterAnaDev" if args.reco_cuts else "Truth"
    if open_sample is None:
        open_sample = partial(
            MinervaTune, playlist=args.playlist, analysis_pdg=selection["pdgnu"],
            tree=tree, use_deuterium_fit=True, tune=args.tune, fsi_qe_only=args.fsi_qe_only,
        )
    paper_cuts = None
    cutflow = dict.fromkeys(
        ("flavor_or_current", "lepton_or_neutrino_phase_space", "final_state",
         "missing_final_state_muon", "selected"), 0,
    )
    if restrict_sample:
        sample_cuts = ["sample_flavor", "sample_target"]
        if require_tracker:
            sample_cuts.append("sample_fiducial")
        cutflow = dict.fromkeys((*sample_cuts, *cutflow), 0)
    in_range = dict.fromkeys(AXES, 0)
    bins, channel_bins, raw_channels = {}, {}, {}
    channel_counts = dict.fromkeys(CHANNELS, 0)
    mec_counts = dict.fromkeys(MEC_SUBCHANNELS, 0)
    rate_channels = (*CHANNELS, *MEC_SUBCHANNELS)
    component_columns = MEC_COMPONENT_COLUMNS if args.mec_weight_components else ()
    weighted_channels = (*rate_channels, *component_columns)
    columns = ["raw_count", "sum_cv_weight", "sum_cv_weight_squared", *weighted_channels,
               *(f"raw_{channel}" for channel in rate_channels)]
    reference_counts = {target: {} for target in TARGETS} if spline_reference else {}
    isotope_bins = {}
    charge_additions = dict.fromkeys(rate_channels, 0)
    for name, axes in AXES.items():
        shape = tuple(len(edges[name][axis]) - 1 for axis in axes)
        bins[name] = (np.zeros(shape, dtype=np.int64), np.zeros(shape), np.zeros(shape))
        channel_bins[name] = {channel: np.zeros(shape) for channel in weighted_channels}
        raw_channels[name] = {channel: np.zeros(shape, dtype=np.int64) for channel in rate_channels}
        if spline_reference:
            isotope_bins[name] = {
                target: {field: np.zeros(shape, dtype=np.int64 if field.startswith("raw_") else float)
                         for field in columns}
                for target in TARGETS
            }

    selected_sumw = 0.0
    samples = []
    for path in paths:
        tune = open_sample(path)
        if (paper_signal or args.reco_cuts) and paper_cuts is None:
            import ROOT
            header = Path(__file__).with_name("mnv_bdt_paper_cuts.h").resolve()
            if not hasattr(ROOT, "BdtPaperCuts") and not ROOT.gInterpreter.Declare(f'#include "{header}"'):
                raise RuntimeError("Could not load the BDT paper cut definitions")
            paper_cuts = ROOT.BdtPaperCuts()
        tree_entries = len(tune)
        entries = tree_entries if args.max_entries is None else min(tree_entries, args.max_entries)
        sample = {"input": str(path), "tree_entries": tree_entries, "entries": entries}
        samples.append(sample)
        eligible = dict.fromkeys(("carbon12",) if carbon_only else CH_TARGETS.values(), 0)
        if restrict_sample:
            sample["eligible_truth_by_target"] = eligible
        print(f"{path.name}: scanning {entries}/{tree_entries} {tree} entries", flush=True)
        for entry in range(entries):
            universe = tune.universe_at(entry)
            if restrict_sample:
                sample_cut, target = numu_ch_target(
                    universe, require_tracker=require_tracker, carbon_only=carbon_only,
                )
                if sample_cut is not None:
                    cutflow[sample_cut] += 1
                    continue
                eligible[target] += 1
                if (spline_reference and universe.GetInt("mc_current") == 1
                        and universe.GetInt("mc_intType") != 8):
                    record_reference(reference_counts[target], universe.GetEnuTrue() / 1000,
                                     tune.flux_weight(entry))
            if paper_signal:
                failure = str(paper_cuts.first_truth_failure(universe))
                if failure:
                    key = f"truth: {failure}"
                    cutflow[key] = cutflow.get(key, 0) + 1
                    continue
            cut, values = signal_observables(universe, selection, masses, preselected=paper_signal)
            if values is None:
                cutflow[cut] += 1
                continue
            if args.reco_cuts:
                failure = str(paper_cuts.first_reco_failure(universe))
                if failure:
                    key = f"reco: {failure}"
                    cutflow[key] = cutflow.get(key, 0) + 1
                    continue
            cutflow[cut] += 1
            channel = interaction_channel(universe)
            channel_counts[channel] += 1
            event_channels = (channel,)
            if channel == "true_2p2h":
                pair = pre_fsi_mec_pair(
                    universe.GetVecInt("mc_er_ID"), universe.GetVecInt("mc_er_status"),
                    universe.GetVecInt("mc_er_mother"), universe.GetInt("mc_er_nPart"),
                )
                subchannel = f"true_2p2h_{pair[0]}" if pair else "true_2p2h_other_pair"
                mec_counts[subchannel] += 1
                event_channels = (channel, subchannel)
            if values.get("added_by_either_muon_charge"):
                for event_channel in event_channels:
                    charge_additions[event_channel] += 1
            weights = None if args.unweighted else tune.weights(entry)
            weight = 1.0 if weights is None else weights.total
            if not isfinite(weight):
                raise ValueError(f"Nonfinite weight at entry {entry}")
            component_weights = {}
            if args.mec_weight_components and channel == "true_2p2h":
                component_weights = {
                    f"{prefix}_{event_channel}": getattr(weights, attribute)
                    for prefix, attribute in MEC_COMPONENT_WEIGHTS.items()
                    for event_channel in event_channels
                }
                if not all(map(isfinite, component_weights.values())):
                    raise ValueError(f"Nonfinite 2p2h component weight at entry {entry}")
            selected_sumw += weight
            for name, axes in AXES.items():
                axis_edges = edges[name]
                index = tuple(np.searchsorted(axis_edges[k], values[k], side="right") - 1 for k in axes)
                if any(not 0 <= i < len(axis_edges[k]) - 1 for k, i in zip(axes, index)):
                    continue
                raw, sumw, sumw2 = bins[name]
                raw[index] += 1
                sumw[index] += weight
                for event_channel in event_channels:
                    channel_bins[name][event_channel][index] += weight
                    raw_channels[name][event_channel][index] += 1
                for component, value in component_weights.items():
                    channel_bins[name][component][index] += value
                sumw2[index] += weight**2
                in_range[name] += 1
                if spline_reference:
                    isotope = isotope_bins[name][target]
                    isotope["raw_count"][index] += 1
                    isotope["sum_cv_weight"][index] += weight
                    isotope["sum_cv_weight_squared"][index] += weight**2
                    for event_channel in event_channels:
                        isotope[event_channel][index] += weight
                        isotope[f"raw_{event_channel}"][index] += 1
                    for component, value in component_weights.items():
                        isotope[component][index] += value

    entries = sum(sample["entries"] for sample in samples)
    tree_entries = sum(sample["tree_entries"] for sample in samples)
    normalization_entries = tree_entries
    if restrict_sample:
        normalization_entries = sum(sum(sample["eligible_truth_by_target"].values()) for sample in samples)
    output.mkdir()
    for name, axes in AXES.items():
        raw, sumw, sumw2 = bins[name]
        isotope_columns = [f"{target}__{field}" for target in reference_counts for field in columns]
        with (output / f"{name}.csv").open("x", newline="") as stream:
            writer = csv.writer(stream)
            if release:
                boundaries, rows, _ = release[name]
                writer.writerow([*boundaries, *columns, *isotope_columns])
                indices = [{lo: i for i, lo in enumerate(edges[name][axis][:-1])} for axis in reversed(axes)]
                for bounds in rows:
                    index = tuple(lookup[lo] for lookup, lo in zip(indices, bounds[::2]))[::-1]
                    writer.writerow([*bounds, raw[index], sumw[index], sumw2[index],
                                     *(channel_bins[name][ch][index] for ch in weighted_channels),
                                     *(raw_channels[name][ch][index] for ch in rate_channels),
                                     *(isotope_bins[name][target][field][index]
                                       for target in reference_counts for field in columns)])
                continue
            writer.writerow([
                *(f"{axis}_{side}" for axis in reversed(axes) for side in ("low", "high")),
                *columns, *isotope_columns,
            ])
            for index in np.ndindex(raw.shape):
                bounds = [edge for axis, i in zip(reversed(axes), reversed(index))
                          for edge in edges[name][axis][i:i+2]]
                writer.writerow([*bounds, raw[index], sumw[index], sumw2[index],
                                 *(channel_bins[name][ch][index] for ch in weighted_channels),
                                 *(raw_channels[name][ch][index] for ch in rate_channels),
                                 *(isotope_bins[name][target][field][index]
                                   for target in reference_counts for field in columns)])

    fsi_types = elastic_fsi_types(args.tune, args.fsi_qe_only)
    report = {
        "input": str(paths[0]) if len(paths) == 1 else f"Pooled {len(paths)} master tuples",
        "samples": samples, "combination": "pooled_truth_entries",
        "tree": tree, "playlist": args.playlist, "bdt_enabled": False,
        "reco_cuts": args.reco_cuts, "binning_level": "truth",
        "truth_sample": args.truth_sample,
        "normalization_entries": normalization_entries,
        "normalization_population": (
            f"scanned nu_mu C-12 {tree} entries before signal cuts" if carbon_only else
            f"scanned nu_mu C-12 or H-1{' tracker' if require_tracker else ''} Truth entries before signal cuts"
            if restrict_sample else "full Truth tree entries"
        ),
        "selected_by_channel": channel_counts,
        "selected_by_2p2h_subchannel": mec_counts,
        "mec_pair_definition": "Two status-14 daughters of the same outgoing status-3 GENIE MEC cluster",
        "channels": {
            "true_ccqe": "GENIE interaction type 1",
            "true_2p2h": "GENIE interaction type 8",
            "true_pion": "remaining events with a status-14 pion, or coherent with a status-1 pion",
            "other": "remaining selected events",
        },
        "entries": entries, "tree_entries": tree_entries, "cutflow_first_failure": cutflow,
        "selected_sum_cv_weight": selected_sumw, "in_range": in_range,
        "in_range_sum_cv_weight": {name: float(values[1].sum()) for name, values in bins.items()},
        "signal_definition": args.signal_definition,
        "selection": selection, "require_charged_current": True,
        "fiducial_cut": (
            {"z_mm": TRACKER_Z_MM, "hexagon_apothem_mm": TRACKER_APOTHEM_MM}
            if require_tracker else None
        ),
        "constants_GeV": masses, "beam_angle_rad": BEAM_ANGLE_RAD,
        "weight": (
            "GENIE v2 unit event weights" if args.unweighted
            else f"MINERvA v{args.tune} CV, including flux and deuterium pion fit"
                 + (" (QE-only elastic FSI)" if args.fsi_qe_only else "")
        ),
        "tune_version": None if args.unweighted else args.tune,
        "genie_pion_reweight": {
            "nonresonant_pion": not args.unweighted, "deuterium_fit": not args.unweighted,
        },
        "elastic_fsi_interaction_types": (
            [] if args.unweighted else "all" if fsi_types is None else fsi_types
        ),
        "normalization": "none", "config": str(args.config.resolve()),
        "prl_errata_release": str(args.release_dir.resolve()) if args.release_dir is not None else None,
        "complete_sample": entries == tree_entries,
    }
    if weight_metadata is not None:
        report.update(weight_metadata)
    if spline_reference:
        report["spline_reference"] = {
            "energy_bin_width_GeV": REFERENCE_WIDTH_GEV,
            "excluded_interaction_types": [8],
            "targets": reference_counts,
            "bin_contents": ["raw_CC_count", "sum_flux_weight"],
            "cv_rate_flux": "generated" if args.unweighted else "corrected",
        }
    if args.mec_weight_components:
        report["mec_weight_components"] = MEC_COMPONENT_WEIGHTS
    if selection.get("allow_either_muon_charge"):
        report["selected_by_relaxed_muon_charge"] = charge_additions
    with (output / "run_report.json").open("x") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
    print(json.dumps(report, indent=2))


def make_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    sources = parser.add_mutually_exclusive_group(required=True)
    sources.add_argument("--input", type=Path, action="append", help="Local master tuple, repeatable")
    sources.add_argument("--playlist-file", type=Path, action="append",
                         help="Text file with one local master tuple path per line, repeatable")
    parser.add_argument("--config", type=Path, required=True, help="3D extractor JSON with selection, constants and bins")
    parser.add_argument("--output", type=Path, required=True, help="New run directory inside minerva_tune")
    parser.add_argument("--playlist", required=True)
    parser.add_argument("--truth-sample", choices=("numu-ch", "numu-c12", "numu-ch-tracker", "inclusive"),
                        default="numu-ch",
                        help="Input population before signal cuts (default: numu-ch)")
    parser.add_argument("--signal-definition", choices=("dan", "dan-either-muon", "final-state", "config", "bdt-paper"),
                        default="dan", help="Use the Dan, either-charge Dan, post-FSI-only, configured, or BDT paper truth cuts")
    parser.add_argument("--reco-cuts", action="store_true",
                        help="Apply the BDT paper reco cuts on MasterAnaDev; bin in truth variables")
    parser.add_argument("--tune", choices=TUNE_VERSIONS, default=DEFAULT_TUNE)
    parser.add_argument("--fsi-qe-only", action="store_true",
                        help="Apply elastic FSI only to true QE (GENIE interaction type 1)")
    parser.add_argument("--mec-weight-components", action="store_true",
                        help="Save standalone elastic FSI and low-recoil 2p2h weights for every MEC pair")
    parser.add_argument("--unweighted", action="store_true",
                        help="Use unit GENIE v2 event weights")
    parser.add_argument("--spline-reference", action="store_true",
                        help="Save isotope-specific rates and inclusive CC reference spectra for physical CH normalization")
    parser.add_argument("--release-dir", type=Path, help="PRL Errata data release directory for bins and CSV layout")
    parser.add_argument("--max-entries", type=int, help="Diagnostic cap per file; default is the full tree")
    parser.add_argument("--bdt", choices=("off", "on"), default="off",
                        help="Valencia-exclusive BDT switch; on is reserved pending approval")
    return parser


def validate_args(parser, args):
    if args.reco_cuts and args.signal_definition != "bdt-paper":
        parser.error("--reco-cuts requires --signal-definition bdt-paper")
    if args.bdt == "on":
        parser.error("BDT application is disabled pending a definition for combining it with v4.4.1")
    if args.max_entries is not None and args.max_entries <= 0:
        parser.error("--max-entries must be positive")
    if args.mec_weight_components and (args.unweighted or args.fsi_qe_only):
        parser.error("--mec-weight-components requires active 2p2h and elastic FSI weights")
    if args.spline_reference and (args.truth_sample != "numu-ch" or args.reco_cuts):
        parser.error("--spline-reference currently requires truth-only numu-ch with no fiducial cut")


def main():
    parser = make_parser()
    args = parser.parse_args()
    validate_args(parser, args)
    extract(args)


if __name__ == "__main__":
    main()
