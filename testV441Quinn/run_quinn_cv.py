"""Run Quinn's supplied v4.4.1 central-value function on selected MAD Truth entries."""

import argparse
import ast
import csv
import math
import os
import runpy
from pathlib import Path
from types import SimpleNamespace


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
WORKDIR = PROJECT / "workdir"
OUTPUT_DIR = WORKDIR / "testV441Quinn"
QUINN_PROJECT = Path("/exp/minerva/app/users/qvuong/MAT_AL9/CC-NuE-XSec")
QUINN_SOURCE = WORKDIR / "SystematicsUniverse_Quinn.py"


def literal_settings(source, names):
    tree = ast.parse(source.read_text(), filename=str(source))
    settings = {}
    for node in tree.body:
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name) and target.id in names:
                    settings[target.id] = ast.literal_eval(node.value)
    if settings.keys() != set(names):
        raise ValueError(f"Missing settings in {source}: {set(names) - settings.keys()}")
    return settings


class QuinnTruthCV:
    """Expose the C++ getters and MAD branch attributes used by Quinn's Python method."""

    def __init__(self, universe, chain):
        self.universe = universe
        self.chain = chain

    def __getattr__(self, name):
        if name in ("mc_intType", "mc_incoming", "mc_targetZ"):
            return self.universe.GetInt(name)
        if name in ("mc_incomingE", "mc_Q2"):
            return self.universe.GetDouble(name)
        return getattr(self.universe, name)


def prepare_python_weight(config):
    # Load only the supplied CV function and its Python helpers. The full module
    # also initializes the experiment's reconstruction and systematic universes.
    tree = ast.parse(QUINN_SOURCE.read_text(), filename=str(QUINN_SOURCE))
    cls = next(node for node in tree.body
               if isinstance(node, ast.ClassDef) and node.name == "CVPythonUniverse")
    names = {"_low_recoil_2p2h_applies", "_is_truth_mode", "GetMyMinosEfficiencyWeight"}
    helpers = [node for node in cls.body if isinstance(node, ast.FunctionDef) and node.name in names]
    namespace = {}
    exec(compile(ast.Module(body=helpers, type_ignores=[]), str(QUINN_SOURCE), "exec"), namespace)
    for name in names:
        setattr(QuinnTruthCV, name, namespace[name])

    standalone = WORKDIR / "getweight_v441_Quinn.py"
    weight = runpy.run_path(str(standalone))["GetStandardWeightV4p4p1"]
    tune_settings = literal_settings(QUINN_SOURCE, (
        "V4P4P1_ADD_LE_COH", "V4P4P1_ADD_ME_COH", "V4P4P1_ADD_DIFFRACTIVE",
    ))
    weight.__globals__.update(tune_settings, math=math, SystematicsConfig=config,
                              CVPythonUniverse=QuinnTruthCV)
    return weight


def open_truth(paths, playlist, match_flux):
    import ROOT

    ROOT.PyConfig.IgnoreCommandLineOptions = True
    install = Path(os.environ["CODE"]) / "opt"
    ROOT.gInterpreter.AddIncludePath(str(install / "include"))
    for library in ("libMAT", "libMAT-MINERvA"):
        if ROOT.gSystem.Load(str(install / "lib" / library)) < 0:
            raise RuntimeError(f"Could not load {library}")
    header = QUINN_PROJECT / "CVUniversePythonBinding/PythonMinervaUniverse.h"
    if not ROOT.gInterpreter.Declare(f'#include "PlotUtils/ChainWrapper.h"\n#include "{header}"'):
        raise RuntimeError("Could not load Quinn's PythonMinervaUniverse header")

    config = SimpleNamespace(**literal_settings(
        QUINN_PROJECT / "configs/CCNuMu/config/SystematicsConfig.py",
        ("USE_NUE_CONSTRAINT", "AnaNuPDG", "NUM_FLUX_UNIVERSE", "USE_SWAPPED"),
    ))
    if match_flux:
        config.USE_NUE_CONSTRAINT = True
        config.NUM_FLUX_UNIVERSE = 100
    weight = prepare_python_weight(config)
    zexp = literal_settings(QUINN_SOURCE, ("V4P4P1_ADD_ZEXP",))["V4P4P1_ADD_ZEXP"]
    chain = ROOT.PlotUtils.ChainWrapper("Truth")
    for path in paths:
        if chain.AddFiles(str(path.resolve(strict=True))) != 1:
            raise RuntimeError(f"Could not add MAD file {path}")
    universe = ROOT.PythonMinervaUniverse(chain, 0.)
    universe.SetPlaylist(playlist)
    universe.SetAnalysisNuPDG(config.AnaNuPDG)
    universe.SetNuEConstraint(config.USE_NUE_CONSTRAINT)
    universe.SetNFluxUniverses(config.NUM_FLUX_UNIVERSE)
    universe.RPAMaterials(True)
    universe.SetNonResPiReweight(True)
    universe.SetDeuteriumGeniePiTune(True)
    universe.SetZExpansionFaReweight(zexp)
    universe.SetTruth(True)
    return QuinnTruthCV(universe, chain), weight, config


def run(args):
    cv, weight, config = open_truth([args.input], args.playlist, args.match_flux)
    entries = cv.chain.GetEntries()
    if any(index < 0 or index >= entries for index in args.entry):
        raise ValueError(f"Truth entry outside [0, {entries})")

    records = []
    for entry in args.entry:
        cv.universe.SetEntry(entry)
        total = weight(cv)
        if not math.isfinite(total):
            raise ValueError(f"Nonfinite Quinn weight at entry {entry}")
        records.append({
            "source_file": args.input.name, "truth_entry": entry,
            "interaction_type": cv.mc_intType,
            "nue_flux_constraint": config.USE_NUE_CONSTRAINT,
            "flux_universes": config.NUM_FLUX_UNIVERSE,
            "flux": cv.GetFluxAndCVWeight(cv.mc_incomingE * 1e-3, cv.mc_incoming),
            "genie_including_zexp": cv.GetGenieWeight(),
            "elastic_fsi": cv.GetFSIWeight(1) if cv.mc_intType in (1, 2, 8) else 1.,
            "low_recoil_2p2h": (cv.GetLowRecoil2p2hWeight() if cv._low_recoil_2p2h_applies()
                                and all(map(math.isfinite, (cv.Getq0True(), cv.Getq3True()))) else 1.),
            "rpa": cv.GetRPAWeight(),
            "geant_hadron": cv.GetGeantHadronWeight(),
            "minos": cv.GetMyMinosEfficiencyWeight(),
            "quinn_v441_weight": total,
        })
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)
    print(f"Wrote {len(records)} Quinn v4.4.1 Truth weights to {args.output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--entry", type=int, action="append", required=True)
    parser.add_argument("--playlist", default="minervame1A")
    parser.add_argument("--match-flux", action="store_true",
                        help="Use the flux constraint and universe count of our comparison")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not args.output.resolve().is_relative_to(OUTPUT_DIR) or args.output.exists():
        parser.error("--output must be a new file in workdir/testV441Quinn")
    run(args)
