"""Extract GENIE v2 pre-FSI 2p2h features and evaluate Valencia-exclusive JSONs."""

import argparse
import csv
from dataclasses import dataclass
from math import hypot, isfinite
from pathlib import Path
import sys

import numpy as np

from genie_mec_pair import pre_fsi_mec_pair
from mnv_tune_v441 import MinervaTune

PROTON_MASS_GEV = 0.938272
MODEL_TEMPLATE = (
    "MINERvA_ME_numu_C12_GENIEv2oldValencia_to_ValenciaExclusive_"
    "2p2h_{channel}_bdtreweighter_trainWithEnuEmiss.json"
)
AXES = ("px", "py", "pz")
RECORD_COLUMNS = ("ID", "status", "mother", "Px", "Py", "Pz", "E")


@dataclass(frozen=True)
class ValenciaFeatures:
    channel: str
    momenta: tuple
    enu: float
    emiss: float
    q0: float
    q3: float
    muon_energy: float

    def model_inputs(self) -> tuple:
        return (*self.momenta, self.enu, self.emiss)


class ValenciaBDT:
    """GENIE v2 pp/pn adapter. Returned factors are independent of MAT weights."""

    def __init__(self, repo: Path, pp_model: Path, pn_model: Path):
        repo = repo.resolve(strict=True)
        sys.path.insert(0, str(repo.parent))
        try:
            from BDTReweight.json_reweighter import (
                load_json_reweighter, reaction_frame_2p2h_momenta,
            )
        finally:
            sys.path.pop(0)
        self._transform = reaction_frame_2p2h_momenta
        self.models = {ch: load_json_reweighter(path)
                       for ch, path in (("pp", pp_model), ("pn", pn_model))}
        for channel, model in self.models.items():
            if model.n_features != 10:
                raise ValueError(f"{channel} model requires ten Enu/Emiss training inputs")

    def features(self, universe) -> ValenciaFeatures | None:
        enu = universe.GetEnuTrue() / 1000
        if not (
            universe.GetInt("mc_intType") == 8
            and universe.GetInt("mc_current") == 1
            and universe.GetInt("mc_incoming") == 14
            and universe.GetInt("mc_targetZ") == 6
            and universe.GetInt("mc_targetA") == 12
            and 0 < enu <= 20
        ):
            return None

        count = universe.GetInt("mc_er_nPart")
        record = {
            name: (universe.GetVecInt if i < 3 else universe.GetVecDouble)("mc_er_" + name)
            for i, name in enumerate(RECORD_COLUMNS)
        }
        if count < 0 or any(len(values) < count for values in record.values()):
            raise ValueError("Invalid master-tuple GENIE event record length")
        pdg, status, mother = (record[name] for name in RECORD_COLUMNS[:3])
        muons = [i for i in range(count) if pdg[i] == 13 and status[i] == 1
                 and 0 <= mother[i] < count and pdg[mother[i]] == 14 and status[mother[i]] == 0]
        pair = pre_fsi_mec_pair(pdg, status, mother, count)
        if len(muons) != 1 or pair is None:
            return None
        channel, (first, second) = pair
        energy = record["E"]
        if channel == "pp":
            first, second = sorted((first, second), key=lambda i: energy[i], reverse=True)
        protons = (first, second) if channel == "pp" else (first,)

        muon = muons[0]
        momenta = tuple(record[axis][i] / 1000 for i in (first, second, muon)
                        for axis in ("Px", "Py", "Pz"))
        if hypot(*momenta[6:8]) == 0:
            raise ValueError("The BDT reaction frame requires nonzero muon transverse momentum")
        transformed = tuple(self._transform(*([component] for component in momenta))[0])
        q0, q3 = universe.Getq0True() / 1000, universe.Getq3True() / 1000
        proton_kinetic_energy = sum(energy[i] / 1000 - PROTON_MASS_GEV for i in protons)
        result = ValenciaFeatures(channel, transformed, enu, q0 - proton_kinetic_energy,
                                  q0, q3, energy[muon] / 1000)
        if not all(map(isfinite, (*result.model_inputs(), q0, q3, result.muon_energy))):
            raise ValueError("Nonfinite Valencia BDT features")
        return result

    def factor(self, features: ValenciaFeatures) -> tuple[float, float]:
        """Return the JSON prediction and the factor after the existing >20 reset."""
        raw = float(self.models[features.channel].predict_weights(
            np.asarray([features.model_inputs()])
        )[0])
        factor = 1.0 if raw > 20 else raw
        if not isfinite(factor) or factor < 0:
            raise ValueError(f"Invalid {features.channel} BDT factor {raw}")
        return raw, factor


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--playlist", required=True)
    parser.add_argument("--bdt-repo", type=Path, required=True)
    parser.add_argument("--model-dir", type=Path, required=True)
    parser.add_argument("--max-entries", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True, help="New CSV inside minerva_tune")
    args = parser.parse_args()
    if args.max_entries <= 0:
        parser.error("--max-entries must be positive")
    output = args.output.resolve()
    if not output.is_relative_to(Path(__file__).resolve().parents[2]):
        parser.error("--output must be inside minerva_tune")
    if output.exists():
        parser.error(f"{output} already exists")

    bdt = ValenciaBDT(args.bdt_repo, *(args.model_dir / MODEL_TEMPLATE.format(channel=ch)
                                      for ch in ("pp", "pn")))
    tune = MinervaTune(args.input, playlist=args.playlist)
    count = min(len(tune), args.max_entries)
    matched = dict(pp=0, pn=0)
    with output.open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow([
            "truth_entry", "channel",
            *(f"{particle}_{axis}_GeV_c" for particle in ("leading_proton", "second_nucleon")
              for axis in AXES),
            "muon_py_GeV_c", "muon_pz_GeV_c", "Enu_GeV", "Emiss_GeV",
            "q0_GeV", "q3_GeV_c", "muon_energy_GeV", "raw_bdt_factor", "bdt_factor",
        ])
        for entry in range(count):
            features = bdt.features(tune.universe_at(entry))
            if features is not None:
                matched[features.channel] += 1
                writer.writerow([entry, features.channel, *features.model_inputs(), features.q0,
                                 features.q3, features.muon_energy, *bdt.factor(features)])
    print(f"Scanned {count} Truth entries. Wrote {matched['pp']} pp and {matched['pn']} pn rows.")


if __name__ == "__main__":
    main()
