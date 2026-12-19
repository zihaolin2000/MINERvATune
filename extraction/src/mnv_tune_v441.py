"""Central-value MINERvA tune weights using the 2026 MAT installation.

Activate GENIEstudy and source the 2026 ZihaoWD/setup.sh before opening a
sample. Use one playlist, analysis PDG, and pion-fit setting per Python process.
"""

from dataclasses import dataclass
from os import environ
from pathlib import Path
from typing import Optional

from mnv_tune_components import LowRecoil2p2h, z_expansion_weight

ELASTIC_FSI_INTERACTION_TYPES = (1, 2, 8)
DEFAULT_TUNE = "4.4.2"
TUNE_VERSIONS = ("4.4.1", DEFAULT_TUNE)


def elastic_fsi_types(tune: str, qe_only: bool = False) -> Optional[tuple[int, ...]]:
    """Return the enabled GENIE interaction types, or None for all types."""
    if qe_only:
        return (1,)
    return None if tune == "4.4.1" else ELASTIC_FSI_INTERACTION_TYPES


@dataclass(frozen=True)
class CentralValueWeights:
    flux: float
    genie: float
    low_recoil_2p2h: float
    rpa: float
    z_expansion: float
    elastic_fsi: float
    minos: float

    @property
    def total(self) -> float:
        """Multiply in MAT Model order, with MINOS after the truth weights."""
        return (
            self.flux * self.low_recoil_2p2h * self.rpa * self.genie
            * self.z_expansion * self.elastic_fsi * self.minos
        )


class MinervaTune:
    """Compute CV weights with the v4 GENIE pion settings by default.

    The default matches GENIEReweighter(true, true). Turning off the
    deuterium fit reproduces the v1 GENIE setting while leaving the other
    tune components enabled.
    """

    def __init__(
        self, path: Path, *, playlist: str, tree: str = "Truth",
        analysis_pdg: int = 14, use_deuterium_fit: bool = True,
        tune: str = DEFAULT_TUNE,
        fsi_qe_only: bool = False,
    ):
        if tune not in TUNE_VERSIONS:
            raise ValueError(f"Unsupported tune {tune!r}; choose from {TUNE_VERSIONS}")
        import ROOT

        code = Path(environ["CODE"])
        calibration = Path(environ["MPARAMFILESROOT"]) / "data/Reweight"
        self._fit = LowRecoil2p2h.from_file(
            calibration / "fit-mec-2d-noScaleDown-penalty00300-best-fit.txt"
        )
        self._use_deuterium_fit = use_deuterium_fit
        self._elastic_fsi_types = elastic_fsi_types(tune, fsi_qe_only)
        if not hasattr(ROOT, "MinervaTuneSource"):
            ROOT.gInterpreter.AddIncludePath(str(code / "opt/include"))
            ROOT.gInterpreter.AddIncludePath(str(code / "MINERvA-101-Cross-Section"))
            for library in ("libMAT", "libMAT-MINERvA"):
                if ROOT.gSystem.Load(str(code / "opt/lib" / library)) < 0:
                    raise RuntimeError(f"Could not load {library}")
            header = Path(__file__).resolve().parents[1] / "include/mnv_tune_mat.h"
            if not ROOT.gInterpreter.Declare(f'#include "{header.resolve()}"'):
                raise RuntimeError("Could not load the MAT event bridge")
        self._histogram_file = ROOT.TFile.Open(
            str(calibration / "Z_Expansion_Reweight_v2126.root"), "READ"
        )
        if not self._histogram_file or self._histogram_file.IsZombie():
            raise OSError("Could not open the MAT z-expansion calibration")
        self._z_expansion = self._histogram_file.Get("zexpvar")
        if not self._z_expansion:
            raise ValueError("Z-expansion calibration is missing zexpvar")
        self._source = ROOT.MinervaTuneSource(
            str(path.resolve(strict=True)), tree, playlist, analysis_pdg, use_deuterium_fit
        )

    def __len__(self) -> int:
        return self._source.entries()

    def universe_at(self, entry: int):
        """Position the MAT truth reader and return its current universe."""
        if not 0 <= entry < len(self):
            raise IndexError(entry)
        self._source.set_entry(entry)
        return self._source.universe()

    def flux_weight(self, entry: int) -> float:
        self.universe_at(entry)
        return self._source.flux()

    def weights(self, entry: int) -> CentralValueWeights:
        universe = self.universe_at(entry)
        source = self._source
        interaction_type = universe.GetInt("mc_intType")
        genie = 1.0
        if (
            universe.GetVecElem("truth_genie_wgt_Rvn1pi", 2) < 1.0
            or universe.GetVecElem("truth_genie_wgt_Rvp1pi", 2) < 1.0
        ):
            genie = 0.43
        if self._use_deuterium_fit and interaction_type == 2 and universe.GetInt("mc_current") == 1:
            ma_down = universe.GetVecElem("truth_genie_wgt_MaRES", 2)
            genie *= (1.0 + abs(0.94 - 1.12) / 0.22 * (ma_down - 1.0)) * 1.15
        return CentralValueWeights(
            flux=source.flux(),
            genie=genie,
            low_recoil_2p2h=self._fit.weight(
                interaction_type, universe.GetInt("mc_targetZ"),
                universe.Getq0True(), universe.Getq3True(),
            ),
            rpa=source.rpa(),
            z_expansion=z_expansion_weight(
                interaction_type, universe.GetQ2True(), self._z_expansion,
            ),
            elastic_fsi=(
                source.elastic_fsi()
                if self._elastic_fsi_types is None or interaction_type in self._elastic_fsi_types
                else 1.0
            ),
            minos=source.minos(),
        )
