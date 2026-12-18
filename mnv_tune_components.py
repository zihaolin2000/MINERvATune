"""Central-value generator weights ported from MAT-MINERvA."""

from dataclasses import dataclass
from math import exp, isfinite
from pathlib import Path
from typing import Protocol


@dataclass(frozen=True)
class LowRecoil2p2h:
    """Parameters of the MAT low-recoil 2p2h Gaussian fit."""

    norm: float
    mean_q0_gev: float
    mean_q3_gev: float
    sigma_q0_gev: float
    sigma_q3_gev: float
    correlation: float

    def __post_init__(self) -> None:
        parameters = (
            self.norm, self.mean_q0_gev, self.mean_q3_gev,
            self.sigma_q0_gev, self.sigma_q3_gev, self.correlation,
        )
        if not all(map(isfinite, parameters)):
            raise ValueError("The fit requires six finite parameters")
        if self.sigma_q0_gev <= 0 or self.sigma_q3_gev <= 0:
            raise ValueError("The fit widths must be positive")
        if abs(self.correlation) >= 1:
            raise ValueError("The fit correlation must lie between -1 and 1")

    @classmethod
    def from_file(cls, path: Path) -> "LowRecoil2p2h":
        """Read the MAT fit, typically fit-mec-2d-noScaleDown-penalty00300-best-fit.txt."""
        fields = path.read_text().split()
        if len(fields) < 6:
            raise ValueError(f"{path} must contain at least six fit parameters")
        return cls(*(float(field) for field in fields[:6]))

    def weight(
        self,
        interaction_type: int,
        target_z: int,
        q0_mev: float,
        q3_mev: float,
    ) -> float:
        """Apply MAT variation 0 to MEC events on targets with Z >= 2."""
        if interaction_type != 8 or target_z < 2:
            return 1.0

        delta_q0 = q0_mev / 1000 - self.mean_q0_gev
        delta_q3 = q3_mev / 1000 - self.mean_q3_gev
        sigma_q0 = self.sigma_q0_gev
        sigma_q3 = self.sigma_q3_gev
        corr = self.correlation
        z = (
            delta_q0 * delta_q0 / sigma_q0 / sigma_q0
            + delta_q3 * delta_q3 / sigma_q3 / sigma_q3
            - 2 * corr * delta_q0 * delta_q3 / (sigma_q0 * sigma_q3)
        )
        return 1.0 + self.norm * exp(-0.5 * z / (1 - corr * corr))


class InterpolatingHistogram(Protocol):
    """ROOT histogram interface used by the MAT z-expansion weight."""

    def Interpolate(self, x: float, /) -> float: ...


def z_expansion_weight(
    interaction_type: int,
    q2_mev2: float,
    cv_histogram: InterpolatingHistogram,
) -> float:
    """Apply the QE CV ratio from the MAT zexpvar histogram."""
    if interaction_type != 1:
        return 1.0
    q2_gev2 = q2_mev2 / 1_000_000
    return cv_histogram.Interpolate(min(q2_gev2, 8.0))
