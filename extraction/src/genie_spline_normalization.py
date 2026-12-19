"""GENIE inclusive-CC reference exposure for the MAD truth sample."""

from math import floor, fsum, isfinite, sqrt
from pathlib import Path
from os import environ

import numpy as np


REFERENCE_WIDTH_GEV = 0.1  # GENIEXSecExtract energy-bin spacing
TARGETS = {"carbon12": (12, "nu_mu_C12/tot_cc"), "hydrogen1": (1, "nu_mu_H1/tot_cc")}
CH_NUCLEON_FRACTIONS = {"carbon12": 0.9231, "hydrogen1": 0.0769}
SPLINE_NAME = "data/GENIE/spline_files/gxspl-nuclear-MINERVA_Full_v2126.root"


def record_reference(histogram, enu_gev, flux_weight):
    if not isfinite(enu_gev) or enu_gev < 0 or not isfinite(flux_weight) or flux_weight < 0:
        raise ValueError("Invalid reference neutrino energy or flux weight")
    index = floor(enu_gev / REFERENCE_WIDTH_GEV)
    counts = histogram.setdefault(index, [0, 0.0])
    counts[0] += 1
    counts[1] += flux_weight


def average_cross_section(energy, evaluate, low, high):
    """Average the GENIE cubic spline in cm² per nucleus over an energy bin."""
    if low < energy[0] or high > energy[-1] or high <= low:
        raise ValueError(f"Reference energy bin [{low}, {high}] GeV outside spline coverage")
    internal = energy[(energy > low) & (energy < high)]
    knots = np.concatenate(([low], internal, [high]))
    # Two-point Gauss integration is exact on each cubic spline segment.
    half_width = np.diff(knots) / 2
    centers = (knots[1:] + knots[:-1]) / 2
    integral = fsum(width * (evaluate(center - width / sqrt(3)) + evaluate(center + width / sqrt(3)))
                    for center, width in zip(centers, half_width))
    return integral / (high - low)


def reference_exposure(histogram, energy, evaluate):
    """Sum counts / cross section using per-bin counts, not energy densities."""
    raw, corrected = [], []
    tail_raw, tail_corrected = [], []
    tail_count = 0
    merged_bins = []
    pending = None
    spline_max = float(energy[-1])
    max_reference_energy = max(((int(index) + 1) * REFERENCE_WIDTH_GEV for index in histogram), default=0.)
    max_reference_energy = round(max_reference_energy, 10)
    # The GENIE 2.12.6 graphs end at 100 GeV. Continue the last segment
    # linearly for the rare higher-energy events rather than cutting them.
    if max_reference_energy > spline_max:
        endpoint = evaluate(spline_max)
        slope = (endpoint - evaluate(energy[-2])) / (spline_max - energy[-2])
        spline_evaluate = evaluate

        def evaluate(e):
            return spline_evaluate(e) if e <= spline_max else endpoint + slope * (e - spline_max)

        energy = np.append(energy, max_reference_energy)
    for index, (count, weighted) in sorted(histogram.items(), key=lambda item: int(item[0])):
        low = round(int(index) * REFERENCE_WIDTH_GEV, 10)
        high = round((int(index) + 1) * REFERENCE_WIDTH_GEV, 10)
        if count <= 0 or not isfinite(weighted) or weighted < 0:
            raise ValueError(f"Invalid reference counts in [{low}, {high}] GeV: {count}, {weighted}")
        if pending is not None:
            low, previous_count, previous_weighted = pending
            count += previous_count
            weighted += previous_weighted
        average = average_cross_section(energy, evaluate, low, high)
        if not isfinite(average):
            raise ValueError(f"Nonfinite spline average in [{low}, {high}] GeV")
        if average <= 0:
            # Near threshold a cubic spline through zero-valued GENIE knots
            # can undershoot. Pool with the next occupied energy bin so the
            # exposure uses a positive cross section on the combined range.
            pending = (low, count, weighted)
            continue
        if pending is not None:
            merged_bins.append({
                "energy_range_GeV": [low, high],
                "reference_count": count,
                "reference_flux_weight_sum": weighted,
                "average_cc_cm2_per_nucleus": average,
                "generated_exposure_nuclei_per_cm2": count / average,
                "corrected_exposure_nuclei_per_cm2": weighted / average,
            })
            pending = None
        raw.append(count / average)
        corrected.append(weighted / average)
        if high > spline_max:
            tail_count += count
            tail_raw.append(raw[-1])
            tail_corrected.append(corrected[-1])
    if pending is not None:
        raise ValueError(f"No positive reference spline average for the remaining bins starting at {pending[0]} GeV")
    generated, reweighted = fsum(raw), fsum(corrected)
    if not all(isfinite(value) and value > 0 for value in (generated, reweighted)):
        raise ValueError("Empty or invalid inclusive CC reference exposure")
    tail = {
        "spline_max_GeV": spline_max,
        "reference_max_bin_edge_GeV": max_reference_energy,
        "count_in_bins_above_spline_max": tail_count,
        "generated_exposure_fraction_in_tail_bins": fsum(tail_raw) / generated,
        "corrected_exposure_fraction_in_tail_bins": fsum(tail_corrected) / reweighted,
        "continuation": "linear from last two spline knots" if tail_count else None,
    }
    return generated, reweighted, tail, merged_bins


def spline_normalization(report, spline_file=None):
    """Return per-isotope multipliers and provenance for the CH mixture."""
    reference = report.get("spline_reference")
    if (not reference or reference.get("energy_bin_width_GeV") != REFERENCE_WIDTH_GEV
            or reference.get("excluded_interaction_types") != [8]
            or reference.get("cv_rate_flux") not in ("generated", "corrected")
            or report.get("truth_sample") != "numu-ch" or report.get("fiducial_cut") is not None):
        raise ValueError("Need no-FV CH rates extracted with --spline-reference")
    import ROOT

    path = Path(spline_file) if spline_file else Path(environ["MPARAMFILESROOT"]) / SPLINE_NAME
    source = ROOT.TFile.Open(str(path), "READ")
    if not source or source.IsZombie():
        raise OSError(f"Could not open GENIE spline file {path}")
    metadata = {"method": "GENIE inclusive CC spline exposure, isotope-specific CH mixture",
                "spline_file": str(path.resolve()), "energy_bin_width_GeV": REFERENCE_WIDTH_GEV,
                "excluded_reference_interaction_types": [8], "targets": {}}
    try:
        for target, (mass, key) in TARGETS.items():
            graph = source.Get(key)
            if not graph or not graph.InheritsFrom("TGraph"):
                raise ValueError(f"Missing GENIE reference spline {key}")
            energy = np.array([graph.GetPointX(i) for i in range(graph.GetN())])
            xsec = np.array([graph.GetPointY(i) for i in range(graph.GetN())]) * 1e-38
            if (len(energy) < 2 or not np.isfinite(energy).all() or not np.isfinite(xsec).all()
                    or np.any(np.diff(energy) <= 0) or np.any(xsec < 0)):
                raise ValueError(f"Invalid GENIE reference spline {key}")
            histogram = reference["targets"][target]
            spline = ROOT.TSpline3(f"reference_{target}", graph)
            generated, reweighted, tail, merged_bins = reference_exposure(
                histogram, energy, lambda e: spline.Eval(e) * 1e-38,
            )
            fraction = CH_NUCLEON_FRACTIONS[target]
            metadata["targets"][target] = {
                "spline_key": key, "nucleon_fraction": fraction, "nucleons_per_nucleus": mass,
                "reference_count": sum(count for count, _ in histogram.values()),
                "reference_flux_weight_sum": fsum(weighted for _, weighted in histogram.values()),
                "generated_exposure_nuclei_per_cm2": generated,
                "corrected_exposure_nuclei_per_cm2": reweighted,
                "corrected_over_generated_exposure": reweighted / generated,
                "high_energy_tail": tail,
                "merged_reference_bins": merged_bins,
                "raw_scale_cm2_per_nucleon": fraction / (mass * generated),
                "cv_scale_cm2_per_nucleon": fraction / (
                    mass * (reweighted if reference["cv_rate_flux"] == "corrected" else generated)
                ),
            }
    finally:
        source.Close()
    return metadata


def scaled_rate(row, field, normalization):
    """Produce a CH-integrated cross section for one rate column."""
    raw_flux = field.startswith(("raw_", "fsi_only_", "low_recoil_only_"))
    scale_key = "raw_scale_cm2_per_nucleon" if raw_flux else "cv_scale_cm2_per_nucleon"
    values = {target: float(row[f"{target}__{field}"]) for target in TARGETS}
    if not all(map(isfinite, values.values())) or not np.isclose(
            fsum(values.values()), float(row[field]), rtol=1e-10, atol=1e-10):
        raise ValueError(f"Isotope rates do not sum to pooled {field}")
    return fsum(value * normalization["targets"][target][scale_key] for target, value in values.items())
