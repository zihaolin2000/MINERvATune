"""Convert PRL Errata master-tuple event rates to plot_prl.py CSVs."""

import argparse
import csv
import json
from math import fsum, isclose, isfinite, prod
from pathlib import Path
from typing import Optional

from extract_event_rates import (
    CHANNELS, MEC_SUBCHANNELS, MEC_COMPONENT_COLUMNS, MEC_COMPONENT_WEIGHTS, load_prl_binning,
)
from genie_spline_normalization import scaled_rate, spline_normalization

DEFAULT_TOTAL_XSEC = 5.731325e-38  # cm^2/nucleon
CARBON12_TOTAL_XSEC = 5.41e-38  # cm^2/nucleon, GENIE v2 NUISANCE tgta == 12


def convert(rates_dir: Path, output: Path, total_xsec: Optional[float] = None, *,
            use_spline: bool = False, spline_file: Optional[Path] = None) -> None:
    report = json.loads((rates_dir / "run_report.json").read_text())
    if report.get("reco_cuts"):
        raise ValueError("Reco-selected rates need an efficiency correction before cross-section conversion")
    if use_spline and total_xsec is not None:
        raise ValueError("Choose the spline normalization or an assumed total cross section")
    if spline_file is not None and not use_spline:
        raise ValueError("--spline-file requires --normalization genie-spline")
    if total_xsec is None and not use_spline:
        total_xsec = CARBON12_TOTAL_XSEC if report.get("truth_sample") == "numu-c12" else DEFAULT_TOTAL_XSEC
    if total_xsec is not None and (not isfinite(total_xsec) or total_xsec <= 0):
        raise ValueError("The assumed cross section must be finite and positive")
    output = output.resolve()
    if not output.is_relative_to(Path(__file__).resolve().parents[2]):
        raise ValueError("Output must be inside minerva_tune")
    if output.exists():
        raise FileExistsError(output)
    if report["normalization"] != "none" or not report["prl_errata_release"]:
        raise ValueError("Expected unnormalized PRL Errata event rates")
    tree_entries = report["tree_entries"]
    if not 0 < report["entries"] <= tree_entries:
        raise ValueError("Invalid Truth entry counts in rate report")
    normalization_entries = report.get("normalization_entries", tree_entries)
    if not 0 < normalization_entries <= tree_entries:
        raise ValueError("Invalid normalization population in rate report")
    if report.get("truth_sample") in ("numu-ch", "numu-c12", "numu-ch-tracker") and normalization_entries > report["entries"]:
        raise ValueError("Target normalization population exceeds the scanned entries")
    if use_spline:
        normalization = spline_normalization(report, spline_file)
        normalize_rate = lambda row, field: scaled_rate(row, field, normalization)
    else:
        scale = total_xsec / normalization_entries
        normalization = {
            "method": "assumed inclusive cross section divided by normalization entry count and bin volume",
            "entries": normalization_entries,
            "population": report.get("normalization_population", "full Truth tree entries"),
            "assumed_total_cm2_per_nucleon": total_xsec,
            "cm2_per_nucleon_per_truth_entry": scale,
        }
        normalize_rate = lambda row, field: scale * float(row[field])
    grids = load_prl_binning(Path(report["prl_errata_release"]))
    tables, integrated = {}, {}
    available = CHANNELS if "channels" in report else ()
    mec_subchannels = MEC_SUBCHANNELS if "mec_pair_definition" in report else ()
    component_columns = ()
    if "mec_weight_components" in report:
        if not mec_subchannels or report["mec_weight_components"] != MEC_COMPONENT_WEIGHTS:
            raise ValueError("Unexpected standalone 2p2h weight definitions")
        component_columns = MEC_COMPONENT_COLUMNS
    output_channels = (*(available or ("true_ccqe", "true_2p2h")), *mec_subchannels, *component_columns)
    for name, (boundaries, published_rows, _) in grids.items():
        table = []
        weighted_rates, integrated_bins = [], []
        with (rates_dir / f"{name}.csv").open(newline="") as stream:
            reader = csv.DictReader(stream)
            raw_fields = tuple(f"raw_{channel}" for channel in CHANNELS)
            present_raw_fields = tuple(field for field in raw_fields if field in reader.fieldnames)
            if present_raw_fields and present_raw_fields != raw_fields:
                raise ValueError(f"Incomplete raw channel counts for {name}")
            mec_raw_fields = tuple(f"raw_{channel}" for channel in mec_subchannels)
            if mec_subchannels and not (
                available and present_raw_fields
                and set((*mec_subchannels, *mec_raw_fields)).issubset(reader.fieldnames)
            ):
                raise ValueError(f"Incomplete 2p2h subchannel columns for {name}")
            if reader.fieldnames[:6] != boundaries:
                raise ValueError(f"Unexpected bin-boundary columns for {name}")
            if not set(component_columns).issubset(reader.fieldnames):
                raise ValueError(f"Incomplete standalone 2p2h weights for {name}")
            for row in reader:
                bounds = tuple(float(row[key]) for key in boundaries)
                volume = prod(hi - lo for lo, hi in zip(bounds[::2], bounds[1::2]))
                raw, weighted = (float(row[key]) for key in ("raw_count", "sum_cv_weight"))
                if not all(map(isfinite, (volume, raw, weighted))) or volume <= 0 or raw < 0:
                    raise ValueError(f"Invalid bin volume or rate for {name}: {bounds}")
                weighted_rates.append(weighted)
                integrated_bins.append(normalize_rate(row, "sum_cv_weight"))
                contributions = [float(row[channel]) for channel in available]
                if available and (
                    not all(map(isfinite, contributions))
                    or not isclose(fsum(contributions), weighted, rel_tol=1e-12, abs_tol=1e-12)
                ):
                    raise ValueError(f"Channel weights do not sum to the total for {name}: {bounds}")
                components = ([normalize_rate(row, channel) / volume for channel in available]
                              if available else ["nan", "nan"])
                counts = [int(row[field]) for field in present_raw_fields]
                if counts and (min(counts) < 0 or sum(counts) != raw):
                    raise ValueError(f"Raw channel counts do not sum to the total for {name}: {bounds}")
                if mec_subchannels:
                    pair_weights = [float(row[channel]) for channel in mec_subchannels]
                    pair_counts = [int(row[field]) for field in mec_raw_fields]
                    if (not all(map(isfinite, pair_weights))
                            or not isclose(fsum(pair_weights), float(row["true_2p2h"]),
                                           rel_tol=1e-12, abs_tol=1e-12)
                            or min(pair_counts) < 0 or sum(pair_counts) != int(row["raw_true_2p2h"])):
                        raise ValueError(f"Pair subchannels do not sum to true 2p2h for {name}: {bounds}")
                    components.extend(normalize_rate(row, channel) / volume for channel in mec_subchannels)
                    counts.extend(pair_counts)
                if component_columns:
                    for prefix in MEC_COMPONENT_WEIGHTS:
                        total = float(row[f"{prefix}_true_2p2h"])
                        parts = [float(row[f"{prefix}_{channel}"]) for channel in mec_subchannels]
                        if (not all(map(isfinite, (total, *parts)))
                                or not isclose(fsum(parts), total, rel_tol=1e-12, abs_tol=1e-12)):
                            raise ValueError(f"{prefix} subchannels do not sum to true 2p2h for {name}: {bounds}")
                    components.extend(normalize_rate(row, key) / volume for key in component_columns)
                table.append((*bounds, normalize_rate(row, "sum_cv_weight") / volume, *components,
                              normalize_rate(row, "raw_count") / volume,
                              *(normalize_rate(row, field) / volume for field in (*present_raw_fields, *mec_raw_fields))))
        if [row[:6] for row in table] != list(published_rows):
            raise ValueError(f"Published bin boundaries or row order differ for {name}")
        if not isclose(fsum(weighted_rates), report["in_range_sum_cv_weight"][name], rel_tol=1e-12):
            raise ValueError(f"CSV weighted total differs from the rate report for {name}")
        tables[name] = (boundaries, table, (*present_raw_fields, *mec_raw_fields))
        integrated[name] = fsum(integrated_bins)

    output.mkdir()
    for name, (boundaries, table, raw_fields) in tables.items():
        with (output / f"{name}.csv").open("x", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow([*boundaries, "total", *output_channels, "unweighted_total",
                             *("unweighted_" + field[4:] for field in raw_fields)])
            writer.writerows(table)
    report.update(
        generator="geniev2",
        reweighting_enabled=False,  # plot_prl's separate BDT overlay switch
        rate_source=str(rates_dir.resolve()),
        normalization=normalization,
        unavailable_components=[channel for channel in CHANNELS if channel not in available],
        integrated_cv_xsec_cm2_per_nucleon=integrated,
    )
    with (output / "run_report.json").open("x") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
    print(json.dumps(report["normalization"], indent=2))
    print("Integrated CV cross section:", integrated)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rates-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--total-xsec", type=float,
                        help="Assumed flux-averaged inclusive cross section in cm^2/nucleon")
    parser.add_argument("--normalization", choices=("assumed", "genie-spline"), default="assumed",
                        help="Choose physical GENIE inclusive CC spline exposure or the legacy assumed normalization")
    parser.add_argument("--spline-file", type=Path, help="Override the GENIE 2.12.6 reference spline ROOT file")
    args = parser.parse_args()
    convert(args.rates_dir, args.output, args.total_xsec,
            use_spline=args.normalization == "genie-spline", spline_file=args.spline_file)


if __name__ == "__main__":
    main()
