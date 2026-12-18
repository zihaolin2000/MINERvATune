"""Extract PRL Errata rates using Quinn's v4.4.1 Truth weight."""

import sys
from types import SimpleNamespace

from run_quinn_cv import OUTPUT_DIR, PROJECT, open_truth

sys.path.insert(0, str(PROJECT))
from extract_event_rates import extract, input_files, make_parser, validate_args


class FileView:
    """Present per-file entries while keeping MAT's FSI cache keyed by global entry."""

    def __init__(self, cv, weight, start, stop):
        self.cv = cv
        self.weight = weight
        self.start = start
        self.stop = stop

    def __len__(self):
        return self.stop - self.start

    def universe_at(self, entry):
        self.cv.SetEntry(self.start + entry)
        return self.cv

    def weights(self, entry):
        return SimpleNamespace(total=self.weight(self.universe_at(entry)))


def main():
    parser = make_parser()
    parser.description = __doc__
    parser.set_defaults(tune="4.4.1")
    parser.add_argument("--match-flux", action="store_true",
                        help="Use the flux settings of our v4.4.1 comparison")
    args = parser.parse_args()
    validate_args(parser, args)
    if (args.tune != "4.4.1" or args.fsi_qe_only or args.unweighted or args.mec_weight_components
            or args.reco_cuts or args.signal_definition != "dan" or args.truth_sample != "numu-ch"):
        parser.error("Quinn's extractor uses v4.4.1 with the Dan numu-CH Truth selection")
    if not args.output.resolve().is_relative_to(OUTPUT_DIR) or args.output.exists():
        parser.error("--output must be a new directory in workdir/testV441Quinn")
    paths = input_files(args.input, args.playlist_file)
    cv, weight, config = open_truth(paths, args.playlist, args.match_flux)
    total = cv.chain.GetEntries()
    chain = cv.chain.GetChain()
    offsets = [int(chain.GetTreeOffset()[i]) for i in range(len(paths))] + [total]
    if offsets[0] != 0 or any(lo >= hi for lo, hi in zip(offsets, offsets[1:])):
        raise RuntimeError("Expected a nonempty Truth tree in each MAD file")
    views = {path: FileView(cv, weight, lo, hi)
             for path, lo, hi in zip(paths, offsets, offsets[1:])}

    flux_label = "matched flux" if args.match_flux else "CCNuMu flux"
    extract(args, open_sample=views.__getitem__, weight_metadata={
        "weight": f"Quinn's MINERvA v4.4.1 CV ({flux_label})",
        "tuned_plot_label": f"Quinn v4.4.1 ({flux_label})",
        "elastic_fsi_interaction_types": [1, 2, 8],
        "flux_config": {
            "nue_constraint": config.USE_NUE_CONSTRAINT,
            "flux_universes": config.NUM_FLUX_UNIVERSE,
            "swapped": config.USE_SWAPPED,
        },
    })


if __name__ == "__main__":
    main()
