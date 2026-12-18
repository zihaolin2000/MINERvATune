#!/usr/bin/env bash
set -euo pipefail

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
project=$(dirname -- "$script_dir")
workdir="$project/workdir/testV441Quinn"
mkdir -p "$workdir"
cd "$project/workdir"

release=/exp/minerva/app/users/zihaolin/REWEIGHTworkdir/Valencia/PRL_PRD_data_release_Ziggy/PRL_Errata_release
source_args=(--playlist-file shortMC.txt)
flux_args=()
limit_args=()
flux=ccnumu_flux
input_tag=
limit_tag=
while (($#)); do
  case "$1" in
    --match-flux)
      flux_args=(--match-flux)
      flux=matched_flux
      shift
      ;;
    --input)
      source_args=(--input "${2:?Expected a MAD ROOT file}")
      input_tag="_$(basename -- "$2" .root)"
      shift 2
      ;;
    --max-entries)
      limit_args=(--max-entries "${2:?Expected a positive entry limit}")
      limit_tag="_${2}entries"
      shift 2
      ;;
    *)
      printf 'Usage: %s [--match-flux] [--input ROOT] [--max-entries N]\n' "$0" >&2
      exit 2
      ;;
  esac
done

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MPLCONFIGDIR="${MPLCONFIGDIR:-$project/workdir/.matplotlib_prl}"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-$project/workdir/.matplotlib_prl}"
tag="quinn_v441_${flux}${input_tag}${limit_tag}"
rates="$workdir/rates_$tag"
xsec="$workdir/xsec_$tag"
pdf="$workdir/prl_$tag.pdf"
for output in "$rates" "$xsec" "$pdf"; do
  if [[ -e "$output" ]]; then
    printf 'Output already exists: %s\n' "$output" >&2
    exit 1
  fi
done

python -B "$script_dir/extract_prl_rates.py" "${source_args[@]}" \
  --config "$project/../minerva_3dxsec/grid_workflow/config.json" \
  --playlist minervame1A --release-dir "$release" \
  "${flux_args[@]}" "${limit_args[@]}" --output "$rates"

python -B "$project/extract_prl_cross_sections.py" --rates-dir "$rates" --output "$xsec"
python -B "$project/plot_mad_tune_comparison.py" --tuned-dir "$xsec" --output "$pdf"
