#!/usr/bin/env bash
set -e

repo_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
workdir="$repo_dir/workdir"
mkdir -p "$workdir"
cd "$workdir"

MCs=shortMC.txt
release=/exp/minerva/app/users/zihaolin/REWEIGHTworkdir/Valencia/PRL_PRD_data_release_Ziggy/PRL_Errata_release
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MPLCONFIGDIR="${MPLCONFIGDIR:-$workdir/.matplotlib_prl}"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-$workdir/.matplotlib_prl}"

tune=4.4.1
tag="v${tune//./}_CH_noFV_dan"
selection=dan
weights=()
comparison=false
mec_comparison=false
mec_pdf_suffix=
normalization=assumed
reference_args=()
if [[ ${1:-} == --unweighted ]]; then
  tag="GENIEv2_CH_noFV_final_state"
  selection=final-state
  weights=(--unweighted)
elif [[ ${1:-} == --compare ]]; then
  tag="GENIEv2_vs_v${tune//./}_CH_noFV_dan_mec_pairs"
  comparison=true
elif [[ ${1:-} == --compare-qe-fsi-only ]]; then
  tag="GENIEv2_vs_v${tune//./}_CH_noFV_dan_mec_pairs_qe_fsi_only"
  comparison=true
  weights=(--fsi-qe-only)
elif [[ ${1:-} == --compare-mec-weights ]]; then
  tag="v${tune//./}_CH_noFV_dan_either_muon_mec_weights"
  selection=dan-either-muon
  weights=(--mec-weight-components)
  mec_comparison=true
elif [[ ${1:-} == --compare-long || ${1:-} == --compare-long-spline ]]; then
  MCs=longMC.txt
  tag="GENIEv2_vs_v${tune//./}_CH_noFV_dan_either_muon_longMC"
  selection=dan-either-muon
  weights=(--mec-weight-components)
  comparison=true
  mec_comparison=true
  mec_pdf_suffix=_mec_weights
  if [[ ${1:-} == --compare-long-spline ]]; then
    nfiles=$(awk '{sub(/#.*/, ""); if ($0 ~ /[^[:space:]]/) n++} END {print n+0}' "$MCs")
    tag="${tag}_spline_${nfiles}files"
    normalization=genie-spline
    reference_args=(--spline-reference)
  fi
fi
rates_dir="rates_prl_errata_${tag}"
xsec_dir="xsec_prl_errata_${tag}"

python -B "$repo_dir/extraction/src/extract_event_rates.py" \
  --playlist-file "$MCs" --config "$repo_dir/extraction/config.json" \
  --playlist minervame1A --release-dir "$release" \
  --tune "$tune" --truth-sample numu-ch --signal-definition "$selection" "${weights[@]}" \
  "${reference_args[@]}" \
  --output "$rates_dir"

python -B "$repo_dir/extraction/src/extract_prl_cross_sections.py" --rates-dir "$rates_dir" \
  --normalization "$normalization" --output "$xsec_dir"
if [[ $comparison == true ]]; then
  python -B "$repo_dir/extraction/src/plot_mad_tune_comparison.py" --tuned-dir "$xsec_dir" \
    --output "prl_${tag}.pdf"
fi
if [[ $mec_comparison == true ]]; then
  python -B "$repo_dir/extraction/src/plot_mec_weight_comparison.py" --xsec-dir "$xsec_dir" \
    --output "prl_${tag}${mec_pdf_suffix}.pdf"
fi
if [[ $comparison == false && $mec_comparison == false ]]; then
  python -B "$repo_dir/../minerva_3dxsec/comparison/plot_prl.py" \
    --mc-dir "$xsec_dir" --output "prl_${tag}.pdf"
fi
