#!/bin/bash
# this is intended for running DPS jobs
set -eo pipefail

# Positions follow dps/registered/run_boreal_biomass.yml. Model URLs are
# positional inputs handled by R, not DPS-staged file inputs.
if (( $# < 32 || $# > 33 )); then
  echo "Expected 32 positional inputs plus optional coefficient_seed (33); use the v3.3.x registration." >&2
  exit 64
fi
DBT_MODEL_URL="${22}"
ENT_MODEL_URL="${31}"
WORLD_MODEL_URL="${32}"
COEFFICIENT_SEED="${33:-27183}"
if [[ -z "$DBT_MODEL_URL" || -z "$ENT_MODEL_URL" || -z "$WORLD_MODEL_URL" ]]; then
  echo "dbt_model_url, ent_model_url and world_model_url must all be supplied." >&2
  exit 64
fi

basedir=$( cd "$(dirname "$0")" ; pwd -P )
libdir=$(dirname "$(dirname "${basedir}")")/lib

# This PWD is wherever the job is run (where the .sh is called from) 
OUTPUTDIR="${PWD}/output"
mkdir -p "$OUTPUTDIR"
source activate boreal
echo "basedir=${basedir}, outdir=${OUTPUTDIR}, coefficient_seed=${COEFFICIENT_SEED}"

# required arguments
args=(--in_tile_num "${7}")
args+=(--in_tile_fn "${8}")
args+=(--out_dir "${OUTPUTDIR}")

# optional arguments
[[ -n "${1}" ]] && args+=(--csv_list_fn "${1}")
[[ -n "${9}" ]] && args+=(--in_tile_field "${9}")
[[ -n "${29}" ]] && args+=(--atl08_year_list "${29}")

command=(python "${libdir}/merge_neighbors_atl08.py" "${args[@]}")
echo "${command[@]}"
"${command[@]}"

# Require the one merged CSV produced for this job instead of choosing an
# arbitrary file if the merge produced none or the output folder is ambiguous.
shopt -s nullglob
merged_csvs=("${OUTPUTDIR}"/*_merge_neighbors_*.csv)
if (( ${#merged_csvs[@]} != 1 )); then
  echo "Expected exactly one merged ATL08 CSV, found ${#merged_csvs[@]} in ${OUTPUTDIR}." >&2
  exit 1
fi
MERGED_ATL08_CSV="${merged_csvs[0]}"
echo "$MERGED_ATL08_CSV"

# required arguments
args=(--atl08_path "${MERGED_ATL08_CSV}")
args+=(--broad_path "${6}") # should be optional
args+=(--topo_path "${2}")
args+=(--hls_path "${3}")
args+=(--lc_path "${4}")
args+=(--boreal_vector_path "${17}") # should be optional
args+=(--ecoregions_path "${18}") # should be optional
args+=(--countries_path "${30}") # should be optional
args+=(--dbt_model_url "$DBT_MODEL_URL")
args+=(--ent_model_url "$ENT_MODEL_URL")
args+=(--world_model_url "$WORLD_MODEL_URL")
args+=(--coefficient_seed "$COEFFICIENT_SEED")
args+=(--year "${24}")

# optional arguments
[[ -n "${5}" ]] && args+=(--mask "${5}")
[[ -n "${10}" ]] && args+=(--n_iters "${10}")
[[ -n "${11}" ]] && args+=(--minDOY "${11}")
[[ -n "${12}" ]] && args+=(--maxDOY "${12}")
[[ -n "${13}" ]] && args+=(--max_sol_el "${13}")
[[ -n "${14}" ]] && args+=(--expand_training "${14}")
[[ -n "${15}" ]] && args+=(--local_train_perc "${15}")
[[ -n "${16}" ]] && args+=(--min_samples "${16}")
[[ -n "${19}" ]] && args+=(--predict_var "${19}")
[[ -n "${20}" ]] && args+=(--max_samples "${20}")
[[ -n "${21}" ]] && args+=(--pred_vars "${21}")
[[ -n "${23}" ]] && args+=(--sar_path "${23}")
[[ -n "${25}" ]] && args+=(--cores "${25}")
[[ -n "${26}" ]] && args+=(--ntree "${26}")
[[ -n "${27}" ]] && args+=(--zero_short_veg_height "${27}")
[[ -n "${28}" ]] && args+=(--slope_thresh "${28}")

command=(Rscript "${libdir}/mapBoreal_simple.R" "${args[@]}")
echo "${command[@]}"
"${command[@]}"

# Only catalog completed R outputs. DPS uploads this folder and ingests catalog.json.
python "${libdir}/write_boreal_stac.py" \
  --output-dir "$OUTPUTDIR" \
  --tile-num "${7}" \
  --atl08-year-list "${29}" \
  --atl08-index "${1}" \
  --tile-grid "${8}" \
  --tile-field "${9}"
