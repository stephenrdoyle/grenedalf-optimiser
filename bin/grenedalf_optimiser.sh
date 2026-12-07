#!/usr/bin/env bash
# grenedalf_optimiser.sh CONFIG STEP
#
# Chooses grenedalf filter settings from the technical properties of pool-seq BAMs,
# before any biological signal is looked at. See README.md.
#
# To run everything, and again after any update (git pull) or config change:
#
#     grenedalf_optimiser.sh CONFIG run
#
# run creates the conda environment if it is missing, checks the inputs, then runs the
# whole analysis: one LSF job when bsub is available, otherwise in this shell
# (SCHEDULER=lsf|local in the config). Slow results (GenMap, mosdepth, grenedalf) are
# reused while their inputs are unchanged, so a rerun only redoes what changed.
# FORCE=1 redoes everything. Results: OUT/optimiser_report.html and OUT/grenedalf_commands.sh.
#
# Individual steps, optional (debugging, or rebuilding one part), in run order:
#   setup      create (or update) the conda environment from environment.yml
#   check      preflight: tools, python packages, grenedalf options, BAMs, indexes, contig names
#   mask       GenMap mappability + mosdepth depth bins -> accessibility mask
#   profile    per-pool depth distribution in the accessible genome, samtools stats
#   thresholds per-pool depth bounds (fold and fitted), minimum allele count
#   chromclass X and mitochondrion against autosomes (separate runs, pool sizes)
#   variance   kind of depth variation: noise or blocks, shared or pool-specific
#   quantize   mosdepth --quantize per pool at the bound cut points
#   depthmask  depth masks for the recommended bounds
#   pilot      grenedalf with the recommended settings -> linkage scale, window width, mask check
#   grid       grenedalf over a grid of settings -> technical assessment
#   params     OUT/params.sh and OUT/grenedalf_commands.sh
#   report     OUT/optimiser_report.html
#   all        every step from mask to report, in this shell (what run submits)
# pilot and grid use the whole genome unless REGION is set (e.g. one chromosome to try out).
#
# Every step activates the conda environment CONDA_ENV (default grenedalf-optimiser; a
# name or a path) when it exists; CONDA_ENV=none uses whatever is on PATH (e.g. modules).

set -euo pipefail

if [[ $# -ne 2 ]]; then
    sed -n '2,/^$/p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
fi

CONFIG=$1
STEP=$2
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
OPTIMISER=(python3 "$HERE/grenedalf_optimiser.py")

# Defaults; the config overrides them
CONDA_ENV=grenedalf-optimiser
SCHEDULER=auto        # run: auto (LSF if bsub is available), lsf, or local
LSF_QUEUE=long
LSF_MEM=32000         # MB
THREADS=4
KMER=150
GENMAP_ERRORS=2
MAPPABILITY_BEDGRAPH=
SOFTMASK=0
BIN=1000
SEX_CHROMS=           # sex chromosome (X or Z) contig name(s), comma separated; empty: none
MITO_CHROMS=          # mitochondrial contig name(s), comma separated; empty: none
CHROM_REGEX=.         # optional: only contigs matching this are analysed (default all)
REGION=               # empty: whole genome (recommended); or a grenedalf --filter-region for a quick trial
POOL_SIZES=           # per-pool sizes, POOL=N,POOL=N (overrides POOL_SIZE)
MALE_FRACTION=        # known male fraction (0.5 for 50:50), or POOL=m,...; empty = estimate from X depth
MAPQ=30
BASEQ=30
MIN_FOLD=0.5
MAX_FOLD=2.0
ABS_MIN_DEPTH=10
REL_FLOOR_FOLD=0.25   # relative bounds: the absolute lower bound per base (x median, at least ABS_MIN_DEPTH)
GRID_MIN_FOLDS=0.33,0.67
GRID_MAX_FOLDS=1.5,3.0
GRID_SMOOTH=100       # depth judged on blocks of this many bp in the smoothed_masks grid run
TARGET_SNPS=50
LD_REGION=            # chromosomes for the linkage scale (space separated); default: all analysed
LD_MAX_DIST=100000
PILOT_WINDOW=5000
FST_METHOD=unbiased-nei
TOLERANCE=0.05
JUDGE_FST=0   # 1: FST statistics also judged, with their own choice
GRENEDALF=grenedalf
MOSDEPTH=mosdepth
SAMTOOLS=samtools
GENMAP=genmap
# shellcheck source=/dev/null
source "$CONFIG"

: "${REF:?set REF in the config}" "${FAI:?set FAI}" "${OUT:?set OUT}"
[[ -n "${POOL_SIZE:-}${POOL_SIZES:-}" ]] || { echo "set POOL_SIZE (or POOL_SIZES) in the config" >&2; exit 1; }
# The pools: BAMS=(...) if set; else the files listed in BAM_LIST; else every *.bam in BAM_DIR.
# BAM_LIST: one BAM per line, either a bare path or a comma/tab/space separated row
# (e.g. sample_id,bam) from which the field ending in .bam is used; lines with no .bam field
# (headers, # comments, blanks) are skipped; relative paths are taken from BAM_DIR
if [[ -z "${BAMS+x}" || ${#BAMS[@]} -eq 0 ]]; then
    BAMS=()
    if [[ -n "${BAM_LIST:-}" ]]; then
        [[ -s "$BAM_LIST" ]] || { echo "BAM_LIST=$BAM_LIST not found or empty" >&2; exit 1; }
        while IFS= read -r line || [[ -n "$line" ]]; do
            line=${line%$'\r'}
            [[ $line == \#* ]] && continue
            b=""
            IFS=$', \t' read -r -a fields <<< "$line"
            for f in "${fields[@]}"; do [[ $f == *.bam ]] && b=$f; done
            [[ -z "$b" ]] && continue
            [[ $b == /* || -z "${BAM_DIR:-}" ]] || b=$BAM_DIR/$b
            BAMS+=("$b")
        done < "$BAM_LIST"
    elif [[ -n "${BAM_DIR:-}" ]]; then
        shopt -s nullglob
        BAMS=("$BAM_DIR"/*.bam)
        shopt -u nullglob
    fi
    [[ ${#BAMS[@]} -gt 0 ]] || { echo "set BAM_DIR (every .bam in it), BAM_LIST (a file of BAM paths) or BAMS=(...) in the config" >&2; exit 1; }
fi
REGION=${REGION:-${PILOT_REGION:-}}   # PILOT_REGION: older configs

# Older configs named contigs by regex (X_REGEX, MITO_REGEX): turn those into name lists
if [[ -z "$SEX_CHROMS" && -n "${X_REGEX:-}" && -s "$FAI" ]]; then
    SEX_CHROMS=$(cut -f1 "$FAI" | grep -E -- "$X_REGEX" | paste -sd, - || true)
fi
if [[ -z "$MITO_CHROMS" && -n "${MITO_REGEX:-}" && -s "$FAI" ]]; then
    MITO_CHROMS=$(cut -f1 "$FAI" | grep -E -- "$MITO_REGEX" | paste -sd, - || true)
fi
SEX_CHROMS=${SEX_CHROMS// /}
MITO_CHROMS=${MITO_CHROMS// /}
# Settings that also appear in step outputs; load_params keeps the config's values
CONFIG_OWNED="MIN_FOLD MAX_FOLD TOLERANCE MITO_CHROMS SEX_CHROMS MALE_FRACTION POOL_SIZE POOL_SIZES TARGET_SNPS"

# Pools are named as grenedalf names samples: the BAM file name without its extension
NAMES=()
for bam in "${BAMS[@]}"; do
    n=$(basename "$bam")
    NAMES+=("${n%.*}")
done

log() { echo "[$(date '+%F %T')] $*" >&2; }

# --- Cache for the slow steps (GenMap, mosdepth, samtools, grenedalf). Each records a
# signature of its exact inputs (settings, mask checksums, BAM size and date); a rerun
# reuses the outputs while the signature matches and recomputes when anything changed.
# FORCE=1 recomputes everything.
file_id() { [[ -e "$1" ]] && echo "$1:$(wc -c < "$1" | tr -d ' '):$(date -r "$1" +%s)" || echo "$1:missing"; }
file_sum() { [[ -e "$1" ]] && cksum < "$1" | cut -d' ' -f1 || echo missing; }
bam_ids() { local b; for b in "${BAMS[@]}"; do file_id "$b"; done | tr '\n' ' '; }
# up_to_date SIGFILE SIGNATURE OUTPUT...
up_to_date() {
    local sigfile=$1 sig=$2 f
    shift 2
    [[ "${FORCE:-0}" == 1 ]] && return 1
    [[ -f "$sigfile" && "$(cat "$sigfile")" == "$sig" ]] || return 1
    for f in "$@"; do [[ -s "$f" ]] || return 1; done
}
# up_to_date_or_adopt: as up_to_date, but outputs made before signatures existed are adopted.
# Only for steps whose inputs are the BAMs and fixed settings (GenMap, mosdepth bins,
# profile, frequency), which a code update cannot change.
up_to_date_or_adopt() {
    local sigfile=$1 sig=$2 f
    up_to_date "$@" && return 0
    [[ "${FORCE:-0}" == 1 || -f "$sigfile" ]] && return 1
    for f in "${@:3}"; do [[ -s "$f" ]] || return 1; done
    echo "$sig" > "$sigfile"
}

# conda: find it even in a non-interactive shell (LSF job), then activate CONDA_ENV
conda_init() {
    local base=""
    if command -v conda > /dev/null; then
        base=$(conda info --base 2> /dev/null)
    elif [[ -n "${CONDA_EXE:-}" ]]; then
        base=$(dirname "$(dirname "$CONDA_EXE")")
    else
        for d in "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/miniconda3" "$HOME/anaconda3"; do
            [[ -x "$d/bin/conda" ]] && { base=$d; break; }
        done
    fi
    [[ -n "$base" && -f "$base/etc/profile.d/conda.sh" ]] || return 1
    set +u
    # shellcheck source=/dev/null
    source "$base/etc/profile.d/conda.sh"
    [[ -f "$base/etc/profile.d/mamba.sh" ]] && source "$base/etc/profile.d/mamba.sh"
    set -u
}

conda_env_exists() {
    [[ -d "$CONDA_ENV" ]] && return 0
    # Names and paths of all environments (an environment outside envs_dirs is listed by path
    # only, so its directory name counts too). The list is read in full before matching:
    # "grep -q" inside a pipeline can exit early and fail the pipeline under pipefail.
    local list rc=0
    set +u                                  # conda's shell function may use unset variables
    list=$(conda env list 2> /dev/null) || rc=$?
    set -u
    [[ $rc == 0 ]] || return 1
    CONDA_ENVS_SEEN=$(awk '$1 !~ /^#/ && NF {print $1; print $NF; n = split($NF, p, "/"); print p[n]}' <<<"$list")
    [[ $'\n'"$CONDA_ENVS_SEEN"$'\n' == *$'\n'"$CONDA_ENV"$'\n'* ]]
}

activate_env() {
    [[ "$CONDA_ENV" == none || "${CONDA_DEFAULT_ENV:-}" == "$CONDA_ENV" || "${CONDA_PREFIX:-}" == "$CONDA_ENV" ]] && return 0
    if ! conda_init; then
        log "conda not found; using tools on PATH (set CONDA_ENV=none to silence this)"
        return 0
    fi
    if conda_env_exists; then
        set +u
        conda activate "$CONDA_ENV"
        set -u
        log "conda environment: $CONDA_ENV"
    else
        log "conda environment $CONDA_ENV not found (create it with the setup step); using tools on PATH"
        log "  environments conda lists: $(awk '!seen[$0]++' <<<"${CONDA_ENVS_SEEN:-}" | grep -v / | head -10 | tr '\n' ' ')"
    fi
}

step_setup() {
    local yml="$HERE/../environment.yml" tool=conda
    conda_init || { echo "conda not found: install miniforge, or load the farm's conda module" >&2; exit 1; }
    command -v mamba > /dev/null && tool=mamba
    local where=(-n "$CONDA_ENV")
    [[ "$CONDA_ENV" == */* ]] && where=(-p "$CONDA_ENV")
    if conda_env_exists; then
        log "updating $CONDA_ENV from $yml"
        "$tool" env update "${where[@]}" -f "$yml" --prune
    else
        log "creating $CONDA_ENV from $yml"
        "$tool" env create "${where[@]}" -f "$yml"
    fi
    activate_env
    local t
    for t in grenedalf mosdepth samtools genmap python3; do
        log "  $t: $(command -v "$t" || echo MISSING)"
    done
}

if [[ "$STEP" == setup ]]; then
    step_setup
    exit 0
fi
if [[ "$STEP" == run && "$CONDA_ENV" != none ]] && ! { conda_init && conda_env_exists; }; then
    log "== setup (conda environment $CONDA_ENV not found)"
    step_setup
fi
activate_env

mkdir -p "$OUT"/{mappability,depth,profile,quantize,pilot,grid}
OUT=$(cd "$OUT" && pwd)
P="$OUT/optimiser"

# Pool sizes: POOL_SPEC for the python steps; POOL_SIZE_ARG for grenedalf --pool-sizes
# (a number, or a sample<TAB>size file when the pools differ)
if [[ -n "${POOL_SIZES:-}" ]]; then
    POOL_SPEC=$POOL_SIZES
    POOL_SIZE_ARG="$OUT/pool_sizes.tsv"
    tr ',' '\n' <<<"$POOL_SIZES" | tr '=' '\t' > "$POOL_SIZE_ARG"
else
    POOL_SPEC=$POOL_SIZE
    POOL_SIZE_ARG=$POOL_SIZE
fi

# Results of earlier steps are read back from OUT/optimiser.*.params. Some of those files
# also record settings the config owns (e.g. MAX_FOLD): the config always wins, so a
# changed setting takes effect on a rerun rather than being overridden by the last run.
load_params() {
    local v saved=()
    for v in $CONFIG_OWNED; do saved+=("$v=${!v-}"); done
    for f in "$P".mask.params "$P".thresholds.params "$P".chromclass.params "$P".depthmask.params \
             "$P".windows.params "$P".assess.params; do
        # shellcheck source=/dev/null
        [[ -f "$f" ]] && source "$f"
    done
    for v in "${saved[@]}"; do printf -v "${v%%=*}" '%s' "${v#*=}"; done
    return 0
}

check_grenedalf() {
    local help
    help=$("$GRENEDALF" diversity --help 2>&1)
    for opt in --filter-mask-total-bed --filter-mask-samples-bed-list ${REGION:+--filter-region} \
               --filter-sample-min-count --filter-sample-min-read-depth --filter-sample-max-read-depth \
               --allow-file-overwriting; do
        grep -q -- "$opt" <<<"$help" || { echo "grenedalf diversity has no $opt; this tool needs grenedalf >= 0.6" >&2; exit 1; }
    done
}

# run_grenedalf DIR TOTAL_MASK SAMPLE_MASK_LIST MIN_COUNT MIN_DEPTH MAX_DEPTH WIDTH STRIDE
run_grenedalf() {
    local dir=$1 mask=$2 sample_masks=$3 mc=$4 mind=$5 maxd=$6 width=$7 stride=$8
    local args=(--reference-genome-fai "$FAI" --threads "$THREADS"
                --sam-min-map-qual "$MAPQ" --sam-min-base-qual "$BASEQ"
                --filter-mask-total-bed "$mask"
                --filter-sample-min-count "$mc"
                --filter-sample-min-read-depth "$mind" --filter-sample-max-read-depth "$maxd"
                --window-type interval --window-interval-width "$width" --window-interval-stride "$stride"
                --window-average-policy valid-loci
                --pool-sizes "$POOL_SIZE_ARG" --separator-char tab --out-dir "$dir" --allow-file-overwriting)
    if [[ -n "$REGION" ]]; then args+=(--filter-region "$REGION"); fi
    if [[ -n "$sample_masks" ]]; then args+=(--filter-mask-samples-bed-list "$sample_masks"); fi
    for bam in "${BAMS[@]}"; do args+=(--sam-path "$bam"); done
    mkdir -p "$dir"
    # Tajima's D is not used (grenedalf computes it only with a minimum count of exactly 2)
    local tajima=(--no-tajima-d)
    local sm_sums="" f
    if [[ -n "$sample_masks" ]]; then
        while IFS=$'\t' read -r _ f; do sm_sums+=" $(file_sum "$f")"; done < "$sample_masks"
    fi
    local gsig="${args[*]} ${tajima[*]:-} $FST_METHOD mask=$(file_sum "$mask") sample_masks=$sm_sums pools=$(file_sum "$POOL_SIZE_ARG") $(bam_ids)"
    if up_to_date "$dir/.signature" "$gsig" "$dir/diversity.csv" "$dir/fst.csv"; then
        log "grenedalf $(basename "$dir"): reusing"
        return 0
    fi
    "$GRENEDALF" diversity "${args[@]}" ${tajima[@]+"${tajima[@]}"} > "$dir/diversity.log" 2>&1 \
        || { tail -5 "$dir/diversity.log" >&2; return 1; }
    "$GRENEDALF" fst "${args[@]}" --method "$FST_METHOD" > "$dir/fst.log" 2>&1 \
        || { tail -5 "$dir/fst.log" >&2; return 1; }
    echo "$gsig" > "$dir/.signature"
}

step_check() {
    local problems=0
    bad() { echo "  PROBLEM: $*"; problems=$((problems + 1)); }
    ok() { echo "  ok: $*"; }

    echo "tools (conda environment: ${CONDA_DEFAULT_ENV:-none active})"
    for t in "$MOSDEPTH" "$SAMTOOLS" "$GRENEDALF" python3; do
        if command -v "$t" > /dev/null; then ok "$t ($(command -v "$t"))"; else bad "$t not on PATH (run the setup step, or set CONDA_ENV)"; fi
    done
    if [[ -z "$MAPPABILITY_BEDGRAPH" ]]; then
        if command -v "$GENMAP" > /dev/null; then ok "$GENMAP"; else bad "$GENMAP not on PATH (or set MAPPABILITY_BEDGRAPH)"; fi
    elif [[ -s "$MAPPABILITY_BEDGRAPH" ]]; then ok "mappability bedGraph $MAPPABILITY_BEDGRAPH"
    else bad "MAPPABILITY_BEDGRAPH $MAPPABILITY_BEDGRAPH not found"; fi
    if python3 -c "import numpy, pandas" 2> /dev/null; then
        ok "python3 numpy $(python3 -c 'import numpy; print(numpy.__version__)'), pandas $(python3 -c 'import pandas; print(pandas.__version__)')"
    else
        bad "python3 cannot import numpy and pandas"
    fi
    if command -v "$GRENEDALF" > /dev/null; then
        local help opt
        local missing_opts=0
        help=$("$GRENEDALF" diversity --help 2>&1)
        for opt in --filter-mask-total-bed --filter-mask-samples-bed-list --filter-sample-min-count \
                   --filter-sample-min-read-depth --filter-sample-max-read-depth --allow-file-overwriting \
                   --pool-sizes --no-tajima-d ${REGION:+--filter-region}; do
            if ! grep -q -- "$opt" <<<"$help"; then bad "grenedalf diversity has no $opt"; missing_opts=1; fi
        done
        help=$("$GRENEDALF" frequency --help 2>&1)
        for opt in --filter-mask-total-bed --filter-mask-samples-bed-list; do
            if ! grep -q -- "$opt" <<<"$help"; then bad "grenedalf frequency has no $opt"; missing_opts=1; fi
        done
        [[ $missing_opts == 0 ]] && ok "grenedalf options present ($(grep -o -m1 -E 'v?[0-9]+\.[0-9]+\.[0-9]+' <<<"$("$GRENEDALF" --version 2>&1)" || echo "version unknown"))"
    fi

    echo "inputs"
    [[ -s "$REF" ]] && ok "reference $REF" || bad "reference $REF not found"
    [[ -s "$FAI" ]] && ok "index $FAI ($(wc -l < "$FAI") contigs)" || bad "fai $FAI not found"
    local i bam dup
    dup=$(printf '%s\n' "${NAMES[@]}" | sort | uniq -d)
    [[ -z "$dup" ]] || bad "pool names (BAM file names) not unique: $dup"
    for i in "${!BAMS[@]}"; do
        bam=${BAMS[$i]}
        if [[ ! -s "$bam" ]]; then bad "BAM $bam not found"; continue; fi
        if [[ -e "$bam.bai" || -e "${bam%.bam}.bai" || -e "$bam.csi" ]]; then ok "${NAMES[$i]}: $bam (indexed)"
        else bad "$bam has no .bai/.csi index"; fi
    done
    if [[ -s "${BAMS[0]}" && -s "$FAI" ]] && command -v "$SAMTOOLS" > /dev/null; then
        local missing
        missing=$(comm -13 <("$SAMTOOLS" view -H "${BAMS[0]}" | awk -F'\t' '$1=="@SQ" {sub("SN:","",$2); print $2}' | sort) \
                           <(cut -f1 "$FAI" | sort) | head -5)
        [[ -z "$missing" ]] && ok "every reference contig is in the BAM header" \
            || bad "reference contigs missing from ${BAMS[0]} header (wrong reference?): $missing"
    fi

    echo "chromosome classes (from $FAI)"
    local c all_contigs analysed n_a
    all_contigs=$(cut -f1 "$FAI")
    for c in ${SEX_CHROMS//,/ } ${MITO_CHROMS//,/ }; do
        grep -qx -- "$c" <<<"$all_contigs" || bad "contig $c (SEX_CHROMS / MITO_CHROMS) is not in $FAI"
    done
    analysed=$(grep -E -- "$CHROM_REGEX" <<<"$all_contigs" || true)
    local autos
    autos=$(grep -v -x -F -f <(tr ',' '\n' <<<"$SEX_CHROMS,$MITO_CHROMS" | grep .) <<<"$analysed" || true)
    [[ -z "$SEX_CHROMS$MITO_CHROMS" ]] && autos=$analysed
    n_a=$(grep -c . <<<"$autos" || true)
    echo "  autosomal ($n_a): $(head -8 <<<"$autos" | tr '\n' ' ')$([[ $n_a -gt 8 ]] && echo "...")"
    echo "  sex chromosome: ${SEX_CHROMS:-none named}"
    echo "  mitochondrion: ${MITO_CHROMS:-none named}"
    local n_out
    n_out=$(grep -v -E -- "$CHROM_REGEX" <<<"$all_contigs" | grep -c . || true)
    [[ $n_out -gt 0 ]] && echo "  not analysed (CHROM_REGEX): $n_out contig(s)"
    [[ $n_a -gt 0 ]] || bad "no autosomal contigs left"
    echo "  pool sizes: ${POOL_SPEC}; male fraction: ${MALE_FRACTION:-estimated from X depth}; region: ${REGION:-whole genome}"

    if [[ $problems -gt 0 ]]; then echo "$problems problem(s): fix before running" >&2; exit 1; fi
    echo "all checks passed"
}

step_mask() {
    local bedgraph=$MAPPABILITY_BEDGRAPH
    if [[ -z "$bedgraph" ]]; then
        bedgraph=$(ls "$OUT"/mappability/*.genmap.bedgraph 2>/dev/null | head -1 || true)
        local gsig="genmap k=$KMER e=$GENMAP_ERRORS $(file_id "$REF")"
        if [[ -n "$bedgraph" ]] && up_to_date_or_adopt "$OUT/mappability/.signature" "$gsig" "$bedgraph"; then
            log "GenMap mappability: reusing $bedgraph"
        else
            rm -f "$OUT"/mappability/*.genmap.bedgraph
            log "GenMap index and map (k=$KMER, e=$GENMAP_ERRORS)"
            rm -rf "$OUT/mappability/index"
            "$GENMAP" index -F "$REF" -I "$OUT/mappability/index"
            "$GENMAP" map -K "$KMER" -E "$GENMAP_ERRORS" -I "$OUT/mappability/index" \
                -O "$OUT/mappability" -bg -T "$THREADS"
            bedgraph=$(ls "$OUT"/mappability/*.genmap.bedgraph | head -1)
            echo "$gsig" > "$OUT/mappability/.signature"
        fi
    fi
    local depth_args=()
    for i in "${!BAMS[@]}"; do
        n=${NAMES[$i]}
        for mq in 0 "$MAPQ"; do
            local dsig="bins=$BIN mapq=$mq $(file_id "${BAMS[$i]}")"
            if up_to_date_or_adopt "$OUT/depth/$n.mq$mq.signature" "$dsig" "$OUT/depth/$n.mq$mq.regions.bed.gz"; then
                log "mosdepth $n MAPQ>=$mq: reusing"
            else
                log "mosdepth $n MAPQ>=$mq"
                "$MOSDEPTH" -t "$THREADS" -n --by "$BIN" --mapq "$mq" "$OUT/depth/$n.mq$mq" "${BAMS[$i]}"
                echo "$dsig" > "$OUT/depth/$n.mq$mq.signature"
            fi
        done
        depth_args+=(--depth "$n" "$OUT/depth/$n.mq0.regions.bed.gz" "$OUT/depth/$n.mq$MAPQ.regions.bed.gz")
    done
    local soft=()
    [[ "$SOFTMASK" == 1 ]] && soft=(--softmask)
    "${OPTIMISER[@]}" mask --fai "$FAI" --ref "$REF" ${soft[@]+"${soft[@]}"} --genmap "$bedgraph" --kmer "$KMER" \
        --chrom-regex "$CHROM_REGEX" --exclude-chroms "$MITO_CHROMS" "${depth_args[@]}" --out "$P"
}

step_profile() {
    load_params
    for i in "${!BAMS[@]}"; do
        n=${NAMES[$i]}
        local psig="mapq=$MAPQ accessible=$(file_sum "$ACCESSIBLE_BED") $(file_id "${BAMS[$i]}")"
        if up_to_date_or_adopt "$OUT/profile/$n.signature" "$psig" "$OUT/profile/$n.mosdepth.region.dist.txt" "$OUT/profile/$n.stats"; then
            log "profile $n: reusing"
            continue
        fi
        log "profile $n"
        "$MOSDEPTH" -t "$THREADS" -n --by "$ACCESSIBLE_BED" --mapq "$MAPQ" "$OUT/profile/$n" "${BAMS[$i]}"
        "$SAMTOOLS" stats -@ "$THREADS" "${BAMS[$i]}" > "$OUT/profile/$n.stats"
        echo "$psig" > "$OUT/profile/$n.signature"
    done
}

step_thresholds() {
    local a=()
    for n in "${NAMES[@]}"; do
        a+=(--dist "$n" "$OUT/profile/$n.mosdepth.region.dist.txt" --stats "$n" "$OUT/profile/$n.stats")
    done
    "${OPTIMISER[@]}" thresholds "${a[@]}" --mask-summary "$P.mask_summary.tsv" --x-chroms "$SEX_CHROMS" \
        --min-fold "$MIN_FOLD" --max-fold "$MAX_FOLD" --abs-min-depth "$ABS_MIN_DEPTH" \
        --grid-min-folds "$GRID_MIN_FOLDS,$REL_FLOOR_FOLD" --grid-max-folds "$GRID_MAX_FOLDS" \
        --base-qual "$BASEQ" --map-qual "$MAPQ" --pool-sizes "$POOL_SPEC" --out "$P"
}

step_chromclass() {
    load_params
    local a=()
    for n in "${NAMES[@]}"; do
        a+=(--depth "$n" "$OUT/depth/$n.mq$MAPQ.regions.bed.gz" --depth-mq0 "$n" "$OUT/depth/$n.mq0.regions.bed.gz")
    done
    "${OPTIMISER[@]}" chromclass "${a[@]}" --fai "$FAI" --mask-bed "$MASK_BED" --chrom-regex "$CHROM_REGEX" \
        --x-chroms "$SEX_CHROMS" --mito-chroms "$MITO_CHROMS" --pool-sizes "$POOL_SPEC" \
        ${MALE_FRACTION:+--male-fraction "$MALE_FRACTION"} \
        --min-fold "$MIN_FOLD" --max-fold "$MAX_FOLD" --abs-min-depth "$ABS_MIN_DEPTH" --out "$P"
}

step_variance() {
    load_params
    local a=()
    for n in "${NAMES[@]}"; do
        a+=(--depth "$n" "$OUT/depth/$n.mq$MAPQ.regions.bed.gz" --dist "$n" "$OUT/profile/$n.mosdepth.region.dist.txt")
    done
    "${OPTIMISER[@]}" variance "${a[@]}" --mask-summary "$P.mask_summary.tsv" --chrom-class "$P.chrom_class.tsv" \
        --thresholds "$P.depth_thresholds.tsv" --mask-bed "$MASK_BED" --out "$P"
}

step_quantize() {
    for i in "${!BAMS[@]}"; do
        n=${NAMES[$i]}
        spec=$(awk -v n="$n" '$1 == n {print $2}' "$P.quantize.tsv")
        local qsig="quantize=$spec mapq=$MAPQ $(file_id "${BAMS[$i]}")"
        if up_to_date "$OUT/quantize/$n.signature" "$qsig" "$OUT/quantize/$n.quantized.bed.gz"; then
            log "mosdepth --quantize $n: reusing"
            continue
        fi
        log "mosdepth --quantize $spec $n"
        "$MOSDEPTH" -t "$THREADS" -n --quantize "$spec" --mapq "$MAPQ" "$OUT/quantize/$n" "${BAMS[$i]}"
        echo "$qsig" > "$OUT/quantize/$n.signature"
    done
}

# depthmask PREFIX MIN_FOLD MAX_FOLD MODE BASE_MASK [BOUND_METHOD] [SMOOTH]
depthmask() {
    local a=()
    for n in "${NAMES[@]}"; do
        a+=(--quantized "$n" "$OUT/quantize/$n.quantized.bed.gz" --bins "$n" "$OUT/depth/$n.mq$MAPQ.regions.bed.gz")
    done
    "${OPTIMISER[@]}" depthmask "${a[@]}" --thresholds "$P.depth_thresholds.tsv" --chrom-class "$P.chrom_class.tsv" \
        --fai "$FAI" --base-mask "$5" --min-fold "$2" --max-fold "$3" --mode "$4" --bound-method "${6:-fold}" \
        --floor-fold "$REL_FLOOR_FOLD" --smooth "${7:-0}" --out "$1"
}

step_depthmask() {
    load_params
    depthmask "$P" "$MIN_FOLD" "$MAX_FOLD" shared "$MASK_BED"
}

step_pilot() {
    check_grenedalf
    load_params
    run_grenedalf "$OUT/pilot" "$TOTAL_MASK_BED" "$SAMPLE_MASK_LIST" "$MIN_COUNT" "$MIN_DEPTH" "$MAX_DEPTH" \
        "$PILOT_WINDOW" "$((PILOT_WINDOW / 2))"

    # Allele counts for the linkage scale. grenedalf frequency takes no sample filters,
    # so the ld step applies the mask, minimum count and depth bounds itself.
    local fsig="frequency mapq=$MAPQ baseq=$BASEQ $(bam_ids)"
    if up_to_date_or_adopt "$OUT/pilot/frequency.signature" "$fsig" "$OUT/pilot/frequency.csv.gz"; then
        log "grenedalf frequency: reusing"
    else
        local sam=()
        for bam in "${BAMS[@]}"; do sam+=(--sam-path "$bam"); done
        "$GRENEDALF" frequency --reference-genome-fai "$FAI" --threads "$THREADS" \
            --sam-min-map-qual "$MAPQ" --sam-min-base-qual "$BASEQ" "${sam[@]}" \
            --write-sample-counts --separator-char tab --compress \
            --out-dir "$OUT/pilot" --allow-file-overwriting > "$OUT/pilot/frequency.log" 2>&1
        echo "$fsig" > "$OUT/pilot/frequency.signature"
    fi
    local ld_region=${LD_REGION:-${REGION%%:*}}
    # shellcheck disable=SC2086
    "${OPTIMISER[@]}" ld --frequency "$OUT/pilot/frequency.csv.gz" ${ld_region:+--region $ld_region} \
        --mask-bed "$TOTAL_MASK_BED" --min-count "$MIN_COUNT" --min-depth "$MIN_DEPTH" --max-depth "$MAX_DEPTH" \
        --max-dist "$LD_MAX_DIST" --out "$P"
    "${OPTIMISER[@]}" windows --table "$OUT/pilot/diversity.csv" --target-snps "$TARGET_SNPS" \
        --mask-bed "$TOTAL_MASK_BED" --ld "$P.ld.params" --out "$P"
}

# grid_run SPEC: one grid run (depth masks + grenedalf). A failure is recorded, not fatal.
grid_run() {
    local r rmc rmin rmax rmode rbase rmethod rsmooth rsetting g="$OUT/grid"
    read -r r rmc rmin rmax rmode rbase rmethod rsmooth rsetting <<<"$1"
    log "grid run $r"
    mkdir -p "$g/$r"
    depthmask "$g/$r/mask" "$rmin" "$rmax" "$rmode" "$rbase" "$rmethod" "$rsmooth" > "$g/$r/depthmask.txt"
    # shellcheck source=/dev/null
    if ! ( source "$g/$r/mask.depthmask.params"
           run_grenedalf "$g/$r" "$TOTAL_MASK_BED" "$SAMPLE_MASK_LIST" "$rmc" "$MIN_DEPTH" "$MAX_DEPTH" \
               "$WINDOW" "$STRIDE" ); then
        local why
        why=$(grep -h -m1 -i -E "error|what\(\)" "$g/$r"/*.log 2> /dev/null | head -1 | tr '\t' ' ')
        log "grid run $r FAILED (left out): ${why:-see $g/$r/*.log}"
        printf '%s\t%s\n' "$r" "${why:-see $g/$r/*.log}" >> "$g/failed_runs.tsv"
        return 0
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$r" "$rmc" "$rmin" "$rmax" "$rmode" "$rbase" "$rmethod" \
        "$rsmooth" "$rsetting" >> "$g/runs.tsv"
}

grid_assess() {
    local g="$OUT/grid" a=() r
    while IFS=$'\t' read -r r _; do
        [[ $r == run ]] && continue
        a+=(--run "$r" "$g/$r/diversity.csv" "$g/$r/fst.csv")
        # the run's own masks, so each pool's callable fraction is its own
        # shellcheck disable=SC2046 source=/dev/null
        a+=(--masks "$r" $(source "$g/$r/mask.depthmask.params"; echo "$TOTAL_MASK_BED ${SAMPLE_MASK_LIST:--}"))
    done < "$g/runs.tsv"
    a+=(--fai "$FAI")
    [[ ${#a[@]} -gt 0 ]] || { echo "every grid run failed: see $g/failed_runs.tsv" >&2; exit 1; }
    for n in "${NAMES[@]}"; do a+=(--depth "$n" "$OUT/depth/$n.mq$MAPQ.regions.bed.gz"); done
    "${OPTIMISER[@]}" assess "${a[@]}" --reference default --check-run no_accessibility_mask \
        --judge "diversity$([[ $JUDGE_FST == 1 ]] && echo ,fst)" \
        --min-snps "$MIN_SNPS" --tolerance "$TOLERANCE" --out "$P"
}

step_grid() {
    check_grenedalf
    load_params
    local g="$OUT/grid" runs=() mc=$MIN_COUNT spec m=$MASK_BED
    # Gaps and excluded chromosomes only: shows what the accessibility mask is doing
    awk '$4 ~ /excluded|gap/' "$P.mask_reasons.bed" | cut -f1-3 > "$g/minimal_mask.bed"
    # The default run was called "recommended" before; keep its results under the new name
    if [[ -d "$g/recommended" && ! -e "$g/default" ]]; then
        mv "$g/recommended" "$g/default"
        if [[ -f "$g/default/.signature" ]]; then
            sed "s#$g/recommended#$g/default#g" "$g/default/.signature" > "$g/default/.signature.tmp"
            mv "$g/default/.signature.tmp" "$g/default/.signature"
        fi
    fi

    # One setting changed at a time from the default settings.
    # Each run: name, min count, lower fold, upper fold, mask mode, accessibility mask, bound method,
    # smoothing (bp, 0 = per base), setting
    runs+=("default $mc $MIN_FOLD $MAX_FOLD shared $m fold 0 baseline")
    # the error-model count is a floor: the grid cannot see sequencing errors (their false SNPs do
    # not follow depth), so it would always favour a lower count; only a higher one is tried
    runs+=("min_count_$((mc + 1)) $((mc + 1)) $MIN_FOLD $MAX_FOLD shared $m fold 0 count")
    for f in ${GRID_MIN_FOLDS//,/ }; do runs+=("min_fold_$f $mc $f $MAX_FOLD shared $m fold 0 lower"); done
    for f in ${GRID_MAX_FOLDS//,/ }; do runs+=("max_fold_$f $mc $MIN_FOLD $f shared $m fold 0 upper"); done
    # bounds from each pool's fitted coverage distribution instead of fixed folds
    runs+=("fitted_bounds $mc $MIN_FOLD $MAX_FOLD shared $m fitted 0 method")
    runs+=("per_sample_masks $mc $MIN_FOLD $MAX_FOLD per-sample $m fold 0 mode")
    runs+=("fitted_bounds_per_sample $mc $MIN_FOLD $MAX_FOLD per-sample $m fitted 0 method+mode")
    # lower bound relative to the other pools: a pool is masked where it is low against the
    # rest, not where every pool is low (shared low depth: divergent, often diverse regions)
    runs+=("relative_bounds $mc $MIN_FOLD $MAX_FOLD shared $m relative 0 method")
    runs+=("relative_bounds_per_sample $mc $MIN_FOLD $MAX_FOLD per-sample $m relative 0 method+mode")
    # depth judged on blocks, so single bases near a bound do not drop sites
    if [[ ${GRID_SMOOTH:-0} -gt 0 ]]; then
        runs+=("smoothed_masks $mc $MIN_FOLD $MAX_FOLD shared $m fold $GRID_SMOOTH smooth")
    fi
    # a check, never recommended: what the accessibility mask does
    runs+=("no_accessibility_mask $mc $MIN_FOLD $MAX_FOLD shared $g/minimal_mask.bed fold 0 check")

    rm -f "$g/failed_runs.tsv"
    printf 'run\tmc\tmin_fold\tmax_fold\tmode\tbase\tmethod\tsmooth\tsetting\n' > "$g/runs.tsv"
    for spec in "${runs[@]}"; do grid_run "$spec"; done
    grid_assess

    # For each judged target (diversity; FST too with JUDGE_FST=1): the best accepted choice of
    # each setting together, judged by the same rules. Skipped if it is the same as an existing run.
    local combo target added=0
    local targets=(diversity)
    [[ $JUDGE_FST == 1 ]] && targets+=(fst)
    for target in "${targets[@]}"; do
        combo=$("${OPTIMISER[@]}" combine --runs "$g/runs.tsv" --assess "$P.assess_runs.tsv" --target "$target")
        if [[ -n "$combo" ]]; then
            grid_run "$combo combination"
            added=1
        fi
    done
    if [[ $added == 1 ]]; then grid_assess; fi
}

# run_settings RUN: the grid run's total mask, sample masks (- for none), min count, min and max depth
run_settings() {
    local mc
    mc=$(awk -F'\t' -v r="$1" '$1 == r {print $2}' "$OUT/grid/runs.tsv" 2> /dev/null)
    # shellcheck source=/dev/null
    ( source "$OUT/grid/$1/mask.depthmask.params"
      echo "$TOTAL_MASK_BED ${SAMPLE_MASK_LIST:--} ${mc:-$MIN_COUNT} $MIN_DEPTH $MAX_DEPTH" )
}

step_params() {
    load_params
    local fst_run=${RECOMMENDED_RUN_FST:-${RECOMMENDED_RUN:-default}}
    local div_run=${RECOMMENDED_RUN_DIVERSITY:-$fst_run}
    local dt ds dmc dmin dmax ft fs fmc fmin fmax
    read -r dt ds dmc dmin dmax <<<"$(run_settings "$div_run")"
    read -r ft fs fmc fmin fmax <<<"$(run_settings "$fst_run")"
    [[ $ds == - ]] && ds=""
    [[ $fs == - ]] && fs=""
    cat > "$OUT/params.sh" <<EOF
# grenedalf settings chosen by grenedalf_optimiser ($(date '+%F'))
# Technical criteria only; see $P.assess_runs.tsv and the other $P.* tables.
# Diversity (theta per pool) and FST (per pair of pools) are judged separately and may differ.
# diversity: grid run $div_run
DIVERSITY_TOTAL_MASK_BED=$dt
DIVERSITY_SAMPLE_MASK_LIST=$ds
DIVERSITY_MIN_COUNT=$dmc
DIVERSITY_MIN_DEPTH=$dmin
DIVERSITY_MAX_DEPTH=$dmax
# fst: grid run $fst_run
FST_TOTAL_MASK_BED=$ft
FST_SAMPLE_MASK_LIST=$fs
FST_MIN_COUNT=$fmc
FST_MIN_DEPTH=$fmin
FST_MAX_DEPTH=$fmax
POOL_SIZES=$POOL_SIZE_ARG
X_SEPARATE=${X_SEPARATE:-0}
X_POOL_SIZES=${X_POOL_SIZES:-}
MITO_SEPARATE=${MITO_SEPARATE:-0}
MAPQ=$MAPQ
BASEQ=$BASEQ
WINDOW=$WINDOW
STRIDE=$STRIDE
MIN_SNPS=$MIN_SNPS
# Ready-to-run commands, one run per chromosome class: $OUT/grenedalf_commands.sh
# grenedalf diversity ... --filter-mask-total-bed \$DIVERSITY_TOTAL_MASK_BED \\
#     \${DIVERSITY_SAMPLE_MASK_LIST:+--filter-mask-samples-bed-list \$DIVERSITY_SAMPLE_MASK_LIST} \\
#     --filter-sample-min-count \$DIVERSITY_MIN_COUNT \\
#     --filter-sample-min-read-depth \$DIVERSITY_MIN_DEPTH --filter-sample-max-read-depth \$DIVERSITY_MAX_DEPTH \\
#     --sam-min-map-qual \$MAPQ --sam-min-base-qual \$BASEQ \\
#     --window-interval-width \$WINDOW --window-interval-stride \$STRIDE --window-average-policy valid-loci
# grenedalf fst: the same with the FST_* values.
# Drop windows with fewer than \$MIN_SNPS passed SNPs (total.passed) before interpreting them.
EOF
    log "wrote $OUT/params.sh"
    cat "$OUT/params.sh"
    "${OPTIMISER[@]}" commands --prefix "$P" --out-dir "$OUT" --fai "$FAI" --bam "${BAMS[@]}" --x-chroms "$SEX_CHROMS" \
        --settings diversity "$dt" "${ds:--}" "$dmc" "$dmin" "$dmax" \
        --settings fst "$ft" "${fs:--}" "$fmc" "$fmin" "$fmax" \
        --pool-size-arg "$POOL_SIZE_ARG" --window "$WINDOW" --stride "$STRIDE" \
        --min-snps "$MIN_SNPS" --map-qual "$MAPQ" --base-qual "$BASEQ" --fst-method "$FST_METHOD" --threads "$THREADS"
}

step_run() {
    log "== check"
    step_check
    local self config scheduler=$SCHEDULER
    self="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/$(basename "${BASH_SOURCE[0]}")"
    config="$(cd "$(dirname "$CONFIG")" && pwd)/$(basename "$CONFIG")"
    if [[ $scheduler == auto ]]; then
        scheduler=local
        command -v bsub > /dev/null && scheduler=lsf
    fi
    if [[ $scheduler == lsf ]]; then
        mkdir -p "$OUT/logs"
        bsub -q "$LSF_QUEUE" -n "$THREADS" -R "span[hosts=1] select[mem>$LSF_MEM] rusage[mem=$LSF_MEM]" -M "$LSF_MEM" \
            -J grenedalf_optimiser -o "$OUT/logs/grenedalf_optimiser.%J.o" -e "$OUT/logs/grenedalf_optimiser.%J.e" \
            "$self" "$config" all
        log "submitted to LSF queue $LSF_QUEUE; logs in $OUT/logs; report will be $OUT/optimiser_report.html"
    else
        log "running here (no bsub, or SCHEDULER=local)"
        "$self" "$config" all
    fi
}

step_report() {
    "${OPTIMISER[@]}" report --prefix "$P" --out-dir "$OUT" --out "$OUT/optimiser_report.html" \
        ${REPORT_TITLE:+--title "$REPORT_TITLE"}
}

case "$STEP" in
    run|check|mask|profile|thresholds|chromclass|variance|quantize|depthmask|pilot|grid|params|report) "step_$STEP" ;;
    all) for s in mask profile thresholds chromclass variance quantize depthmask pilot grid params report; do log "== $s"; "step_$s"; done ;;
    *) echo "unknown step: $STEP" >&2; exit 1 ;;
esac
