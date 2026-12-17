#!/usr/bin/env bash
# Reproduce PPC Figure d from paired FASTQ files.
# Requires Bowtie2, SAMtools, Trim Galore, Cutadapt, FastQC, deepTools and flock.
# Helpers require Python 3 only.
# Run: HG=/path/to/hg19 RAW_DIR=/path/to/fastqs bash run.sh [run|check]
# Use FASTA=/path/to/hg19.fa instead of HG to build an index.
set -Eeuo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
HELPERS="$ROOT/utils/helpers.py"
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=${PY:-python3}
OUT=${OUT:-"$HERE/output"}
SAMPLES=${SAMPLES:-"$ROOT/data/metadata/samples.tsv"}
RAW_DIR=${RAW_DIR-"$ROOT/rawdata"}
THREADS=${THREADS:-4}
SCOPE=${SCOPE:-region}
# Scaling method adapted from doi:10.1038/s41467-018-04127-6.
SCALE_FACTOR=${SCALE_FACTOR:-0.42}
FASTA=${FASTA:-}
HG=${HG:-"$OUT/reference/hg19"}
NAMES=${NAMES:-auto}
export SAMTOOLS=${SAMTOOLS:-samtools} BAMCOVERAGE=${BAMCOVERAGE:-bamCoverage}
export BOWTIE2=${BOWTIE2:-bowtie2} BOWTIE2_BUILD=${BOWTIE2_BUILD:-bowtie2-build}
export TRIM_GALORE=${TRIM_GALORE:-trim_galore} CUTADAPT=${CUTADAPT:-cutadapt} FASTQC=${FASTQC:-fastqc}
if [[ "${1:-}" == -h || "${1:-}" == --help ]]; then
    echo 'Usage: bash run.sh [run|check]'
    echo 'Configure HG (index prefix) or FASTA; RAW_DIR, SAMPLES, OUT, THREADS, SCOPE, SCALE_FACTOR, NAMES=auto|keep and tool paths.'
    exit 0
fi
action=${1:-run}
[[ $action == run || $action == check ]] && (( $# <= 1 )) || { echo 'Usage: bash run.sh [run|check]' >&2; exit 2; }
[[ $THREADS =~ ^[1-9][0-9]*$ && ( $SCOPE == region || $SCOPE == genome ) && ( $NAMES == auto || $NAMES == keep ) ]] || { echo 'Invalid THREADS, SCOPE or NAMES' >&2; exit 2; }
for tool in "$PY" "$SAMTOOLS" "$BAMCOVERAGE" "$BOWTIE2" "$TRIM_GALORE" "$CUTADAPT" "$FASTQC" flock; do command -v "$tool" >/dev/null; done
[[ -z $FASTA ]] || command -v "$BOWTIE2_BUILD" >/dev/null
args=(--samples "$SAMPLES" --out "$OUT" --threads "$THREADS" --scope "$SCOPE" --scale-factor "$SCALE_FACTOR" --hg "$HG" --fasta "$FASTA" --raw-dir "$RAW_DIR" --names "$NAMES")
if [[ $action == check ]]; then exec "$PY" "$HELPERS" check "${args[@]}"; fi
mkdir -p "$OUT"/{bam,bw,tmp,logs,state,results,clean,reference}
exec 9>"$OUT/state/lock"
flock -n 9 || { echo "Output directory is locked: $OUT" >&2; exit 1; }
# Check configuration before resuming.
"$PY" "$HELPERS" prepare "${args[@]}"
exec > >(tee -a "$OUT/logs/pipeline.log") 2>&1
echo "$$" > "$OUT/state/pipeline.pid"
echo RUNNING > "$OUT/state/status.txt"
trap 'printf "FAILED\n" > "$OUT/state/status.txt"' ERR
trap 'printf "FAILED\n" > "$OUT/state/status.txt"; exit 130' INT
trap 'printf "FAILED\n" > "$OUT/state/status.txt"; exit 143' TERM
# Log executed commands.
exec 8>&1
BASH_XTRACEFD=8
set -x
needs_step() {
    local label=$1; shift
    if [[ -f "$OUT/state/$label.done" ]]; then
        local file
        for file in "$@"; do [[ -s $file ]] || return 0; done
        return 1
    fi
    return 0
}
# Build an index if FASTA is supplied.
if [[ -n $FASTA ]]; then
    if [[ ! -f "$OUT/state/reference.done" ]]; then
        mkdir -p "$(dirname "$HG")"
        for ext in bt2 bt2l; do
            for suffix in 1 2 3 4 rev.1 rev.2; do
                [[ ! -e "$HG.$suffix.$ext" ]] || { echo 'HG already exists; use a new HG prefix.' >&2; exit 1; }
            done
        done
        "$BOWTIE2_BUILD" --threads "$THREADS" "$FASTA" "$HG.part" > "$OUT/logs/reference.log" 2>&1
        for file in "$HG.part".*.bt2*; do mv -- "$file" "$HG.${file#"$HG.part."}"; done
        touch "$OUT/state/reference.done"
    fi
fi
index_ok=false
for ext in bt2 bt2l; do
    complete=true
    for suffix in 1 2 3 4 rev.1 rev.2; do [[ -s "$HG.$suffix.$ext" ]] || complete=false; done
    if $complete; then index_ok=true; break; fi
done
$index_ok || { echo 'Incomplete Bowtie2 index; supply a complete HG prefix or a new OUT/HG with FASTA.' >&2; exit 1; }
# Trim, align, filter and deduplicate each library.
while IFS=$'\t' read -r sample r1 r2; do
    stage=raw
    clean="$OUT/clean/$sample"
    mkdir -p "$clean"
    fq1="$clean/${sample}_R1_val_1.fq.gz"
    fq2="$clean/${sample}_R2_val_2.fq.gz"
    if needs_step "$sample.trim" "$fq1" "$fq2"; then
        echo "$sample.trim" > "$OUT/state/status.txt"
        ln -sfn -- "$r1" "$clean/${sample}_R1.fastq.gz"
        ln -sfn -- "$r2" "$clean/${sample}_R2.fastq.gz"
        "$TRIM_GALORE" --path_to_cutadapt "$CUTADAPT" \
            --output_dir "$clean" --gzip --phred33 --cores 2 --length 20 --stringency 5 \
            --quality 20 --max_n 10 --clip_R1 12 --clip_R2 12 --paired \
            "$clean/${sample}_R1.fastq.gz" "$clean/${sample}_R2.fastq.gz" > "$OUT/logs/$sample.trim.log" 2>&1
        "$FASTQC" --outdir "$clean" "$fq1" "$fq2" > "$OUT/logs/$sample.fastqc.log" 2>&1
        touch "$OUT/state/$sample.trim.done"
    fi
    read1="$clean/$sample.names.R1.fq.gz"; read2="$clean/$sample.names.R2.fq.gz"
    if needs_step "$sample.names" "$read1" "$read2"; then
        "$PY" "$HELPERS" names "$fq1" "$fq2" "$read1" "$read2" "$NAMES" > "$OUT/logs/$sample.names.log" 2>&1
        touch "$OUT/state/$sample.names.done"
    fi
    bam="$OUT/bam/$sample.highQuality.sorted.bam"
    if needs_step "$sample.align" "$bam" "$bam.bai"; then
        echo "$sample.align" > "$OUT/state/status.txt"
        # Bowtie2 defaults; MAPQ >= 20.
        "$BOWTIE2" -p "$THREADS" -x "$HG" --rg-id "$sample" --rg "SM:$sample" \
            -1 "$read1" -2 "$read2" 2> "$OUT/logs/$sample.bowtie2.log" |
            "$SAMTOOLS" view -bh -q 20 - 2> "$OUT/logs/$sample.q20.log" |
            "$SAMTOOLS" sort -@ "$THREADS" -m 1G -o "$bam.part" - 2> "$OUT/logs/$sample.align_sort.log"
        "$SAMTOOLS" quickcheck "$bam.part"
        mv -- "$bam.part" "$bam"
        "$SAMTOOLS" index -@ "$THREADS" "$bam"
        touch "$OUT/state/$sample.align.done"
    fi
    dest="$OUT/bam/$sample.dedup.bam"
    if needs_step "$sample.dedup" "$dest" "$dest.bai" "$OUT/results/$sample.dedup.json"; then
        echo "$sample.dedup" > "$OUT/state/status.txt"
        name="$OUT/tmp/$sample.name.bam"
        fix="$OUT/tmp/$sample.fix.bam"
        coord="$OUT/tmp/$sample.coord.bam"
        "$SAMTOOLS" sort -n -@ "$THREADS" -m 1G -o "$name" "$bam" > "$OUT/logs/$sample.namesort.log" 2>&1
        "$SAMTOOLS" fixmate -m -@ "$THREADS" "$name" "$fix" > "$OUT/logs/$sample.fixmate.log" 2>&1
        rm -- "$name"
        "$SAMTOOLS" sort -@ "$THREADS" -m 1G -o "$coord" "$fix" > "$OUT/logs/$sample.coordsort.log" 2>&1
        rm -- "$fix"
        "$SAMTOOLS" markdup -r -s -@ "$THREADS" "$coord" "$dest.part" > "$OUT/logs/$sample.markdup.log" 2>&1
        rm -- "$coord"
        "$SAMTOOLS" quickcheck "$dest.part" > "$OUT/logs/$sample.quickcheck.log" 2>&1
        mv -- "$dest.part" "$dest"
        "$SAMTOOLS" index -@ "$THREADS" "$dest" > "$OUT/logs/$sample.index.log" 2>&1
        before=$("$SAMTOOLS" view -c "$bam")
        after=$("$SAMTOOLS" view -c "$dest")
        duplicates=$("$SAMTOOLS" view -c -f 1024 "$dest")
        ((after > 0 && after <= before && duplicates == 0))
        printf '{"input_stage":"%s","before_records":%s,"after_records":%s,"remaining_duplicate_flags":%s}\n' \
            "$stage" "$before" "$after" "$duplicates" > "$OUT/results/$sample.dedup.json"
        touch "$OUT/state/$sample.dedup.done"
    fi
done < "$OUT/results/samples.resolved.tsv"
# Merge replicates without further deduplication.
for group in EV OE; do
    dest="$OUT/bam/$group.merged.dedup.bam"
    if needs_step "$group.merge" "$dest" "$dest.bai"; then
        echo "$group.merge" > "$OUT/state/status.txt"
        "$SAMTOOLS" merge -f -@ "$THREADS" "$dest.part" "$OUT/bam/${group}1.dedup.bam" "$OUT/bam/${group}2.dedup.bam" > "$OUT/logs/$group.merge.log" 2>&1
        "$SAMTOOLS" quickcheck "$dest.part" > "$OUT/logs/$group.quickcheck.log" 2>&1
        mv -- "$dest.part" "$dest"
        "$SAMTOOLS" index -@ "$THREADS" "$dest" > "$OUT/logs/$group.index.log" 2>&1
        touch "$OUT/state/$group.merge.done"
    fi
done
# Generate and scale 50-bp coverage.
for sample in EV1 EV2 OE1 OE2 EV OE; do
    bam="$OUT/bam/$sample.dedup.bam"
    [[ $sample == EV || $sample == OE ]] && bam="$OUT/bam/$sample.merged.dedup.bam"
    case "$sample" in
        EV1|EV2) track="PPC_H3WT_H3K27me3_rep${sample#EV}" ;;
        OE1|OE2) track="PPC_H3K27MOE_H3K27me3_rep${sample#OE}" ;;
        EV) track=PPC_H3WT_H3K27me3_merged ;;
        OE) track=PPC_H3K27MOE_H3K27me3_merged ;;
    esac
    dest="$OUT/bw/$track.bw"
    if needs_step "$sample.coverage" "$dest"; then
        echo "$sample.coverage" > "$OUT/state/status.txt"
        # Original pooled WT (EV) and OE depths are similar: 58.73M vs 55.81M deduplicated mapped records (~5% difference).
        # No depth normalization; counts in results/*.dedup.json.
        scale=1
        [[ $sample == OE* ]] && scale=$SCALE_FACTOR
        coverage_args=(--bam "$bam" -o "$dest.part" --binSize 50 --normalizeUsing None --scaleFactor "$scale" -p "$THREADS")
        [[ $SCOPE == region ]] && coverage_args+=(--region chr7:26974550:28983350)
        "$BAMCOVERAGE" "${coverage_args[@]}" > "$OUT/logs/$sample.coverage.log" 2>&1
        mv -- "$dest.part" "$dest"
        touch "$OUT/state/$sample.coverage.done"
    fi

done
printf 'COMPLETE\n' > "$OUT/state/status.txt"
printf 'Done: %s (bw/ and results/)\n' "$OUT"
