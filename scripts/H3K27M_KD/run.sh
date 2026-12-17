#!/usr/bin/env bash
# Reproduce the spike-in-normalized DIPG17 Figure g branch only.
set -Eeuo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
HELPERS="$ROOT/utils/helpers.py"
# Activate an environment containing bowtie2, samtools, bedtools and Python/pyBigWig.
# Override these paths with environment variables when running elsewhere.
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=${PY:-python}
OUT=${OUT:-"$HERE/output"}
THREADS=${THREADS:-8}
HG=${HG:-"$ROOT/reference/hg19/index/hg19"}
EC=${EC:-"$ROOT/reference/ecoli/index/Ecoli"}
SIZES=${SIZES:-"$ROOT/reference/hg19/hg19.chrom.sizes"}
SAMPLES=${SAMPLES:-"$ROOT/data/metadata/samples.tsv"}
# Locate FASTQ basenames under RAW_DIR (default: rawdata at the repository root).
RAW_DIR=${RAW_DIR:-"$ROOT/rawdata"}
if [[ "${1:-run}" != run || $# -gt 1 ]]; then
    echo 'Usage: bash run.sh [run] (configure PY, HG, EC, SIZES, SAMPLES, RAW_DIR, OUT, THREADS)' >&2
    exit 2
fi
for tool in bowtie2 samtools bedtools flock "$PY"; do command -v "$tool" >/dev/null; done
"$PY" -c 'import pyBigWig'
for file in "$SAMPLES" "$SIZES" "$HELPERS" "$ROOT/utils/to_bigwig.py"; do
    [[ -s "$file" ]] || { echo "Missing or empty file: $file" >&2; exit 1; }
done
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]]
mkdir -p "$OUT"/{processed/bam,processed/bed,processed/bedgraph,processed/bw,results,logs,state,tmp}
exec 9>"$OUT/state/pipeline.lock"
flock -n 9 || { echo 'This workflow is already running.'; exit 1; }
exec > >(tee -a "$OUT/logs/pipeline.log") 2>&1
echo "$$" > "$OUT/state/pipeline.pid"
echo RUNNING > "$OUT/state/pipeline.status"
trap 'echo FAILED > "$OUT/state/pipeline.status"' ERR
# Record executed commands in the pipeline log.
set -x
"$PY" "$HELPERS" kd-samples "$SAMPLES" > "$OUT/results/samples.resolved.tsv.part"
mv "$OUT/results/samples.resolved.tsv.part" "$OUT/results/samples.resolved.tsv"
BT=(--end-to-end --very-sensitive --no-mixed --no-discordant --phred33 -I 10 -X 700)
while IFS=$'\t' read -r sample group replicate gsm run r1 r2; do
    [[ "$sample" == sample ]] && continue
    [[ -f "$OUT/state/$sample.done" ]] && continue
    if [[ -n "$RAW_DIR" ]]; then
        r1="$RAW_DIR/${r1##*/}"
        r2="$RAW_DIR/${r2##*/}"
    fi
    for read_file in "$r1" "$r2"; do
        if [[ ! -s "$read_file" ]]; then
            echo "Missing or empty FASTQ for $sample: $read_file" >&2
            false
        fi
    done
    human="$OUT/processed/bam/$sample.aligned.all.bam"
    spike="$OUT/processed/bam/${sample}_spikeIn.bam"
    bed="$OUT/processed/bed/$sample"
    bg="$OUT/processed/bedgraph/$sample.fragments.normalized.bedgraph"
    # All original reads, no trimming, no downsampling.
    bowtie2 -p "$THREADS" "${BT[@]}" -x "$HG" \
      --rg-id "$run" --rg "SM:$sample" --rg "LB:$sample" --rg PL:ILLUMINA \
      -1 "$r1" -2 "$r2" 2> "$OUT/logs/$sample.hg19.log" |
      samtools view -b -o "$human.part" -
    samtools quickcheck "$human.part"
    mv "$human.part" "$human"
    bowtie2 -p "$THREADS" --no-overlap --no-dovetail "${BT[@]}" -x "$EC" \
      -1 "$r1" -2 "$r2" 2> "$OUT/logs/$sample.spike-in.log" |
      samtools view -b -F 4 -o "$spike.part" -
    samtools quickcheck "$spike.part"
    mv "$spike.part" "$spike"
    records=$(samtools view -c -F 4 "$spike")
    (( records > 0 && records % 2 == 0 ))
    depth=$(( records / 2 ))
    echo "$depth" > "$OUT/results/${sample}_spikeIn.seqDepth"
    scale=$("$PY" -c 'import sys; print(format(10000/int(sys.argv[1]),".12g"))' "$depth")
    # Bowtie2 emits paired records together. Retain duplicates and all MAPQ.
    samtools view -b -F 4 "$human" |
      bedtools bamtobed -bedpe -i stdin > "$bed.bed"
    "$PY" - "$OUT/logs/$sample.hg19.log" "$bed.bed" <<'PY'
import re,sys
expected=sum(map(int,re.findall(r'^\s*(\d+) .*aligned concordantly (?:exactly 1 time|>1 times)',open(sys.argv[1]).read(),re.M)))
actual=sum(1 for _ in open(sys.argv[2]))
assert expected==actual and actual>0,(expected,actual)
PY
    awk '$1==$4 && $6-$2 < 1000 {print $0}' "$bed.bed" > "$bed.clean.bed"
    cut -f 1,2,6 "$bed.clean.bed" |
      sort -T "$OUT/tmp" -k1,1 -k2,2n -k3,3n > "$bed.fragments.bed"
    bedtools genomecov -bg -scale "$scale" -i "$bed.fragments.bed" -g "$SIZES" > "$bg"
    "$PY" "$ROOT/utils/to_bigwig.py" "$SIZES" "$bg" "$OUT/processed/bw/$sample.fragments.normalized.bw"
    touch "$OUT/state/$sample.done"
done < "$OUT/results/samples.resolved.tsv"
for group in WT H3K27MKD1 H3K27MKD2; do
    bg="$OUT/processed/bedgraph/${group}_Merge.fragments.normalized.bedgraph"
    bedtools unionbedg -i \
      "$OUT/processed/bedgraph/${group}_H3K27me3_rep1.fragments.normalized.bedgraph" \
      "$OUT/processed/bedgraph/${group}_H3K27me3_rep2.fragments.normalized.bedgraph" |
      awk 'BEGIN{OFS="\t"} {v=$4+$5;if(v>0)printf "%s\t%d\t%d\t%.12g\n",$1,$2,$3,v}' > "$bg"
    "$PY" "$ROOT/utils/to_bigwig.py" "$SIZES" "$bg" "$OUT/processed/bw/${group}_Merge.fragments.normalized.bw"
done
echo COMPLETE > "$OUT/state/pipeline.status"
echo "Done: $OUT/processed/bw"
