# H3K27me3 CUT&Tag workflows

## Environment and software

Use Bash with Python 3 and `flock`. Install the command-line tools on your `PATH` and install pyBigWig in the Python environment used for knockdown analysis.

| Workflow | Tools | Versions reported in the study |
| --- | --- | --- |
| Both | Bowtie2, SAMtools | Bowtie2 2.3.3, SAMtools 1.9 |
| PPC_OE | Trim Galore, Cutadapt, FastQC, deepTools (`bamCoverage`) | FastQC 0.11.5, deepTools 3.4.5 |
| H3K27M_KD | BEDTools, pyBigWig | Unspecified |

The scripts do not pin versions. PPC_OE records detected tool versions in `$OUT/results/config.json`.

## Inputs and usage

Run from the repository root. Place paired FASTQ files in `rawdata/` using the `r1` and `r2` filenames in [samples.tsv](../data/metadata/samples.tsv). [helpers.py](../utils/helpers.py) selects four PPC_OE or six H3K27M_KD samples. Set `HG` and `EC` to Bowtie2 index prefixes, without file extensions.

```bash
export PY=python3 RAW_DIR="$PWD/rawdata"
export HG="$PWD/reference/hg19/index/hg19"

# PPC overexpression
bash scripts/PPC_OE/run.sh check && bash scripts/PPC_OE/run.sh run

# H3K27M knockdown
export EC="$PWD/reference/ecoli/index/Ecoli"
export SIZES="$PWD/reference/hg19/hg19.chrom.sizes"
bash scripts/H3K27M_KD/run.sh run
```

Run either workflow independently after setting the shared variables. Each writes to its own `output/` directory beside `run.sh`. Set `OUT` to a fresh directory when changing inputs or parameters.

## Methods and outputs

- [PPC_OE](PPC_OE/run.sh) trims reads, filters alignments at MAPQ ≥ 20, removes duplicates and generates 50 bp coverage tracks in `$OUT/bw/`. The default region is `chr7:26974550:28983350`. For genome-wide coverage, set `export SCOPE=genome` before both PPC commands. The workflow adapts a [published scaling method](https://doi.org/10.1038/s41467-018-04127-6) to account for global differences in H3K27me3 levels between conditions.
- [H3K27M_KD](H3K27M_KD/run.sh) scales fragment coverage by `10,000 / mapped E. coli read pairs` following the [CUT&Tag data processing protocol](https://yezhengstat.github.io/CUTTag_tutorial/index.html). [to_bigwig.py](../utils/to_bigwig.py) converts bedGraph files to BigWigs in `$OUT/processed/bw/`.
