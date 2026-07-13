# phylo_marker_asm

`phylo_marker_asm.py` is a compact phylomarker assembly pipeline for paired-end reads.
It runs Q20 read filtering and merging with `fastp`, assigns reads to marker references with `minimap2`, builds per-marker overlaps, filters overlaps by identity and length, and assembles with `miniasm`.

## Install

Clone the repository:

```bash
git clone https://github.com/ypchan/phylo_marker_asm.git
cd phylo_marker_asm
```

Install Python dependencies:

```bash
python3 -m pip install rich rich-argparse
```

Install external bioinformatics tools. With conda or mamba:

```bash
mamba install -c conda-forge -c bioconda fastp minimap2 miniasm
```

The script requires:

- Python >= 3.10
- `rich`
- `rich-argparse`
- `fastp`
- `minimap2` or compatible `minimap`
- `miniasm`

Make the script executable if needed:

```bash
chmod +x phylo_marker_asm.py
```

## Usage

```bash
./phylo_marker_asm.py \
  -1 sample_R1.fq.gz \
  -2 sample_R2.fq.gz \
  -r markers.fa \
  -o asm_out \
  -p sample \
  -t 32
```

Input details:

```bash
./phylo_marker_asm.py --help_input
```

Default parameter details:

```bash
./phylo_marker_asm.py --help_default
```

Full command-line help:

```bash
./phylo_marker_asm.py --help
```

## Main Outputs

For prefix `sample`, the output directory contains:

- `sample.contigs.fasta`: assembled contigs from all markers.
- `sample.summary.tsv`: per-marker read, overlap, contig, and graph summary.
- `sample.marker_read_counts.tsv`: assigned and binned read counts per marker.
- `sample.multipath.graphs.gfa`: assembly graphs for markers with multipath structures, written only when present.
- `sample.multipath.graphs.dot`: DOT graph for multipath markers, written only when present.
- `sample.log`: timestamped run log.
- `sample.state.jsonl`: checkpoint state for resume.

Intermediate per-marker reads, overlap files, GFA files, and checkpoint markers are kept in `_work/`.

## Resume

By default, completed steps are skipped when output files, `_work/*.ok`, and the state log match the current input and parameter hash.
Use `--force` to rerun all steps:

```bash
./phylo_marker_asm.py -1 sample_R1.fq.gz -2 sample_R2.fq.gz -r markers.fa -o asm_out -p sample --force
```

## Overlap Filtering

The default assembly overlap filter requires:

- overlap identity: `1.0`, meaning exact `matches == block_length`
- overlap length: `>= 200 bp`

These can be adjusted with:

```bash
--overlap-identity 1.0 --overlap-length 200
```
