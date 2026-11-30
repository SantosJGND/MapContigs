# 🧬 MapContigs — Reference Comparison Toolkit

[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE) ![Python >=3.10](https://img.shields.io/badge/python-%3E%3D3.10-blue.svg) ![Aligner: minimap2](https://img.shields.io/badge/aligner-minimap2-orange.svg) ![Plots: Plotly](https://img.shields.io/badge/plots-Plotly-darkcyan.svg)

Rank assembly contigs against many reference genomes, identify the closest candidates, and generate interactive Plotly dashboards. A single-reference mapping workflow is also available for detailed coverage and region analysis.

**Compare-reference dashboard — example overview**

![Compare-reference dashboard showing the first four comparison plots](images/dashboard_top.png)

The example shows summary cards and the first four comparison panels: top-reference ranking, mapped breadth versus identity, weighted score components, and per-contig best hits by reference.

## Installation

```bash
pip install -r requirements.txt
```

Requires: minimap2 (must be in PATH). Generated HTML files load Plotly from a CDN.

## Compare references

`compare_references.py` is the recommended entry point for identifying likely source references:

```bash
python compare_references.py contigs.fa.gz \
  --ref-dir genomes \
  --manifest manifest.tsv \
  --out comparison_run \
  --preset asm20 \
  --threads 4
```

### Options

- `contigs` - Input contigs FASTA (plain or `.gz`)
- `--ref-dir` - Directory of `*_genomic.fna.gz` reference FASTAs
- `--manifest` - NCBI-style TSV keyed by `assembly_accession`; adds organism and assembly metadata
- `--out` - Output directory
- `--preset` - minimap2 preset (default: asm20)
- `--threads` - minimap2 threads (default: 4)
- `--max-refs` - Process only the first N references
- `--weights` - Six comma-separated weights: `query_cov,identity,contig,order,breadth,secondary` (default: `0.35,0.25,0.15,0.15,0.10,0.10`)

References listed in `<ref-dir>/failed.tsv` are skipped. Temporary SAM and region files are deleted after each reference; only the summary outputs are kept.

### Ranking

References are ranked hierarchically by `mapped_query_bp`, `mapped_contigs`, `identity`, `order_concordant_fraction`, lower `secondary_hit_rate`, then `ref_breadth`. A composite rank is also reported.

With default weights, the composite score is:

```text
0.35*mapped_query_fraction + 0.25*identity + 0.15*mapped_contig_fraction
+ 0.15*order_concordant_fraction + 0.10*ref_breadth - 0.10*secondary_hit_rate
```

### Output files

All paths below are inside the output directory.

- `reference_metrics.tsv` - per-reference metrics
- `closest_references.tsv` - ranked references with hierarchical and composite ranks
- `contig_best_hits.tsv` - best and runner-up reference per contig, with ambiguity flags
- `run_config.json` - preset, weights, ranking formula, and run metadata
- `comparison_dashboard.html` - interactive comparison dashboard, generated automatically

### Regenerate the dashboard

`compare_references.py` writes `comparison_dashboard.html` automatically. To rebuild it from existing outputs:

```bash
python visualize_comparison.py comparison_run
```

Use `--out path/to/dashboard.html` to write the dashboard elsewhere.

## Map to a single reference

Use `map_contigs.py` for detailed mapping and region analysis against one reference genome:

```bash
python map_contigs.py contigs.fa reference.fa -o my_output
```

### Options

- `contigs` - Input contigs FASTA (plain or `.gz`)
- `reference` - Reference genome FASTA (plain with `.fai`, or bgzip-compressed `.gz`)
- `-o, --output-dir` - Output directory (default: `output`); all files are written here
- `--preset` - minimap2 preset (default: asm5)

### Reference formats

- Plain FASTA references require a `.fai` index.
- BGZF-compressed FASTA references (`.gz`) are supported; `.fai` and `.gzi` indexes are created automatically when missing.

### Output files

All paths below are inside the output directory.

- `alignments.sam` - minimap2 alignments
- `mapped.fa` - contigs with at least one mapped record (headers include ref location)
- `summary.tsv` - one row per input contig with first mapped-hit status
- `visualization.html` - interactive dashboard with summary statistics, coverage/alignment/region plots, and per-contig metrics
- `mapped_regions.tsv` - one row per primary or supplementary mapped region
- `region_segments.tsv` - per contig/reference-segment region metrics
- `region_summary.tsv` - per mapped-contig rollup with reference-segment registry

### Region analysis

Secondary alignments are not treated as mapped regions. They are counted per contig and reference segment as `secondary_hit_count`, which helps flag repetitive or conserved hits.

For reverse-strand regions, reference coordinates are normalized before ordering and gap calculations. The main metrics are:

- `q_span`, `q_span_fraction` - first-to-last aligned span on the contig
- `q_gap_bp`, `q_gap_max` - total and largest internal query gaps between regions
- `r_span`, `r_gap_bp` - equivalent reference-segment span and internal gaps
- `order_concordant_fraction` - fraction of adjacent regions that stay in order on both sides
- `ref_ids`, `ref_segment_count`, `multi_segment` - reference-segment registry per contig

## Presets

- `asm5` - Assemblies with <5% divergence (default for `map_contigs.py`)
- `asm10` - Assemblies with ~10% divergence
- `asm20` - Assemblies with ~20% divergence (default for `compare_references.py`)
- `sr` - Short reads

## License

Released under the MIT License. See `LICENSE`.
