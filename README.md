# tapes_ai

Development fork and reimplementation of TAPES for VEP-based variant prioritisation, with a focus on whole-genome sequencing inputs and maintainable ACMG-style scoring.

This repository started from [TAPES](https://github.com/a-xavier/tapes), the "Tool for Assessment and Prioritisation in Exome Studies" by Xavier et al. The goal is to build from that foundation and reimplement most components for robust pathogenicity-prioritisation workflows, including WGS-scale variant files and annotation resources that can be updated over time.

The original TAPES paper should still be cited when work in this repository derives from TAPES methods or code:

Xavier A, Scott RJ, Talseth-Palmer BA. TAPES: A tool for assessment and prioritisation in exome studies. PLOS Computational Biology 15(10): e1007453. https://doi.org/10.1371/journal.pcbi.1007453

## Project Status

This is an active development branch, not a stable release.

The codebase is being moved from the original monolithic TAPES implementation toward a clearer VEP-first architecture. ANNOVAR support has been stripped out deliberately so the tool can rely on a single VEP annotation entry point, making the workflow more specific, easier to maintain, and more reliable. The refactor keeps the useful prioritisation logic from the predecessor while making the implementation easier to test, extend, and connect to updated annotation databases:

- `tapes.py` remains the command-line entry point.
- `src/vep_process.py` handles VEP-oriented processing and compatibility exports.
- `src/acmg_scoring.py` contains ACMG criteria scoring logic.
- `src/acmg_shared.py` contains shared ACMG utilities.
- `src/io_utils.py`, `src/reports.py`, and `src/cli_text.py` contain IO, reporting, and CLI text helpers.

The current development target is reliable scoring of VEP-annotated VCF/TSV/CSV inputs, with particular attention to ACMG-style contribution columns and pathogenicity prediction outputs.

## Current Scope

Supported or actively maintained:

- Sorting and prioritising VEP-annotated variant files.
- ACMG/AMP-inspired criteria assignment.
- VEP/dbNSFP/ClinVar-style annotation columns.
- WGS-compatible workflows using VEP-annotated inputs.
- Trio-aware processing when pedigree data are supplied.
- TSV/CSV output for downstream inspection.
- Development test data under `test/` and `toy_dataset/`.

Legacy or transitional:

- ANNOVAR-based processing from upstream TAPES is no longer part of the active workflow.
- Some reports and optional pathways may still need verification after the refactor.
- The CLI name is still `tapes.py` while the implementation is being rebuilt.

## Scoring Updates

The scoring logic is being updated to better match current annotation resources while remaining database-agnostic where possible:

- ClinVar-derived evidence has been revised for criteria such as `PS3`, `PP5`, `BS3`, and `BP6`.
- Pathogenicity prediction evidence has been revised for criteria such as `PP3`, `BP4`, and `BP7`.
- Population database evidence has been revised for criteria such as `PS4`, `PM2`, `BS1`, and `BA1`.

These updates are part of the broader refactor from the original exome-oriented TAPES implementation toward a cleaner, WGS-compatible codebase that can be maintained as external databases and annotation conventions change.

## Installation

Recommended: use a Python 3.9 environment.

With conda:

```bash
conda env create -f environment.yml
conda activate tapes
```

With pip:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Required Python packages are listed in `requirements.txt`. The VCF parser dependency is `vcf-parser==1.6`.

## Basic Usage

Prioritise a VEP-annotated VCF and write a TSV:

```bash
python3 tapes.py sort \
  -i /path/to/input.vep.ann.vcf.gz \
  -o /path/to/output.tsv \
  --tab
```

Use a specific genome assembly:

```bash
python3 tapes.py sort \
  -i /path/to/input.vep.ann.vcf.gz \
  -o /path/to/output.tsv \
  --tab \
  --assembly hg38
```

Use trio metadata:

```bash
python3 tapes.py sort \
  -i /path/to/input.vep.ann.vcf.gz \
  -o /path/to/output.tsv \
  --tab \
  --trio /path/to/trio.txt
```

The ACMG database path defaults to `./acmg_db`. It can be overridden with:

```bash
python3 tapes.py sort \
  -i /path/to/input.vep.ann.vcf.gz \
  -o /path/to/output.tsv \
  --tab \
  --acmg_db /path/to/acmg_db
```

## Maintenance Direction

The guiding principle is to keep TAPES' useful clinical-variant prioritisation ideas while making the implementation easier to test, reason about, and extend. Compared with the predecessor, this fork is centered on code optimisation, clearer module boundaries, WGS-ready inputs, and scoring logic that can evolve with updated ClinVar, pathogenicity prediction, and population-frequency databases.
