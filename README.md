# BioKit — Lab 1 Foundation

This repository establishes the shared `src/biotoolkit` package and implements Lab 1. Labs 2-7 are placeholders for their owners. The full six-stage pipeline is intentionally not claimed as complete yet.

## Requirements
- Python 3.10+
- No third-party runtime dependencies

## Install
```bash
python -m venv .venv
# Windows: .venv\Scripts\activate
# macOS/Linux: source .venv/bin/activate
python -m pip install -e .
```

## Run tests
```bash
python -m unittest discover -s tests -v
```

## CLI examples
```bash
toolkit complement --sequence ATGCGTTAGC
toolkit reverse-complement --sequence ATGCGTTAGC
toolkit gc --sequence ATGCGTTAGC
toolkit bonds --sequence GATTACA
toolkit find-sites --sequence ATGCGTTAGCGGCCATTGAATTCAAGCTTGGGGCCCGATATATTAGCGCGCGCGAATT --site GAATTC
toolkit fasta --input data/example.fasta --window 20
toolkit gui
```

You can also run without installing: `python -m biotoolkit` (REPL) or `python -m biotoolkit.cli --help`.

## REPL examples
```text
set seq = "ATGCGTTAGC"
reverse_complement(seq)
gc_content(seq)
find_sites("AAAAA", "AAA")
ls
quit
```

## Scope
Lab 1 algorithms, CLI, REPL, Tkinter Lab 1 GUI, packaging, and Lab 1 unit tests are implemented. Lab 2-7 modules and full pipeline are reserved for later team integration.
