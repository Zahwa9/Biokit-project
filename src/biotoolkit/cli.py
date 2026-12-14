"""Command-line interface. Lab 1 commands are implemented; Labs 2-7 reserved."""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
from . import lab1_dna as dna


def _read_sequence(args) -> str:
    if getattr(args, "fasta", None):
        records = dna.parse_fasta(Path(args.fasta).read_text(encoding="utf-8"))
        if args.record:
            if args.record not in records:
                raise ValueError(f"FASTA record {args.record!r} was not found")
            return records[args.record]
        if len(records) != 1:
            raise ValueError("Specify --record when the FASTA file contains multiple records")
        return next(iter(records.values()))
    return args.sequence


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="toolkit", description="BioKit command-line toolkit")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("fasta", help="summarize FASTA records")
    p.add_argument("--input", required=True)
    p.add_argument("--window", type=int, default=None)

    for name, help_text in [("complement", "DNA complement"), ("reverse-complement", "DNA reverse complement"), ("gc", "GC fraction"), ("bonds", "hydrogen-bond count")]:
        q = sub.add_parser(name, help=help_text)
        q.add_argument("--sequence", required=True)

    p = sub.add_parser("find-sites", help="find overlapping restriction-site occurrences")
    p.add_argument("--sequence", required=True)
    p.add_argument("--site", required=True)

    p = sub.add_parser("palindrome", help="test restriction-site reverse-complement palindrome")
    p.add_argument("--site", required=True)

    p = sub.add_parser("gc-window", help="find the most GC-rich window")
    p.add_argument("--sequence", required=True)
    p.add_argument("--window", type=int, default=20)

    p = sub.add_parser("storage", help="estimate DNA storage size")
    p.add_argument("--bases", type=int, required=True)
    p.add_argument("--bits", type=int, default=2)

    gui = sub.add_parser("gui", help="open the optional Tkinter Lab 1 GUI")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        if args.command == "fasta":
            records = dna.parse_fasta(Path(args.input).read_text(encoding="utf-8"))
            print(f"Records: {len(records)}")
            for name, seq in records.items():
                print(f"{name}: length={len(seq)}, GC={dna.gc_content(seq):.3f}")
                if args.window is not None:
                    if args.window <= len(seq) and args.window > 0:
                        print(f"  GC-rich window (0-based): {dna.most_gc_rich_window(seq, args.window)}")
                    else:
                        print(f"  GC-rich window: unavailable (window={args.window}, length={len(seq)})")
        elif args.command in {"complement", "reverse-complement", "gc", "bonds"}:
            seq = args.sequence
            result = {"complement": dna.complement, "reverse-complement": dna.reverse_complement, "gc": dna.gc_content, "bonds": dna.hydrogen_bonds}[args.command](seq)
            print(result if not isinstance(result, float) else f"{result:.6f}")
        elif args.command == "find-sites":
            print(dna.find_sites(args.sequence, args.site))
        elif args.command == "palindrome":
            print(dna.is_palindromic_site(args.site))
        elif args.command == "gc-window":
            print(dna.most_gc_rich_window(args.sequence, args.window))
        elif args.command == "storage":
            print(f"{dna.storage_mb(args.bases, args.bits):.3f} MB")
        elif args.command == "gui":
            from .gui import main as gui_main
            gui_main()
        return 0
    except (OSError, UnicodeError, TypeError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
