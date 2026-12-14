"""Lab 1: DNA-as-a-string algorithms.

Biological restriction-site positions are 1-based. The GC-rich-window start
index is intentionally 0-based, matching the supplied Lab 1 specification.
"""
from __future__ import annotations

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
_VALID = frozenset(COMPLEMENT)


def _normalize_dna(seq: str, *, allow_empty: bool = True) -> str:
    if not isinstance(seq, str):
        raise TypeError("DNA sequence must be a string")
    normalized = seq.upper()
    if not allow_empty and not normalized:
        raise ValueError("DNA sequence must not be empty")
    invalid = [(i + 1, base) for i, base in enumerate(normalized) if base not in _VALID]
    if invalid:
        pos, base = invalid[0]
        raise ValueError(f"Invalid DNA symbol {base!r} at position {pos}; expected A, C, G, or T")
    return normalized


def complement(seq: str) -> str:
    """Return the Watson-Crick complement (A<->T, C<->G)."""
    seq = _normalize_dna(seq)
    return "".join(COMPLEMENT[base] for base in seq)


def reverse_complement(seq: str) -> str:
    """Return the reverse complement, read 5' to 3'."""
    return complement(seq)[::-1]


def gc_content(seq: str) -> float:
    """Return the fraction of G and C bases; empty input returns 0.0."""
    seq = _normalize_dna(seq)
    if not seq:
        return 0.0
    return (seq.count("G") + seq.count("C")) / len(seq)


def hydrogen_bonds(seq: str) -> int:
    """Return total hydrogen bonds: 2 per A/T and 3 per G/C."""
    seq = _normalize_dna(seq)
    return sum(2 if base in "AT" else 3 for base in seq)


def is_palindromic_site(site: str) -> bool:
    """Return whether a restriction site equals its reverse complement."""
    site = _normalize_dna(site)
    return site == reverse_complement(site)


def find_sites(seq: str, site: str) -> list[int]:
    """Find all occurrences of site; return 1-based starts, overlaps included."""
    seq = _normalize_dna(seq)
    site = _normalize_dna(site, allow_empty=False)
    if not seq or len(site) > len(seq):
        return []
    return [i + 1 for i in range(len(seq) - len(site) + 1)
            if seq[i:i + len(site)] == site]


def most_gc_rich_window(seq: str, w: int = 20) -> tuple[int, str, float]:
    """Return (0-based start, selected window, GC fraction); first tie wins."""
    seq = _normalize_dna(seq)
    if not isinstance(w, int) or isinstance(w, bool):
        raise TypeError("Window size must be an integer")
    if w <= 0 or w > len(seq):
        raise ValueError("Window size must be positive and no longer than the sequence")
    best_i, best_gc = 0, -1.0
    for i in range(len(seq) - w + 1):
        window = seq[i:i + w]
        current_gc = gc_content(window)
        if current_gc > best_gc:
            best_i, best_gc = i, current_gc
    return best_i, seq[best_i:best_i + w], best_gc


def parse_fasta(text: str) -> dict[str, str]:
    """Parse FASTA text into insertion-ordered {first_header_token: sequence}.

    Blank lines are ignored, sequence lines may span multiple lines, lowercase
    bases are normalized to uppercase, and duplicate IDs/malformed records fail.
    """
    if not isinstance(text, str):
        raise TypeError("FASTA content must be a string")
    records: dict[str, str] = {}
    name: str | None = None
    chunks: list[str] = []

    def save_record() -> None:
        if name is not None:
            sequence = _normalize_dna("".join(chunks))
            records[name] = sequence

    for line_number, raw_line in enumerate(text.splitlines(), start=1):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            save_record()
            header = line[1:].strip()
            if not header:
                raise ValueError(f"Empty FASTA header at line {line_number}")
            new_name = header.split()[0]
            if new_name in records or new_name == name:
                raise ValueError(f"Duplicate FASTA record ID {new_name!r}")
            name, chunks = new_name, []
        else:
            if name is None:
                raise ValueError(f"Sequence data before first FASTA header at line {line_number}")
            chunks.append(line)
    save_record()
    return records


def storage_mb(n_bases: int, bits: int = 2) -> float:
    """Return storage in decimal megabytes (1 MB = 1,000,000 bytes)."""
    if not isinstance(n_bases, int) or isinstance(n_bases, bool):
        raise TypeError("n_bases must be an integer")
    if not isinstance(bits, int) or isinstance(bits, bool):
        raise TypeError("bits must be an integer")
    if n_bases < 0 or bits <= 0:
        raise ValueError("n_bases must be nonnegative and bits must be positive")
    return n_bases * bits / 8 / 1e6
