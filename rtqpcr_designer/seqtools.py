"""Small sequence utilities shared by the design, QC and BLAST steps.

Coordinates throughout the package are 1-based and inclusive on the sense
(mRNA) strand.  A reverse primer "at [s, e]" binds the sense bases s..e and its
sequence is the reverse complement of them, so its 3' end sits at s.
"""

from __future__ import annotations

import re

_COMP = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def gc_percent(seq: str) -> float:
    seq = seq.upper()
    return 100.0 * (seq.count("G") + seq.count("C")) / max(len(seq), 1)


def max_homopolymer(seq: str) -> tuple[str, int]:
    best_base, best = "", 0
    for m in re.finditer(r"(A+|C+|G+|T+)", seq.upper()):
        if len(m.group()) > best:
            best_base, best = m.group()[0], len(m.group())
    return best_base, best


def max_dinucleotide_repeat(seq: str) -> int:
    """Longest run of a repeated dinucleotide (ATATAT -> 3), ignoring homodimers like AA."""
    seq = seq.upper()
    best = 1
    for i in range(len(seq) - 1):
        unit = seq[i:i + 2]
        if unit[0] == unit[1]:
            continue
        n = 1
        j = i + 2
        while seq[j:j + 2] == unit:
            n += 1
            j += 2
        best = max(best, n)
    return best


def end_gc(seq: str, window: int = 5) -> int:
    tail = seq.upper()[-window:]
    return tail.count("G") + tail.count("C")


# Putative quadruplex sequence: four G-tracts of >= 3 with loops of 1-7 nt
# (the classic Huppert/Todd definition).  RNA G4s on the transcript stall
# reverse transcriptase; a G4 on either strand of the amplicon can stall PCR.
_PQS_G = re.compile(r"(?=(G{3,}(?:[ACGTN]{1,7}?G{3,}){3}))")
_PQS_C = re.compile(r"(?=(C{3,}(?:[ACGTN]{1,7}?C{3,}){3}))")


def find_pqs(seq: str, strand: str = "both") -> list[tuple[int, int, str]]:
    """Return (start, end, strand) of PQS in ``seq`` (1-based, relative to seq).

    Overlapping matches are merged so one G-rich block is reported once.
    ``strand`` is '+' (G-tracts on the given sequence), '-' (C-tracts, i.e. a
    G4 on the complementary strand) or 'both'.
    """
    seq = seq.upper()
    hits: list[tuple[int, int, str]] = []
    pats = []
    if strand in ("+", "both"):
        pats.append((_PQS_G, "+"))
    if strand in ("-", "both"):
        pats.append((_PQS_C, "-"))
    for pat, st in pats:
        spans = sorted((m.start(1), m.end(1)) for m in pat.finditer(seq))
        merged: list[list[int]] = []
        for s, e in spans:
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        hits += [(s + 1, e, st) for s, e in merged]
    return sorted(hits)


def longest_orf(seq: str, min_len: int = 150) -> tuple[int, int] | None:
    """Longest ATG..stop ORF on the sense strand, 1-based inclusive of the stop codon.

    For a RefSeq NM_ record this is the annotated CDS in practice; a per-target
    ``cds`` override in the config covers the exceptions.
    """
    seq = seq.upper()
    stops = {"TAA", "TAG", "TGA"}
    best: tuple[int, int] | None = None
    for frame in range(3):
        start = None
        for i in range(frame, len(seq) - 2, 3):
            codon = seq[i:i + 3]
            if start is None and codon == "ATG":
                start = i
            elif start is not None and codon in stops:
                length = i + 3 - start
                if length >= min_len and (best is None or length > best[1] - best[0] + 1):
                    best = (start + 1, i + 3)
                start = None
    return best


def amplicon_tm(seq: str, na_mM: float = 50.0) -> float:
    """Approximate melt-curve Tm of a PCR product (salt-adjusted GC formula).

    Absolute values depend on the master mix; differences between amplicons
    (e.g. to spot a second product) are what this is for.
    """
    import math
    n = len(seq)
    return 81.5 + 16.6 * math.log10(na_mM / 1000.0) + 0.41 * gc_percent(seq) - 600.0 / n
