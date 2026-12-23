"""Length-weighted contiguity shared by assembly and binning scorers."""

from collections.abc import Iterable

MIN_LENGTH = 2000
MAX_LENGTH = 50000


def capped_contiguity(lengths: Iterable[int], total_bases: int) -> float:
    """Weight correct blocks by length, counting all output bases below the line.

    Blocks below 2 kb earn no credit; credit per base saturates at 50 kb.
    Correct blocks must be nonoverlapping and fit within the output length.
    """
    lengths = list(lengths)
    if total_bases < 0 or any(length < 0 for length in lengths):
        raise ValueError("contiguity lengths must be nonnegative")
    if sum(lengths) > total_bases:
        raise ValueError("correct block lengths exceed output bases")
    if total_bases == 0:
        return 0.0
    weighted = sum(
        length * min(length, MAX_LENGTH) for length in lengths if length >= MIN_LENGTH
    )
    return weighted / (MAX_LENGTH * total_bases)


def n50(lengths: Iterable[int]) -> int:
    """Return the length covering half the bases, or zero for no sequence."""
    lengths = sorted(lengths, reverse=True)
    total = sum(lengths)
    cumulative = 0
    for length in lengths:
        cumulative += length
        if 2 * cumulative >= total:
            return length
    return 0
