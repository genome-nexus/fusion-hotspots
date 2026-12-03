"""MaxEntScan splice-site scores (Yeo and Burge 2004), maximum-entropy model only.

This is a port of ``maxentpy/maxent.py`` from https://github.com/kepbod/maxentpy
(MIT licence, commit b5e69aadd745fcd9ee65c9dd0ff21b902a63a825; licence text in
``data/maxentscan/LICENSE.maxentpy``). The score tables in ``data/maxentscan``
are maxentpy's ``score5_matrix.txt`` and ``score3_matrix.txt``, gzipped and
otherwise byte-identical (SHA-256 of the uncompressed files: ``c64fa6ae...``
and ``9e8a74dc...``). maxentpy derived them from the original MaxEntScan
distribution (http://hollywood.mit.edu/burgelab/maxent/), whose README says
"Copyright 2004, Gene Yeo, Chris Burge" and asks users to cite Yeo G, Burge CB,
J Comput Biol 2004;11:377-94; that upstream notice is not an OSI licence.

``scripts/maxentscan_parity.py`` checks this port against the original Perl
``score5.pl``/``score3.pl`` on random and real sites.

Only A, C, G and T are scored. Any other character (including N) makes the
site unscorable, and the functions return ``None`` rather than a number:
a missing score is never a weak score.
"""

from __future__ import annotations

import gzip
import math
from functools import lru_cache
from importlib import resources

DONOR_LENGTH = 9
"""Donor 9-mer: 3 exon bases then 6 intron bases (GT at intron +1, +2)."""
ACCEPTOR_LENGTH = 23
"""Acceptor 23-mer: 20 intron bases (AG at -2, -1) then 3 exon bases."""

_BGD = {"A": 0.27, "C": 0.23, "G": 0.23, "T": 0.27}
_CONS1_5 = {"A": 0.004, "C": 0.0032, "G": 0.9896, "T": 0.0032}
_CONS2_5 = {"A": 0.0034, "C": 0.0039, "G": 0.0042, "T": 0.9884}
_CONS1_3 = {"A": 0.9903, "C": 0.0032, "G": 0.0034, "T": 0.0030}
_CONS2_3 = {"A": 0.0027, "C": 0.0037, "G": 0.9905, "T": 0.0030}
_INDEX = {"A": 0, "C": 1, "G": 2, "T": 3}


def _table(name: str):
    return resources.files("cfh.mapping").joinpath("data", "maxentscan", name)


@lru_cache(maxsize=1)
def _matrix5() -> dict[str, float]:
    with _table("score5_matrix.txt.gz").open("rb") as raw, gzip.open(raw, "rt") as handle:
        return {key: float(value) for key, value in (line.split() for line in handle)}


@lru_cache(maxsize=1)
def _matrix3() -> list[dict[int, float]]:
    tables: list[dict[int, float]] = [{} for _ in range(9)]
    with _table("score3_matrix.txt.gz").open("rb") as raw, gzip.open(raw, "rt") as handle:
        for line in handle:
            table, key, value = line.split()
            tables[int(table)][int(key)] = float(value)
    return tables


def _hash(sequence: str) -> int:
    value = 0
    for base in sequence:
        value = value * 4 + _INDEX[base]
    return value


def _clean(sequence: str, length: int) -> str | None:
    if len(sequence) != length:
        raise ValueError(f"MaxEntScan needs a {length}-mer, got {len(sequence)} nt")
    upper = sequence.upper()
    return upper if set(upper) <= set("ACGT") else None


def score5(sequence: str) -> float | None:
    """Donor score of a 9-mer (``XXX|GTXXXX``); ``None`` if it has a non-ACGT base."""
    site = _clean(sequence, DONOR_LENGTH)
    if site is None:
        return None
    key = site[3:5]
    consensus = _CONS1_5[key[0]] * _CONS2_5[key[1]] / (_BGD[key[0]] * _BGD[key[1]])
    return math.log2(consensus * _matrix5()[site[:3] + site[5:]])


def score3(sequence: str) -> float | None:
    """Acceptor score of a 23-mer (20 intron nt ending AG, 3 exon nt); ``None`` if non-ACGT."""
    site = _clean(sequence, ACCEPTOR_LENGTH)
    if site is None:
        return None
    key = site[18:20]
    consensus = _CONS1_3[key[0]] * _CONS2_3[key[1]] / (_BGD[key[0]] * _BGD[key[1]])
    rest = site[:18] + site[20:]
    m = _matrix3()
    value = (
        m[0][_hash(rest[:7])]
        * m[1][_hash(rest[7:14])]
        * m[2][_hash(rest[14:])]
        * m[3][_hash(rest[4:11])]
        * m[4][_hash(rest[11:18])]
        / m[5][_hash(rest[4:7])]
        / m[6][_hash(rest[7:11])]
        / m[7][_hash(rest[11:14])]
        / m[8][_hash(rest[14:18])]
    )
    return math.log2(consensus * value)
