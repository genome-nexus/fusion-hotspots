"""Small reference windows from Ensembl REST, cached per genome build.

Only short windows are fetched (at most :data:`MAX_WINDOW_NT` per request); no
whole reference genome is downloaded. GRCh37 windows come from the GRCh37 REST
host, GRCh38 windows from the main host.

Failure handling, the rules every caller relies on:

- A window is cached only after it validates: the payload's sequence has
  exactly the requested length and contains only ``ACGTN``. A network error,
  an HTTP error, a 4xx answer, a short (partial) or malformed sequence is
  never cached, so it can never be read back later as data, and the caller
  gets ``None`` with the reason (``not_assessed`` downstream).
- The cache directory is ``<cache>/ensembl_region/<build>`` and carries a
  ``_provenance.json`` naming its build
  (:func:`cfh.mapping.transcript_models.check_cache_provenance`): a directory
  with files but no build label, or another build's label, raises. Every
  cached file also records its build and is checked against it on read.
"""

from __future__ import annotations

import json
import re
import time
import uuid
from dataclasses import dataclass
from pathlib import Path

import requests

from cfh.mapping.junction_translation import normalize_genome_build
from cfh.mapping.transcript_models import check_cache_provenance

ENSEMBL_REST_BY_BUILD = {
    "GRCh37": "https://grch37.rest.ensembl.org",
    "GRCh38": "https://rest.ensembl.org",
}
MAX_WINDOW_NT = 20_000
_CHROMOSOME = re.compile(r"^(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT)$")
_SEQUENCE = re.compile(r"^[ACGTN]+$")
_RETRY = {429, 500, 502, 503, 504}
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def valid_chromosome(chromosome: object) -> str | None:
    """``1``-``22``, ``X``, ``Y`` or ``MT`` (a ``chr`` prefix is removed); else ``None``."""
    if not isinstance(chromosome, str):
        return None
    name = chromosome.strip()
    name = name[3:] if name.lower().startswith("chr") else name
    if name == "M":
        name = "MT"
    return name if name.isascii() and _CHROMOSOME.match(name) else None


@dataclass(frozen=True)
class Window:
    """A fetched window, or why there is none (``sequence`` is ``None``)."""

    sequence: str | None
    problem: str | None = None


class GenomicWindowSource:
    """Forward-strand reference windows for one genome build."""

    def __init__(
        self,
        genome_build: str | None,
        cache_dir: str | Path,
        *,
        session: requests.Session | None = None,
        max_retries: int = 3,
        backoff_seconds: float = 1.0,
        timeout: float = 60,
    ):
        build = normalize_genome_build(genome_build)
        if build not in ENSEMBL_REST_BY_BUILD:
            raise ValueError(f"no Ensembl REST host for genome build {genome_build!r}")
        self.genome_build = build
        self.host = ENSEMBL_REST_BY_BUILD[build]
        self.cache_dir = Path(cache_dir) / "ensembl_region" / build
        check_cache_provenance(self.cache_dir, build, self.host)
        self.session = session or requests.Session()
        self.max_retries = max_retries
        self.backoff_seconds = backoff_seconds
        self.timeout = timeout
        self.requests_made = 0
        self.failures: list[str] = []

    def _path(self, chromosome: str, start: int, end: int) -> Path:
        return self.cache_dir / f"{chromosome}_{start}_{end}.json"

    def _read_cache(self, path: Path, length: int) -> str | None:
        if not path.exists():
            return None
        try:
            stored = json.loads(path.read_text())
        except (OSError, json.JSONDecodeError):
            return None
        if normalize_genome_build(stored.get("genome_build")) != self.genome_build:
            raise ValueError(f"{path} holds {stored.get('genome_build')}, not {self.genome_build}")
        sequence = stored.get("seq")
        if isinstance(sequence, str) and len(sequence) == length and _SEQUENCE.match(sequence):
            return sequence
        return None

    def forward(self, chromosome: str, start: int, end: int) -> Window:
        """Bases ``start..end`` (1-based, inclusive) on the forward strand."""
        name = valid_chromosome(chromosome)
        if name is None:
            return Window(None, f"invalid chromosome {chromosome!r}")
        if not (isinstance(start, int) and isinstance(end, int)) or start < 1 or end < start:
            return Window(None, f"invalid window {start}-{end}")
        length = end - start + 1
        if length > MAX_WINDOW_NT:
            return Window(None, f"window {length} nt exceeds {MAX_WINDOW_NT} nt")
        path = self._path(name, start, end)
        cached = self._read_cache(path, length)
        if cached is not None:
            return Window(cached)
        sequence, problem = self._fetch(name, start, end)
        if sequence is None:
            reason = f"{self.genome_build} {name}:{start}-{end}: {problem}"
            self.failures.append(reason)
            return Window(None, reason)
        sequence = sequence.upper()
        if len(sequence) != length:
            reason = (
                f"{self.genome_build} {name}:{start}-{end}: partial sequence "
                f"({len(sequence)} of {length} nt)"
            )
            self.failures.append(reason)
            return Window(None, reason)
        if not _SEQUENCE.match(sequence):
            reason = f"{self.genome_build} {name}:{start}-{end}: sequence is not ACGTN only"
            self.failures.append(reason)
            return Window(None, reason)
        path.parent.mkdir(parents=True, exist_ok=True)
        # A unique temporary name: two threads may fetch the same window.
        temporary = path.with_name(f"{path.stem}.{uuid.uuid4().hex}.tmp")
        temporary.write_text(
            json.dumps(
                {
                    "genome_build": self.genome_build,
                    "chromosome": name,
                    "start": start,
                    "end": end,
                    "seq": sequence,
                }
            )
        )
        temporary.replace(path)
        return Window(sequence)

    def oriented(self, chromosome: str, start: int, end: int, strand: int) -> Window:
        """Bases ``start..end`` read on ``strand`` (``1`` forward, ``-1`` reverse complement)."""
        if strand not in (1, -1):
            return Window(None, f"invalid strand {strand!r}")
        window = self.forward(chromosome, start, end)
        if window.sequence is None or strand == 1:
            return window
        return Window(reverse_complement(window.sequence))

    def _fetch(self, chromosome: str, start: int, end: int) -> tuple[str | None, str | None]:
        url = f"{self.host}/sequence/region/human/{chromosome}:{start}..{end}:1"
        response = None
        for attempt in range(self.max_retries + 1):
            try:
                self.requests_made += 1
                response = self.session.get(
                    url,
                    params={"coord_system_version": self.genome_build},
                    headers={"Content-Type": "application/json"},
                    timeout=self.timeout,
                )
            except requests.RequestException as error:
                if attempt == self.max_retries:
                    return None, f"request failed: {type(error).__name__}"
                time.sleep(self.backoff_seconds * 2**attempt)
                continue
            if response.status_code not in _RETRY or attempt == self.max_retries:
                break
            wait = float(response.headers.get("Retry-After", 0) or 0)
            time.sleep(max(wait, self.backoff_seconds * 2**attempt))
        assert response is not None
        if response.status_code != 200:
            return None, f"HTTP {response.status_code}"
        try:
            payload = response.json()
        except ValueError:
            return None, "response is not JSON"
        sequence = payload.get("seq") if isinstance(payload, dict) else None
        if not isinstance(sequence, str):
            return None, "response has no sequence"
        return sequence, None
