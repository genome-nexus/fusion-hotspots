"""Build :class:`~cfh.mapping.junction_translation.TranscriptModel` objects.

Exon structure and Pfam domains come from Genome Nexus, through the same
client and on-disk cache the cohort scan uses. Coding sequence comes from
Ensembl REST, because Genome Nexus does not serve it. Both are cached per
transcript, so a repeated screen does not re-fetch.

Every cache is keyed by genome build: Genome Nexus payloads live under
``<cache>/<kind>/<build>/`` next to a ``_provenance.json`` naming the build and
instance that wrote them, and loading a directory written for another build
raises. The Genome Nexus instance is chosen by build unless a client is passed,
and a client serving another build is rejected.

Each partner uses the transcript the source call annotated when one exists,
and is reported with which transcript was used and whether it is the
canonical one.

A symbol Genome Nexus does not know is looked up again under its current HGNC
symbol when it is a retired one (:mod:`cfh.mapping.gene_aliases`); the row
records the symbol used. The transcript found that way is accepted only when its
Genome Nexus ``geneId`` equals HGNC's Ensembl gene ID for the current symbol (the
same gene-identity check the PCAWG screen applies against GENCODE); otherwise
the alias is unresolved, with the reason. A retired symbol whose current symbol does not resolve
either is never recorded as a plain gene without a transcript: it is kept in
:attr:`TranscriptModelSource.unresolved_aliases`, its note says so, and the
screen counts and lists it (see :mod:`cfh.cohort.domain_screen`).
"""

from __future__ import annotations

import json
import re
import time
from dataclasses import dataclass
from pathlib import Path

import requests

from cfh.cohort.auto_config import DEFAULT_BATCH_SIZE, batch_fetch_canonical_transcripts
from cfh.mapping.gene_aliases import current_gene_id, current_symbol
from cfh.mapping.genome_nexus_source import (
    DEFAULT_ISOFORM_OVERRIDE_SOURCE,
    TRANSIENT_REQUEST_ERRORS,
    CanonicalTranscript,
    GenomeNexusClient,
    GenomeNexusGeneNotFound,
    cds_bounds_from_utrs,
    parse_canonical_transcript,
)
from cfh.mapping.junction_translation import (
    TranscriptDomain,
    TranscriptExon,
    TranscriptModel,
    normalize_genome_build,
)

SOURCE_ANNOTATED = "source_annotated"
CANONICAL_NO_ANNOTATION = "canonical_no_source_annotation"
CANONICAL_ANNOTATION_UNMATCHED = "canonical_source_annotation_not_found"

_ANNOTATION_TRANSCRIPT = re.compile(
    r"([A-Za-z0-9._-]+)\s*\(\s*((?:NM_\d+(?:\.\d+)?|ENST\d+(?:\.\d+)?)"
    r"(?:\s*,\s*(?:NM_\d+(?:\.\d+)?|ENST\d+(?:\.\d+)?))*)\s*\)"
)

_ENSEMBL_HOST_BY_BUILD = {
    "GRCh37": "https://grch37.rest.ensembl.org",
    "GRCh38": "https://rest.ensembl.org",
}
_RETRYABLE_STATUS_CODES = {429, 500, 502, 503, 504}

GENOME_NEXUS_URL_BY_BUILD = {
    "GRCh37": "https://www.genomenexus.org",
    "GRCh38": "https://grch38.genomenexus.org",
}
PROVENANCE_FILE = "_provenance.json"


def genome_nexus_url_for_build(genome_build: str) -> str:
    """The public Genome Nexus instance serving ``genome_build``."""
    build = normalize_genome_build(genome_build)
    if build not in GENOME_NEXUS_URL_BY_BUILD:
        raise ValueError(f"no public Genome Nexus instance serves genome build {genome_build!r}")
    return GENOME_NEXUS_URL_BY_BUILD[build]


def check_cache_provenance(directory: Path, genome_build: str, source_url: str | None) -> None:
    """Make sure ``directory`` only holds ``genome_build`` data.

    A directory with a provenance marker for another build raises. A
    directory with payload files but no marker (written before caches were
    keyed by build) raises too, because nothing says which build those files
    are: it is never stamped and reused. Only an empty or missing directory
    is stamped with ``genome_build``.
    """
    marker = directory / PROVENANCE_FILE
    if marker.exists():
        recorded = json.loads(marker.read_text()).get("genome_build")
        if normalize_genome_build(recorded) != genome_build:
            raise ValueError(f"cache {directory} holds {recorded} data, not {genome_build}")
        return
    if directory.exists() and any(directory.iterdir()):
        raise ValueError(
            f"cache {directory} has files but no {PROVENANCE_FILE}, so its genome build is "
            f"unknown; delete it or point the cache at a fresh directory before a "
            f"{genome_build} run"
        )
    directory.mkdir(parents=True, exist_ok=True)
    marker.write_text(json.dumps({"genome_build": genome_build, "source_url": source_url}))


def genome_build_of_genome_nexus(base_url: str) -> str:
    """The assembly a Genome Nexus instance serves: its GRCh38 host, else GRCh37."""
    return "GRCh38" if "grch38" in base_url.lower() else "GRCh37"


def source_annotated_transcripts(annotation: str | None, gene: str) -> list[str]:
    """Transcript ids the free-text annotation names for ``gene``, in order.

    Matches ``GENE (NM_x)`` and ``GENE ( NM_x, NM_y)``, and isoform-qualified
    symbols such as ``CDKN2Ap14ARF (NM_058195)``. Versions are removed.
    """
    if not annotation:
        return []
    symbol = re.compile(rf"^{re.escape(gene)}(?:p\d+\w*)?$", re.IGNORECASE)
    found: list[str] = []
    for match in _ANNOTATION_TRANSCRIPT.finditer(annotation):
        if not symbol.match(match.group(1)):
            continue
        for transcript in match.group(2).split(","):
            transcript = transcript.strip().split(".")[0]
            if transcript not in found:
                found.append(transcript)
    return found


@dataclass(frozen=True)
class ResolvedTranscript:
    """Which transcript a partner uses, before any sequence is fetched."""

    gene: str
    transcript: CanonicalTranscript | None
    source: str | None
    canonical_transcript_id: str | None
    differs_from_canonical: bool | None
    annotated_transcripts: tuple[str, ...] = ()
    note: str | None = None

    @property
    def transcript_id(self) -> str | None:
        return self.transcript.transcript_id if self.transcript else None

    @property
    def refseq_id(self) -> str | None:
        return self.transcript.refseq_mrna_id if self.transcript else None

    @property
    def families(self) -> set[str]:
        return {d.pfam_id for d in self.transcript.pfam_domains} if self.transcript else set()

    @property
    def span(self) -> tuple[int, int] | None:
        if not self.transcript or not self.transcript.exons:
            return None
        return (
            min(e.start for e in self.transcript.exons),
            max(e.end for e in self.transcript.exons),
        )


class EnsemblCdsClient:
    """Coding sequence by Ensembl transcript id, for one genome build."""

    def __init__(
        self,
        genome_build: str,
        *,
        session: requests.Session | None = None,
        cache_dir: str | Path | None = None,
        max_retries: int = 3,
        backoff_seconds: float = 0.5,
    ):
        self.genome_build = genome_build
        self.session = session or requests.Session()
        self.cache_dir = Path(cache_dir) if cache_dir else None
        self.max_retries = max_retries
        self.backoff_seconds = backoff_seconds
        self._provenance_checked = False

    def _cache_file(self, transcript_id: str) -> Path | None:
        if self.cache_dir is None:
            return None
        if not self._provenance_checked:
            build = normalize_genome_build(self.genome_build) or self.genome_build
            check_cache_provenance(self.cache_dir, build, _ENSEMBL_HOST_BY_BUILD.get(build))
            self._provenance_checked = True
        return self.cache_dir / f"{transcript_id}.json"

    def fetch_cds(self, transcript_id: str) -> str | None:
        """The transcript's CDS, or ``None`` when Ensembl has none for it."""
        cache_file = self._cache_file(transcript_id)
        if cache_file is not None and cache_file.exists():
            try:
                return json.loads(cache_file.read_text()).get("seq")
            except (OSError, json.JSONDecodeError):
                pass
        host = _ENSEMBL_HOST_BY_BUILD.get(self.genome_build)
        if host is None:
            return None
        attempt = 0
        while True:
            try:
                response = self.session.get(
                    f"{host}/sequence/id/{transcript_id}",
                    params={"type": "cds"},
                    headers={"Content-Type": "application/json"},
                    timeout=30,
                )
            except TRANSIENT_REQUEST_ERRORS:
                if attempt >= self.max_retries:
                    raise
            else:
                if (
                    response.status_code not in _RETRYABLE_STATUS_CODES
                    or attempt >= self.max_retries
                ):
                    break
            time.sleep(self.backoff_seconds * (2**attempt))
            attempt += 1
        if response.status_code in (400, 404):
            return None
        response.raise_for_status()
        sequence = response.json().get("seq")
        if cache_file is not None and sequence:
            cache_file.parent.mkdir(parents=True, exist_ok=True)
            cache_file.write_text(json.dumps({"id": transcript_id, "seq": sequence}))
        return sequence


class TranscriptModelSource:
    """Resolves each partner's transcript and builds its model on demand."""

    def __init__(
        self,
        genome_build: str,
        *,
        genome_nexus_client: GenomeNexusClient | None = None,
        cds_client: EnsemblCdsClient | None = None,
        cache_dir: str | Path | None = None,
        session: requests.Session | None = None,
        prefetch_batch_size: int = DEFAULT_BATCH_SIZE,
    ):
        build = normalize_genome_build(genome_build)
        self.prefetch_batch_size = prefetch_batch_size
        if build is None:
            raise ValueError("TranscriptModelSource requires an explicit genome build")
        self.genome_build = build
        self.client = genome_nexus_client or GenomeNexusClient(
            base_url=genome_nexus_url_for_build(build), session=session
        )
        served = genome_build_of_genome_nexus(self.client.base_url)
        if served != build:
            raise ValueError(
                f"Genome Nexus client {self.client.base_url} serves {served}, "
                f"but transcript models were requested for {build}"
            )
        self.cache_dir = Path(cache_dir) if cache_dir else None
        self.cds_client = cds_client or EnsemblCdsClient(
            build,
            session=session,
            cache_dir=self.cache_dir / "ensembl_cds" / build if self.cache_dir else None,
        )
        self._canonical: dict[str, CanonicalTranscript | None] = {}
        self._aliases: dict[str, str] = {}
        self.unresolved_aliases: dict[str, str] = {}
        self.alias_problems: dict[str, str] = {}
        """Retired symbol -> why its alias was not accepted (not found, or wrong gene)."""
        self.alias_identity_problems: dict[str, str] = {}
        """Retired symbol -> why a transcript FOUND under its current symbol was rejected
        (gene ID mismatch or unchecked): a rejection, unlike a symbol with no transcript."""
        self._gene_ids: dict[str, str | None] = {}
        """Retired symbol -> current symbol, for retired symbols neither of which resolves."""
        self._isoforms: dict[str, list[dict]] = {}
        self._models: dict[str, tuple[TranscriptModel | None, str | None]] = {}

    def _build_cache_dir(self, kind: str) -> Path | None:
        """``<cache>/<kind>/<build>``, stamped with and checked against the build."""
        if self.cache_dir is None:
            return None
        directory = self.cache_dir / kind / self.genome_build
        check_cache_provenance(directory, self.genome_build, self.client.base_url)
        return directory

    @property
    def _canonical_cache_dir(self) -> Path | None:
        return self._build_cache_dir("genome_nexus_canonical_transcripts_mskcc")

    def _not_found_marker(self, gene: str) -> Path | None:
        """Disk record that Genome Nexus answered 404 for ``gene`` (this build, this URL)."""
        cache_dir = self._canonical_cache_dir
        return cache_dir / f"{gene.upper()}.notfound" if cache_dir else None

    def prefetch_canonical(self, genes: list[str]) -> None:
        """Resolve many genes through the cohort scan's batch and cache path.

        Genes already recorded as not found are not requested again.
        """
        pending = []
        for gene in sorted(set(genes)):
            if gene in self._canonical:
                continue
            marker = self._not_found_marker(gene)
            if marker is not None and marker.exists():
                self.canonical(gene)  # not found as given: try its current symbol
                continue
            pending.append(gene)
        if not pending:
            return
        result = batch_fetch_canonical_transcripts(
            pending,
            base_url=self.client.base_url,
            session=self.client.session,
            cache_dir=self._canonical_cache_dir,
            batch_size=self.prefetch_batch_size,
            isoform_override_source=DEFAULT_ISOFORM_OVERRIDE_SOURCE,
        )
        for gene, transcript in result.by_gene_symbol.items():
            self._canonical[gene] = transcript
        # Resolve retired symbols now, alongside the batch.
        for gene in pending:
            if gene not in self._canonical and current_symbol(gene) is not None:
                self.canonical(gene)

    def current_symbol(self, gene: str) -> str:
        """The symbol ``gene``'s transcript was found under (``gene`` unless aliased)."""
        return self._aliases.get(gene, gene)

    def _payload_gene_id(self, symbol: str) -> str | None:
        """The Ensembl ``geneId`` of ``symbol``'s Genome Nexus canonical payload."""
        if symbol not in self._gene_ids:
            cache_dir = self._canonical_cache_dir
            cache_file = cache_dir / f"{symbol.upper()}.json" if cache_dir else None
            payload: dict | None = None
            if cache_file is not None and cache_file.exists():
                try:
                    payload = json.loads(cache_file.read_text())
                except (OSError, json.JSONDecodeError):
                    payload = None
            if payload is None:
                payload = self.client.fetch_canonical_transcript(symbol)
            self._gene_ids[symbol] = (payload or {}).get("geneId")
        return self._gene_ids[symbol]

    def _alias_canonical(self, gene: str) -> CanonicalTranscript | None:
        """The canonical transcript under ``gene``'s current HGNC symbol, if retired.

        Accepted only when the payload's Ensembl gene ID is HGNC's for that symbol.
        """
        current = current_symbol(gene)
        if current is None:
            self._canonical[gene] = None
            return None
        transcript = self.canonical(current)
        problem = None
        if transcript is None:
            problem = f"Genome Nexus ({self.genome_build}) has no transcript under either symbol"
        else:
            expected = current_gene_id(gene)
            observed = self._payload_gene_id(current)
            if not expected:
                problem = f"HGNC lists no Ensembl gene ID for {current}, so identity is unchecked"
            elif not observed or observed.split(".")[0] != expected:
                problem = (
                    f"Genome Nexus's {current} transcript {transcript.transcript_id} belongs to "
                    f"{observed or 'an unreported gene'}, not HGNC's {expected}"
                )
        if problem:
            self.unresolved_aliases[gene] = current
            self.alias_problems[gene] = problem
            if transcript is not None:
                self.alias_identity_problems[gene] = problem
            self._canonical[gene] = None
            return None
        self._aliases[gene] = current
        self._canonical[gene] = transcript
        return transcript

    def canonical(self, gene: str) -> CanonicalTranscript | None:
        if gene in self._canonical:
            return self._canonical[gene]
        cache_dir = self._canonical_cache_dir
        cache_file = cache_dir / f"{gene.upper()}.json" if cache_dir else None
        if cache_file is not None and cache_file.exists():
            try:
                cached = json.loads(cache_file.read_text())
                self._canonical[gene] = parse_canonical_transcript(cached)
                self._gene_ids[gene] = cached.get("geneId")
                return self._canonical[gene]
            except (OSError, json.JSONDecodeError, KeyError):
                pass
        marker = self._not_found_marker(gene)
        if marker is not None and marker.exists():
            return self._alias_canonical(gene)
        try:
            payload = self.client.fetch_canonical_transcript(gene)
        except GenomeNexusGeneNotFound:
            if marker is not None:
                marker.parent.mkdir(parents=True, exist_ok=True)
                marker.write_text("404\n")
            return self._alias_canonical(gene)
        if cache_file is not None:
            cache_file.parent.mkdir(parents=True, exist_ok=True)
            cache_file.write_text(json.dumps(payload))
        self._canonical[gene] = parse_canonical_transcript(payload)
        self._gene_ids[gene] = payload.get("geneId")
        return self._canonical[gene]

    def _gene_isoforms(self, gene: str) -> list[dict]:
        if gene in self._isoforms:
            return self._isoforms[gene]
        cache_dir = self._build_cache_dir("genome_nexus_transcripts")
        cache_file = cache_dir / f"{gene.upper()}.json" if cache_dir else None
        payloads: list[dict] | None = None
        if cache_file is not None and cache_file.exists():
            try:
                stored = json.loads(cache_file.read_text())
            except (OSError, json.JSONDecodeError):
                stored = None
            if isinstance(stored, dict):
                if normalize_genome_build(stored.get("genome_build")) != self.genome_build:
                    raise ValueError(
                        f"{cache_file} holds {stored.get('genome_build')} isoforms, "
                        f"not {self.genome_build}"
                    )
                payloads = stored.get("transcripts")
        if payloads is None:
            payloads = self.client.fetch_transcripts_for_gene(gene)
            if cache_file is not None:
                cache_file.write_text(
                    json.dumps(
                        {
                            "genome_build": self.genome_build,
                            "genome_nexus_url": self.client.base_url,
                            "transcripts": payloads,
                        }
                    )
                )
        self._isoforms[gene] = payloads
        return payloads

    def resolve(self, gene: str, annotated: list[str] | None = None) -> ResolvedTranscript:
        """Use the first annotated transcript that exists, else the canonical."""
        canonical = self.canonical(gene)
        canonical_id = canonical.transcript_id if canonical else None
        symbol = self.current_symbol(gene)
        alias_note = (
            f"{gene} is a retired HGNC symbol; transcript found under {symbol}"
            if symbol != gene
            else None
        )
        annotated = annotated or []
        if annotated:
            matched = self._match_annotated(
                symbol,
                annotated,
                canonical_id,
                gene_id=current_gene_id(gene) if symbol != gene else None,
            )
            if matched is not None:
                transcript, note = matched
                return ResolvedTranscript(
                    gene,
                    transcript,
                    SOURCE_ANNOTATED,
                    canonical_id,
                    transcript.transcript_id != canonical_id if canonical_id else None,
                    tuple(annotated),
                    "; ".join(n for n in (alias_note, note) if n) or None,
                )
        if canonical is None:
            unresolved = self.unresolved_aliases.get(gene)
            return ResolvedTranscript(
                gene,
                None,
                None,
                None,
                None,
                tuple(annotated),
                (
                    f"{gene} is a retired HGNC symbol for {unresolved}; "
                    f"{self.alias_problems.get(gene, 'not resolved')} (not_assessed)"
                    if unresolved
                    else f"Genome Nexus has no transcript for {gene}"
                ),
            )
        unmatched_note = (
            f"annotated transcript(s) {', '.join(annotated)} not found for {gene}; canonical used"
            if annotated
            else None
        )
        return ResolvedTranscript(
            gene,
            canonical,
            CANONICAL_ANNOTATION_UNMATCHED if annotated else CANONICAL_NO_ANNOTATION,
            canonical_id,
            False,
            tuple(annotated),
            "; ".join(n for n in (alias_note, unmatched_note) if n) or None,
        )

    def _match_annotated(
        self,
        gene: str,
        annotated: list[str],
        canonical_id: str | None,
        *,
        gene_id: str | None = None,
    ) -> tuple[CanonicalTranscript, str | None] | None:
        """First annotated id with an isoform; among several, a repeatable pick.

        ``gene_id`` (for a symbol reached through an alias) keeps only isoforms of
        that Ensembl gene.
        """
        for position, wanted in enumerate(annotated):
            hits = [
                payload
                for payload in self._gene_isoforms(gene)
                if wanted
                in (
                    (payload.get("refseqMrnaId") or "").split(".")[0],
                    (payload.get("transcriptId") or "").split(".")[0],
                )
                and payload.get("proteinLength")
                and payload.get("exons")
                and (gene_id is None or (payload.get("geneId") or "").split(".")[0] == gene_id)
            ]
            if not hits:
                continue
            best = min(
                hits,
                key=lambda payload: (
                    payload.get("transcriptId") != canonical_id,
                    payload.get("ccdsId") is None,
                    -(payload.get("proteinLength") or 0),
                    payload.get("transcriptId") or "",
                ),
            )
            notes = []
            if len(hits) > 1:
                ids = ", ".join(sorted(payload["transcriptId"] for payload in hits))
                notes.append(f"{wanted} maps to {ids}; used {best['transcriptId']}")
            if len(annotated) > 1:
                notes.append(f"annotation names {', '.join(annotated)}; used {wanted}")
            if position:
                notes.append(f"{', '.join(annotated[:position])} had no isoform")
            transcript = parse_canonical_transcript(
                {
                    **best,
                    "pfamDomains": best.get("pfamDomains") or [],
                    "exons": best.get("exons") or [],
                    "utrs": best.get("utrs") or [],
                }
            )
            return transcript, "; ".join(notes) or None
        return None

    def model(self, resolved: ResolvedTranscript) -> tuple[TranscriptModel | None, str | None]:
        """``(model, problem)``; exactly one is ``None``."""
        transcript = resolved.transcript
        if transcript is None:
            return None, resolved.note or f"no transcript for {resolved.gene}"
        cached = self._models.get(transcript.transcript_id)
        if cached is not None:
            return cached
        built = self._build(resolved.gene, transcript)
        self._models[transcript.transcript_id] = built
        return built

    def _build(
        self, gene: str, transcript: CanonicalTranscript
    ) -> tuple[TranscriptModel | None, str | None]:
        if not transcript.exons:
            return None, f"{transcript.transcript_id} has no exon coordinates"
        if not transcript.protein_length:
            return None, f"{transcript.transcript_id} is not protein coding"
        sequence = self.cds_client.fetch_cds(transcript.transcript_id)
        if not sequence:
            return None, f"no CDS sequence for {transcript.transcript_id} ({self.genome_build})"
        cds_min, cds_max = cds_bounds_from_utrs(transcript.utrs)
        exons = tuple(TranscriptExon(e.rank, e.start, e.end) for e in transcript.exons)
        model = TranscriptModel(
            gene=gene,
            transcript_id=transcript.transcript_id,
            genome_build=self.genome_build,
            strand=transcript.exons[0].strand,
            exons=exons,
            cds_start=cds_min if cds_min is not None else min(e.start for e in exons),
            cds_end=cds_max if cds_max is not None else max(e.end for e in exons),
            cds_sequence=sequence,
            domains=tuple(
                TranscriptDomain(d.pfam_id, d.start_aa, d.end_aa) for d in transcript.pfam_domains
            ),
        )
        if len(model.protein) != transcript.protein_length:
            return None, (
                f"{transcript.transcript_id} translates to {len(model.protein)} aa, "
                f"Genome Nexus reports {transcript.protein_length}"
            )
        return model, None
