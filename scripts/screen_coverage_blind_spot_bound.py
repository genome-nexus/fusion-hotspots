"""Offline replay of the round-5 missing-model and retired-symbol blind spot.

For each cohort, rebuild the exact screened event set (same ingestion,
normalisation and ``is_screenable_fusion`` as ``screen_cohort``) and resolve
every gene through the run's own Genome Nexus cache with a client that raises
on any network call. Writes, per cohort:

- ``missing_model``: events with a partner that has no transcript model (what
  the round-5 fix moves from ``no_shared_family`` to ``no_transcript_model``);
- ``blind_spot``: for events whose retired symbol resolves under neither name,
  whether the two genes could share a Pfam family. The partner's Pfam set is
  the run's own parsed model, i.e. what the screen itself compares (a partner
  with no parsed domain is a ``no_shared_family`` call in the screen whatever
  the retired gene carries). The retired gene's set comes from any other local
  Genome Nexus cache (Pfam is a protein property, build-independent), and only
  from a well-formed record (:func:`pfam_record`). An absent, malformed,
  incomplete or empty record is unknown, and the search continues in the next
  cache. An event is "cannot share" when the partner has no parsed Pfam domain,
  or when the retired gene's known set does not overlap it; "shares" on an
  overlap; otherwise it counts in the upper bound.

The inputs are not committed (normalized tables of hundreds of MB; caches of
tens of thousands of payloads). They are pinned instead: the tables by the
SHA-256 in the run manifest, and every cache by a content digest recorded in
the output (file count and SHA-256 over sorted ``name<TAB>sha256`` lines).

Usage::

    python -I scripts/screen_coverage_blind_spot_bound.py --out FILE [COHORT ...]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from cfh.cohort.domain_screen import is_screenable_fusion
from cfh.ingestion.archive_reader import load_sv_dataframe
from cfh.ingestion.open_fusion_sv_adapter import open_table_sv_rows
from cfh.mapping.transcript_models import TranscriptModelSource, genome_nexus_url_for_build
from cfh.normalization.event_normalizer import normalize

WORK = Path("runs/.coverage_fixes_work")
PILOT = Path("runs/.domain_screen_pilot_work")
CANONICAL = "genome_nexus_canonical_transcripts_mskcc"
RUNS = {
    "msk_impact_50k_2026": (
        "GRCh37",
        WORK / "cache/GRCh37",
        PILOT / "dl_msk/msk_impact_50k_2026.tar.gz",
    ),
    **{
        cohort: ("GRCh38", WORK / "cache/GRCh38", PILOT / f"normalized/{cohort}.tsv")
        for cohort in ("target_starfusion", "target_consolidated", "depmap_22q2", "tcga_gtex")
    },
}
CROSS_CACHES = (
    Path("runs/.pcawg_tcga_sv_work/transcripts_GRCh37") / CANONICAL / "GRCh37",
    WORK / "cache/GRCh37" / CANONICAL / "GRCh37",
    WORK / "cache/GRCh38" / CANONICAL / "GRCh38",
)
PFAM_ACCESSION = re.compile(r"PF\d{5}")
"""A Pfam family accession (every accession in the local caches has this form)."""
IMMUNOGLOBULIN_LOCI = {"IGH@", "IGL@", "IGK@"}


class Offline:
    """A Genome Nexus client that refuses every network call."""

    session = None

    def __init__(self, build: str) -> None:
        self.base_url = genome_nexus_url_for_build(build)

    def fetch_canonical_transcript(self, gene: str) -> dict:
        raise RuntimeError(f"network call for {gene}")

    def fetch_transcripts_for_gene(self, gene: str) -> list[dict]:
        raise RuntimeError(f"network call for {gene}")


def digest(directory: Path) -> dict[str, Any]:
    """Content digest of a cache directory (every file, recursively)."""
    lines = sorted(
        f"{path.relative_to(directory)}\t{hashlib.sha256(path.read_bytes()).hexdigest()}"
        for path in directory.rglob("*")
        if path.is_file()
    )
    joined = "\n".join(lines).encode()
    return {"files": len(lines), "sha256": hashlib.sha256(joined).hexdigest()}


def pfam_record(payload: Any) -> tuple[str, set[str] | None]:
    """``(state, Pfam set)`` of one cached canonical-transcript payload.

    Only a well-formed record is evidence: a dict whose ``pfamDomains`` is a
    non-empty list in which every entry carries a ``pfamDomainId``. That is
    ``("known", accessions)``. Every other state gives ``None`` (unknown):

    - ``not_a_record``: the payload is not a JSON object;
    - ``missing_pfam_field``: no ``pfamDomains`` key;
    - ``pfam_field_not_a_list``;
    - ``incomplete_entry``: any entry without an accession (e.g. ``[{}]``);
    - ``invalid_accession``: any accession not of the form ``PF`` + 5 digits
      (:data:`PFAM_ACCESSION`; e.g. ``" "``);
    - ``empty_list``: ``pfamDomains: []``. This is NOT read as "confirmed no
      domains". It cannot be established that Genome Nexus means that (no cached
      payload has an explicit empty list; missing keys and ``[{}]`` do occur).
    """
    if not isinstance(payload, dict):
        return "not_a_record", None
    if "pfamDomains" not in payload:
        return "missing_pfam_field", None
    domains = payload["pfamDomains"]
    if not isinstance(domains, list):
        return "pfam_field_not_a_list", None
    if not domains:
        return "empty_list", None
    accessions = [d.get("pfamDomainId") if isinstance(d, dict) else None for d in domains]
    if not all(a for a in accessions):
        return "incomplete_entry", None
    if not all(isinstance(a, str) and PFAM_ACCESSION.fullmatch(a) for a in accessions):
        return "invalid_accession", None
    return "known", set(accessions)


def cross_cache_pfam(*names: str) -> tuple[set[str] | None, str | None, list[str]]:
    """The retired gene's Pfam set from the first well-formed record in any cache.

    An absent file or an unknown-state record does not stop the search; every
    record examined and rejected is listed (``path: state``) for the audit.
    A file that cannot be read or parsed (zero bytes, invalid JSON) is listed as
    ``unreadable`` and skipped. Returns ``(None, None, examined)`` when no cache
    holds a well-formed record.
    """
    examined = []
    for directory in CROSS_CACHES:
        for name in names:
            path = directory / f"{name.upper()}.json"
            if not path.exists():
                continue
            try:
                payload = json.loads(path.read_text())
            except (OSError, UnicodeDecodeError, json.JSONDecodeError):
                examined.append(f"{directory}/{path.name}: unreadable")
                continue
            state, found = pfam_record(payload)
            if found is not None:
                return found, f"{directory}/{path.name}", examined
            examined.append(f"{directory}/{path.name}: {state}")
    return None, None, examined


def replay(cohort: str) -> dict[str, Any]:
    build, cache, path = RUNS[cohort]
    raw = load_sv_dataframe(path) if cohort.startswith("msk") else open_table_sv_rows(path)
    events = [e for e in normalize(raw, None, cohort) if is_screenable_fusion(e)]
    source = TranscriptModelSource(build, genome_nexus_client=Offline(build), cache_dir=cache)
    genes = sorted({g for e in events for g in (e.Five_prime_gene, e.Three_prime_gene)})
    model = {gene: source.canonical(gene) for gene in genes}
    unresolved = dict(source.unresolved_aliases)
    missing = Counter()
    for event in events:
        if model[event.Five_prime_gene] is None or model[event.Three_prime_gene] is None:
            missing["events_with_missing_model"] += 1
            missing["of_which_unresolved_retired_symbol"] += bool(
                {event.Five_prime_gene, event.Three_prime_gene} & unresolved.keys()
            )
    retired_pfam = {gene: cross_cache_pfam(gene, current) for gene, current in unresolved.items()}
    verdicts: Counter[str] = Counter()
    by_symbol: dict[str, Counter[str]] = defaultdict(Counter)
    for event in events:
        pair = (event.Five_prime_gene, event.Three_prime_gene)
        hit = [gene for gene in pair if gene in unresolved]
        if not hit:
            continue
        retired = hit[0]
        partner = pair[1] if pair[0] == retired else pair[0]
        partner_model = model[partner]
        if partner in unresolved:
            verdict = "could_share: both partners unresolved"
        elif partner_model is None:
            verdict = "could_share: partner has no model"
        else:
            partner_pfam = {d.pfam_id for d in partner_model.pfam_domains}
            pfam = retired_pfam[retired][0]
            if not partner_pfam:
                verdict = "cannot_share: partner has no Pfam domain"
            elif pfam is None:
                verdict = "could_share: retired gene's Pfam set unknown"
            elif pfam & partner_pfam:
                verdict = "shares: overlap with cached Pfam set"
            else:
                verdict = "cannot_share: no overlap with cached Pfam set"
        verdicts[verdict] += 1
        by_symbol[retired][verdict] += 1

    def upper(counts: Counter[str]) -> int:
        return sum(n for v, n in counts.items() if not v.startswith("cannot_share"))

    immunoglobulin = sum(
        upper(counts) for gene, counts in by_symbol.items() if gene in IMMUNOGLOBULIN_LOCI
    )
    return {
        "build": build,
        "input": str(path),
        "input_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "cache": str(cache),
        "cache_digest": digest(cache),
        "screened_events": len(events),
        "genes": len(genes),
        "genes_without_model": sum(m is None for m in model.values()),
        "missing_model": dict(missing),
        "unresolved_retired_symbols": dict(sorted(unresolved.items())),
        "blind_spot": {
            "events": sum(verdicts.values()),
            "verdicts": dict(sorted(verdicts.items())),
            "shares": verdicts["shares: overlap with cached Pfam set"],
            "upper_bound_could_share": upper(verdicts),
            "upper_bound_immunoglobulin_loci": immunoglobulin,
            "upper_bound_other_symbols": upper(verdicts) - immunoglobulin,
            "by_symbol": {gene: dict(sorted(c.items())) for gene, c in sorted(by_symbol.items())},
            "retired_pfam_source": {
                gene: {
                    "pfam": sorted(pfam) if pfam is not None else None,
                    "from": where,
                    "unusable_records": examined,
                }
                for gene, (pfam, where, examined) in sorted(retired_pfam.items())
            },
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("cohorts", nargs="*", default=list(RUNS))
    args = parser.parse_args()
    result: dict[str, Any] = {
        "cross_caches": {str(d): digest(d) for d in CROSS_CACHES if d.is_dir()},
    }
    for cohort in args.cohorts:
        result[cohort] = replay(cohort)
        print(cohort, json.dumps(result[cohort]["missing_model"]), flush=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
