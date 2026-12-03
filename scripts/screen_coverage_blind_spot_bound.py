"""Offline replay of the round-5 missing-model and retired-symbol blind spot.

For each cohort, rebuild the exact screened event set (same ingestion,
normalisation and ``is_screenable_fusion`` as ``screen_cohort``) and resolve
every gene through the run's own Genome Nexus cache with a client that raises
on any network call. Writes, per cohort:

- ``missing_model``: events with a partner that has no transcript model (what
  the round-5 fix moves from ``no_shared_family`` to ``no_transcript_model``);
- ``blind_spot``: for events whose retired symbol resolves under neither name,
  whether the two genes could share a Pfam family. The partner's Pfam set comes
  from the run's cache; the retired gene's from any other local Genome Nexus
  cache (Pfam is a protein property, build-independent). An event is "cannot
  share" when the partner has no Pfam domain or no overlap with the cached set,
  "shares" on an overlap, and otherwise counts in the upper bound.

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


def cross_cache_pfam(*names: str) -> tuple[set[str] | None, str | None]:
    for directory in CROSS_CACHES:
        for name in names:
            path = directory / f"{name.upper()}.json"
            if path.exists():
                payload = json.loads(path.read_text())
                domains = payload.get("pfamDomains") or []
                found = {d["pfamDomainId"] for d in domains if d.get("pfamDomainId")}
                return found, f"{directory}/{path.name}"
    return None, None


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
            pfam, _ = retired_pfam[retired]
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
                gene: {"pfam": sorted(pfam) if pfam is not None else None, "from": where}
                for gene, (pfam, where) in sorted(retired_pfam.items())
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
