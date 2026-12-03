"""Assemble runs/screen_coverage_fixes_2026-11-30 from the before/after work dir.

    python -I scripts/screen_coverage_report.py

Reads ``runs/.coverage_fixes_work`` (screens, comparisons, flag and sequence
passes; see the run's REPORT.md for the commands) and writes the committed
outputs plus ``report_tables.md``. Every number in the tables is computed here
from those files.
"""

from __future__ import annotations

import csv
import gzip
import json
import shutil
import sys
from collections import Counter
from pathlib import Path
from typing import Any

from cfh.ingestion.open_fusion_tables import SCHEMA
from cfh.mapping.gene_aliases import current_gene_id, current_symbol
from cfh.mapping.junction_event import known_family

csv.field_size_limit(sys.maxsize)
WORK = Path("runs/.coverage_fixes_work")
OUT = Path("runs/screen_coverage_fixes_2026-11-30")
PILOT = Path("runs/domain_screen_pilot_2026-11-10")
PCAWG = Path("runs/pcawg_tcga_sv_screen_2026-11-13")
RNA = ("target_starfusion", "target_consolidated", "depmap_22q2", "tcga_gtex")
COHORTS = ("msk_impact_50k_2026", *RNA, "pcawg_tcga_sv")
BUILD = {"msk_impact_50k_2026": "GRCh37", "pcawg_tcga_sv": "GRCh37", **{c: "GRCh38" for c in RNA}}
SHARED_EXON = "shared cluster exon"
R0 = WORK / "r0_committed/runs/screen_coverage_fixes_2026-11-30"
"""This run as committed at the reviewed PR head 96f9b65 (before review round 1)."""


def gz_copy(source: Path, target: Path) -> None:
    with open(source, "rb") as raw, gzip.GzipFile(target, "wb", mtime=0) as packed:
        shutil.copyfileobj(raw, packed)


def read_tsv(path: Path) -> list[dict[str, str]]:
    opener: Any = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def alias_resolved(build: str) -> set[str]:
    """Retired symbols Genome Nexus 404'd as given and resolved under the current symbol."""
    directory = WORK / "cache" / build / "genome_nexus_canonical_transcripts_mskcc" / build
    if build == "GRCh37":
        # MSK used the screen cache; PCAWG its own transcript cache.
        directories = [
            directory,
            Path("runs/.pcawg_tcga_sv_work/transcripts_GRCh37")
            / "genome_nexus_canonical_transcripts_mskcc"
            / "GRCh37",
        ]
    else:
        directories = [directory]
    resolved = set()
    for folder in directories:
        for marker in folder.glob("*.notfound"):
            gene = marker.stem
            current = current_symbol(gene)
            payload = folder / f"{current.upper()}.json" if current else None
            if payload is None or not payload.exists():
                continue
            # The screen's identity check: the payload's gene is HGNC's for the symbol.
            gene_id = (json.loads(payload.read_text()).get("geneId") or "").split(".")[0]
            if gene_id and gene_id == current_gene_id(gene):
                resolved.add(gene)
    return resolved


def input_alias_events(cohort: str) -> dict[str, Any]:
    """Input events with a partner resolved only through the alias map."""
    resolved = alias_resolved(BUILD[cohort])
    if cohort in RNA:
        path = Path("runs/.domain_screen_pilot_work/normalized") / f"{cohort}.tsv"
        with path.open(newline="") as handle:
            reader = csv.reader(handle, delimiter="\t")
            header = next(reader)
            assert tuple(header) == SCHEMA
            five, three = header.index("gene_5p"), header.index("gene_3p")
            pairs = [(row[five], row[three]) for row in reader]
    elif cohort == "pcawg_tcga_sv":
        rows = read_tsv(PCAWG / "domain_screen.tsv.gz")
        pairs = [(row["five_prime_gene"], row["three_prime_gene"]) for row in rows]
    else:
        from cfh.ingestion.archive_reader import load_sv_dataframe

        frame = load_sv_dataframe(
            Path("runs/.domain_screen_pilot_work/dl_msk/msk_impact_50k_2026.tar.gz")
        )
        pairs = list(zip(frame["Site1_Hugo_Symbol"], frame["Site2_Hugo_Symbol"]))
    hits = Counter(
        gene for pair in pairs for gene in set(pair) if isinstance(gene, str) and gene in resolved
    )
    return {
        "input_rows_with_alias_resolved_partner": sum(
            any(isinstance(g, str) and g in resolved for g in pair) for pair in pairs
        ),
        "alias_resolved_symbols": dict(hits.most_common()),
    }


def merged_json(paths: list[Path]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for path in paths:
        out.update(json.loads(path.read_text()))
    return out


def cluster_breakdown(rows: list[dict[str, str]]) -> Counter[str]:
    """Outcomes of validated named-site rows (rejected transcripts are audited apart)."""
    named = Counter()
    for row in rows:
        if not known_family(row) or "named_site" not in (
            row.get("five_prime_breakpoint_assignment"),
            row.get("three_prime_breakpoint_assignment"),
        ):
            continue
        reason = row.get("class_reason") or ""
        if row["reconstitution_class"] == "no_transcript_model" and SHARED_EXON in reason:
            named["not_assessed: shared cluster exon"] += 1
        else:
            named[row["reconstitution_class"]] += 1
    return named


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "changed_rows").mkdir(exist_ok=True)
    after_paths = {c: WORK / "after" / c / "domain_screen.tsv" for c in COHORTS if c in RNA}
    after_paths["msk_impact_50k_2026"] = WORK / "after/msk_impact_50k_2026/domain_screen.tsv"
    for cohort, path in after_paths.items():
        gz_copy(path, OUT / f"{cohort}.domain_screen.tsv.gz")
        shutil.copy(path.with_name("domain_screen_summary.json"), OUT / f"{cohort}.summary.json")
    shutil.copy(
        WORK / "before/msk_impact_50k_2026/domain_screen_summary.json",
        OUT / "msk_impact_50k_2026.before_summary.json",
    )
    comparison = merged_json(
        [WORK / d / "before_after.json" for d in ("cmp_dna", "cmp_rna3", "cmp_tcga")]
    )
    for directory in ("cmp_dna", "cmp_rna3", "cmp_tcga"):
        for path in (WORK / directory).glob("*.changed_rows.tsv.gz"):
            shutil.copy(path, OUT / "changed_rows" / path.name)

    after_rows = {c: read_tsv(after_paths[c]) for c in after_paths}
    after_rows["pcawg_tcga_sv"] = read_tsv(PCAWG / "domain_screen.tsv.gz")
    for cohort in COHORTS:
        entry = comparison[cohort]
        entry["defects"]["1_cluster"]["named_site_rows_by_outcome"] = dict(
            cluster_breakdown(after_rows[cohort]).most_common()
        )
        entry["defects"]["5_aliases"].update(input_alias_events(cohort))
        summary = (
            json.loads((OUT / f"{cohort}.summary.json").read_text())
            if cohort != "pcawg_tcga_sv"
            else json.loads((PCAWG / "summary.json").read_text())["screen"]
        )
        entry["defects"]["5_aliases"]["unresolved_retired_symbols"] = summary.get(
            "unresolved_retired_symbols", {}
        )
        entry["defects"]["5_aliases"]["events_with_unresolved_retired_symbol"] = summary.get(
            "events_with_unresolved_retired_symbol", 0
        )
    (OUT / "before_after.json").write_text(json.dumps(comparison, indent=2, sort_keys=True) + "\n")

    flagged = []
    for directory in ("flags_rna3", "flags_tcga"):
        flagged += read_tsv(WORK / directory / "recovered_rows_flagged.tsv.gz")
    columns = list(dict.fromkeys(column for row in flagged for column in row))
    with gzip.GzipFile(OUT / "recovered_rows_flagged.tsv.gz", "wb", mtime=0) as raw:
        with open_text(raw) as handle:
            writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(flagged)
    flag_summary = merged_json(
        [WORK / d / "recovered_rows_flag_summary.json" for d in ("flags_rna3", "flags_tcga")]
    )
    (OUT / "recovered_rows_flag_summary.json").write_text(
        json.dumps(flag_summary, indent=2, sort_keys=True) + "\n"
    )
    for source, target in (
        ("seq_recovered", "sequence_recovered_rows"),
        ("seq_baseline_retired", "sequence_baseline_retired_symbols"),
    ):
        (OUT / target).mkdir(exist_ok=True)
        for name in (
            "chimera_records.json.gz",
            "domain_function_metrics.tsv.gz",
            "tier_counts.json",
            "run_manifest.json",
        ):
            shutil.copy(WORK / source / name, OUT / target / name)
    shutil.copy(WORK / "rebuild_baseline.json", OUT / "rebuild_baseline_records.json")

    old = {
        r["record_id"]: r
        for r in read_tsv(
            Path("runs/domain_function_seq_2026-11-11/domain_function_metrics.tsv.gz")
        )
    }
    rescored = read_tsv(OUT / "sequence_baseline_retired_symbols/domain_function_metrics.tsv.gz")
    recovered = read_tsv(OUT / "sequence_recovered_rows/domain_function_metrics.tsv.gz")
    assert all(row["record_id"] in old for row in rescored)
    # One final tier per record: baseline, overridden by any re-score. A recovered
    # row can rebuild a chimera the baseline already had (it then adds support).
    final = {record_id: row["tier"] for record_id, row in old.items()}
    for row in [*rescored, *recovered]:
        final[row["record_id"]] = row["tier"]
    tiers_before = Counter(row["tier"] for row in old.values())
    tiers_after = Counter(final.values())
    existing = [row for row in recovered if row["record_id"] in old]
    tiers = {
        "baseline_records": dict(tiers_before),
        "baseline_records_rescored": dict(
            Counter(f"{old[r['record_id']]['tier']} -> {r['tier']}" for r in rescored)
        ),
        "new_records_from_recovered_rows": dict(
            Counter(row["tier"] for row in recovered if row["record_id"] not in old)
        ),
        "existing_records_gaining_recovered_rows": {
            row["fusions"]: f"{old[row['record_id']]['tier']} -> {row['tier']}" for row in existing
        },
        "after_records": dict(tiers_after),
        "rebuild": json.loads((OUT / "rebuild_baseline_records.json").read_text())[
            "rebuild_problems"
        ],
    }
    (OUT / "sequence_tier_before_after.json").write_text(
        json.dumps(tiers, indent=2, sort_keys=True) + "\n"
    )
    text = tables(comparison, flag_summary, tiers)
    if R0.is_dir():
        text += round_one(comparison, flag_summary, tiers)
    (OUT / "report_tables.md").write_text(text)
    print(f"wrote {OUT}")


def open_text(raw: Any) -> Any:
    import io

    return io.TextIOWrapper(raw, newline="")


def arrow(before: dict[str, int], after: dict[str, int], name: str) -> str:
    return f"{before.get(name, 0):,} → {after.get(name, 0):,}"


def tables(comparison: dict[str, Any], flags: dict[str, Any], tiers: dict[str, Any]) -> str:
    cohorts = list(COHORTS)
    head = "| Measure | " + " | ".join(cohorts) + " |\n|---|" + "---:|" * len(cohorts) + "\n"

    def line(label: str, values: list[Any]) -> str:
        return (
            f"| {label} | "
            + " | ".join(f"{v:,}" if isinstance(v, int) else str(v) for v in values)
            + " |\n"
        )

    d = {c: comparison[c]["defects"] for c in cohorts}
    out = "## Recovered rows per defect\n\n" + head
    out += line(
        "1. ambiguous-breakpoint rows before",
        [d[c]["1_cluster"]["before_ambiguous_breakpoint_rows"] for c in cohorts],
    )
    out += line(
        "1. ambiguous-breakpoint rows after",
        [d[c]["1_cluster"]["after_ambiguous_breakpoint_rows"] for c in cohorts],
    )
    out += line(
        "1. rows resolved by named site (validated rows)",
        [d[c]["1_cluster"]["after_rows_with_a_named_site_breakpoint"] for c in cohorts],
    )
    for outcome in (
        "not_assessed: shared cluster exon",
        "no_transcript_model",
        "not_split_on_both",
        "clean_reconstitution",
    ):
        out += line(
            f"1. … named-site rows now {outcome}",
            [d[c]["1_cluster"]["named_site_rows_by_outcome"].get(outcome, 0) for c in cohorts],
        )
    out += line(
        "1. partner breakpoints whose names contradict positions (validated rows)",
        [
            d[c]["1_cluster"]["partner_breakpoint_assignments"].get(
                "ambiguous_inconsistent_names", 0
            )
            for c in cohorts
        ],
    )
    out += line(
        "1. pre-validation audit: named-site rows with a rejected transcript (not resolved)",
        [d[c]["1_cluster"]["rejected_rows_with_a_named_site_breakpoint"] for c in cohorts],
    )
    out += line(
        "1. pre-validation audit: contradicting partner breakpoints on rejected rows",
        [
            d[c]["1_cluster"]["rejected_partner_breakpoint_assignments"].get(
                "ambiguous_inconsistent_names", 0
            )
            for c in cohorts
        ],
    )
    out += line(
        "2. out_of_frame rows in frame under alt. convention (before)",
        [d[c]["2_frame"]["before_out_of_frame_alt_in_frame"] for c in cohorts],
    )
    out += line(
        "2. frame_convention_dependent (after)",
        [d[c]["2_frame"]["after_frame_convention_dependent"] for c in cohorts],
    )
    out += line("2. out_of_frame (after)", [d[c]["2_frame"]["after_out_of_frame"] for c in cohorts])
    out += line(
        "3. … under the default convention",
        [d[c]["3_snap"].get("after_snapped_rows_default", 0) for c in cohorts],
    )
    out += line(
        "3. … under the alternative convention",
        [d[c]["3_snap"].get("after_snapped_rows_alternative", 0) for c in cohorts],
    )
    out += line(
        "3. rows snapped ≤3 nt onto a splice site (either convention)",
        [d[c]["3_snap"]["after_snapped_rows"] for c in cohorts],
    )
    out += line(
        "4. mid_exon_dna rows before",
        [d[c]["4_rna_mechanism"]["before_mid_exon_dna"] for c in cohorts],
    )
    out += line(
        "4. mid_exon_dna → splice_mediated",
        [
            d[c]["4_rna_mechanism"]["mechanism_moves"].get("mid_exon_dna -> splice_mediated", 0)
            for c in cohorts
        ],
    )
    out += line(
        "4. … of which class changed (all by fix 2)",
        [
            d[c]["4_rna_mechanism"]["mechanism_moves_with_class_change"].get(
                "mid_exon_dna -> splice_mediated", 0
            )
            for c in cohorts
        ],
    )
    out += line(
        "5. input rows with an alias-resolved partner",
        [d[c]["5_aliases"]["input_rows_with_alias_resolved_partner"] for c in cohorts],
    )
    out += line(
        "5. retained rows with an alias-resolved partner",
        [d[c]["5_aliases"]["after_rows_with_a_retired_symbol_partner"] for c in cohorts],
    )
    out += line(
        "5. events whose retired symbol resolves under neither name",
        [d[c]["5_aliases"]["events_with_unresolved_retired_symbol"] for c in cohorts],
    )

    out += (
        "\n## Class counts (all retained rows: every class but no_shared_family), "
        "before → after\n\nRetained rows include not_assessed rows (no_transcript_model: "
        "missing, ambiguous or rejected transcript models), so this is not the shared-family "
        "set; the validated shared-family rows are counted on the last line.\n\n" + head
    )
    classes = sorted(
        {
            k
            for c in cohorts
            for k in (*comparison[c]["class_counts_before"], *comparison[c]["class_counts_after"])
        }
    )
    for name in classes:
        out += line(
            name,
            [
                arrow(
                    comparison[c]["class_counts_before"], comparison[c]["class_counts_after"], name
                )
                for c in cohorts
            ],
        )
    out += line(
        "rows",
        [f"{comparison[c]['before_rows']:,} → {comparison[c]['after_rows']:,}" for c in cohorts],
    )
    out += line(
        "validated shared-family rows (Pfam family, transcript not rejected)",
        [
            f"{comparison[c]['validated_family_rows_before']:,} → "
            f"{comparison[c]['validated_family_rows_after']:,}"
            for c in cohorts
        ],
    )

    out += "\n## Every class transition\n\n| Cohort | Transition | Rows |\n|---|---|---:|\n"
    for c in cohorts:
        for move, n in sorted(comparison[c]["class_transitions"].items(), key=lambda kv: -kv[1]):
            out += f"| {c} | {move} | {n:,} |\n"

    out += "\n## Artefact flags on recovered translated rows (pilot strict test)\n\n"
    out += "| Cohort | Rows assessed | Strict | Strict and clean | Strict fusions |\n"
    out += "|---|---:|---:|---:|---|\n"
    for c, v in sorted(flags.items()):
        fusions = ", ".join(v["strict_fusions"]) or "—"
        out += (
            f"| {c} | {v['rows']:,} | {v['strict_rows']} | {v['strict_clean_rows']} | {fusions} |\n"
        )

    out += "\n## Sequence tiers (records), before → after\n\n"
    out += "| Tier | Before | After |\n|---|---:|---:|\n"
    for tier in ("likely_intact", "uncertain", "likely_broken", "not_assessed"):
        before = tiers["baseline_records"].get(tier, 0)
        after = tiers["after_records"].get(tier, 0)
        out += f"| {tier} | {before:,} | {after:,} |\n"
    out += f"\nRescored baseline records: {tiers['baseline_records_rescored']}. "
    out += f"New records from recovered rows: {tiers['new_records_from_recovered_rows']}. "
    out += f"Existing records gaining rows: {tiers['existing_records_gaining_recovered_rows']}. "
    out += f"Rows not rebuilt (counted not_assessed): {tiers['rebuild']}.\n"
    return out


def round_one(comparison: dict[str, Any], flags: dict[str, Any], tiers: dict[str, Any]) -> str:
    """What moved between the reviewed PR head (96f9b65) and this run."""
    old = json.loads((R0 / "before_after.json").read_text())
    old_flags = json.loads((R0 / "recovered_rows_flag_summary.json").read_text())
    old_tiers = json.loads((R0 / "sequence_tier_before_after.json").read_text())
    out = "\n## Review round 1: PR head 96f9b65 → this run\n\n"
    out += "| Cohort | Measure | 96f9b65 | Now |\n|---|---|---:|---:|\n"
    for cohort in COHORTS:
        a, b = old[cohort], comparison[cohort]
        for name in sorted(set(a["class_counts_after"]) | set(b["class_counts_after"])):
            x, y = a["class_counts_after"].get(name, 0), b["class_counts_after"].get(name, 0)
            if x != y:
                out += f"| {cohort} | class {name} | {x:,} | {y:,} |\n"
        snaps = (
            a["defects"]["3_snap"]["after_snapped_rows"],
            b["defects"]["3_snap"]["after_snapped_rows"],
        )
        if snaps[0] != snaps[1]:
            out += (
                f"| {cohort} | rows snapped (either convention) | {snaps[0]:,} | {snaps[1]:,} |\n"
            )
        moved = b["defects"]["4_rna_mechanism"]["mechanism_moves"].get(
            "mid_exon_dna -> splice_mediated", 0
        )
        was = a["defects"]["4_rna_mechanism"]["mechanism_moves"].get(
            "mid_exon_dna -> splice_mediated", 0
        )
        if moved != was:
            out += f"| {cohort} | mid_exon_dna → splice_mediated | {was:,} | {moved:,} |\n"
    for cohort in sorted(set(old_flags) | set(flags)):
        for measure in ("rows", "strict_rows", "strict_clean_rows"):
            x = old_flags.get(cohort, {}).get(measure, 0)
            y = flags.get(cohort, {}).get(measure, 0)
            if x != y:
                out += f"| {cohort} | recovered rows: {measure} | {x:,} | {y:,} |\n"
    for tier in ("likely_intact", "uncertain", "likely_broken", "not_assessed"):
        x = old_tiers["after_records"].get(tier, 0)
        y = tiers["after_records"].get(tier, 0)
        if x != y:
            out += f"| all | sequence records {tier} | {x:,} | {y:,} |\n"
    return out


if __name__ == "__main__":
    main()
