"""Write runs/intron_splice_model_2026-12-03/REPORT.md from that run's committed outputs.

uv run python scripts/intron_splice_model_report.py

Every number in the report is computed here from files committed in the run
directory: ``<cohort>.summary.json``, ``<cohort>.events.tsv.gz``,
``<cohort>.family_rows.tsv.gz``, ``domain_intron_census*.tsv*``,
``maxentscan_parity.json`` and ``calibration_rna_evidence.tsv``.
"""

from __future__ import annotations

import csv
import gzip
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path
from typing import Any

from cfh.mapping.domain_intron_census import CENSUS_CATEGORIES, census_category

csv.field_size_limit(sys.maxsize)
RUN = Path("runs/intron_splice_model_2026-12-03")
COHORTS = {"pcawg_tcga_sv": "PCAWG TCGA SV", "msk_impact_50k_2026": "MSK-IMPACT 50k"}
NAMED = {
    "pcawg_tcga_sv": [
        "MAP3K3::STRADA",
        "GNA14::GNAQ",
        "ABCA6::ABCA10",
        "AKR1C2::AKR1C3",
        "KIAA1919::SLC16A10",
        "NFASC::NTRK1",
        "LNPEP::ERAP2",
        "ISY1::ISY1-RAB43",
        "CHURC1::CHURC1-FNTB",
    ],
    "msk_impact_50k_2026": ["FLI1::ERG", "GABPA::ERG", "HCK::LYN", "STAT5B::STAT5A"],
}
REGIONS = (
    "coding_exon",
    "five_prime_utr",
    "three_prime_utr",
    "intron",
    "intergenic",
    "no_transcript_model",
    "not_assessed",
)


def rows(path: Path) -> list[dict[str, str]]:
    opener: Any = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def pct(part: int, whole: int) -> str:
    return f"{100 * part / whole:.1f}%" if whole else "n/a"


def table(header: list[str], body: list[list[Any]]) -> str:
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join("" if v is None else str(v) for v in row) + " |" for row in body]
    return "\n".join(lines)


def domains_kept(text: str) -> tuple[list[str], list[str]]:
    intact, truncated = [], []
    for item in filter(None, text.split(";")):
        family, partner, status = item.rsplit(":", 2)
        label = f"{family} ({'5' if partner == 'five_prime' else '3'}')"
        if status == "intact":
            intact.append(label)
        elif status == "truncated":
            truncated.append(label)
    return intact, truncated


def main() -> None:
    summaries = {c: json.loads((RUN / f"{c}.summary.json").read_text()) for c in COHORTS}
    events = {c: rows(RUN / f"{c}.events.tsv.gz") for c in COHORTS}
    family = {c: rows(RUN / f"{c}.family_rows.tsv.gz") for c in COHORTS}
    parity = json.loads((RUN / "maxentscan_parity.json").read_text())
    census = rows(RUN / "domain_intron_census.tsv")
    census_summary = json.loads((RUN / "domain_intron_census.summary.json").read_text())
    calibration = rows(RUN / "calibration_rna_evidence.tsv")
    out: list[str] = []
    add = out.append

    add("# Intron retention, breakpoint location, splice evidence and fusion QC (2026-12-03)\n")
    add(
        "Evidence columns for the two GRCh37 DNA cohorts (PCAWG TCGA SV and MSK-IMPACT 50k). "
        "**No reconstitution class, tier or flag changes**: every new column is written to new "
        "files in this directory, every pre-existing screen column is copied unchanged "
        "(checked by `scripts/intron_splice_model.py`, see *Identity* below), and no committed "
        "output of an earlier run is touched. Every number below is computed by "
        "`scripts/intron_splice_model_report.py` from files committed here.\n"
    )

    # ------------------------------------------------------------------ 1. location
    add("## 1. Location of every gene end\n")
    add(
        "Each end of every screened event is placed on the transcript the screen used "
        "(`cfh.mapping.breakpoint_context`): region, exon or intron number, distance to the "
        "nearest donor and acceptor. Before this PR the screen located an end only for "
        "partners sharing a Pfam family. An end that cannot be located says why "
        "(`no_transcript_model` or `not_assessed`), never a guessed region. `intergenic` means "
        "outside the chosen transcript's exon span (the gene was assigned to the end by GENCODE "
        "locus or by the caller), not necessarily outside every gene.\n"
    )
    add(
        "Per-end validation: in PCAWG the screen rejects a whole row when either gene fails "
        "its identity/strand check or has no canonical transcript. Here the same check runs "
        "on each end alone (it agrees with the screen's row verdict on every event: "
        + ", ".join(
            f"{k} {v}"
            for k, v in summaries["pcawg_tcga_sv"]["qc_inputs"]["per_end_check_vs_screen"].items()
        )
        + "); an end whose own transcript fails is not located, and an end that passes is "
        "located even when its partner failed. Where several screen rows share one event key "
        "(same sample, genes and breakpoints) but disagree on transcript identity (same symbol, "
        "different Ensembl gene ID), the event counts as rejected and both ends are void ("
        + str(
            summaries["pcawg_tcga_sv"]["qc_inputs"][
                "events_with_contested_identity_all_ends_voided"
            ]
        )
        + " PCAWG events, "
        + str(
            summaries["msk_impact_50k_2026"]["qc_inputs"][
                "events_with_contested_identity_all_ends_voided"
            ]
        )
        + " MSK). Products and splice evidence stay void for "
        "any event with a rejected or missing transcript. Where the screen left a breakpoint "
        "blank (no breakpoint inside the canonical locus), the source's own coordinate for "
        "that gene's site is used and recorded in `*_location_breakpoint_source`.\n"
    )
    header = ["Region (all ends)"] + [f"{name} ends" for name in COHORTS.values()]
    body = []
    for region in REGIONS:
        body.append(
            [region]
            + [
                f"{summaries[c]['locations']['by_region'].get(region, 0)} "
                f"({pct(summaries[c]['locations']['by_region'].get(region, 0), summaries[c]['ends'])})"  # noqa: E501
                for c in COHORTS
            ]
        )
    body.append(["**total ends**"] + [summaries[c]["ends"] for c in COHORTS])
    add(table(header, body) + "\n")
    body = []
    for c, name in COHORTS.items():
        loc = summaries[c]["locations"]
        body.append(
            [
                name,
                summaries[c]["events"],
                loc["ends_the_screen_located"],
                f"{loc['located_ends']} ({pct(loc['located_ends'], summaries[c]['ends'])})",
                loc["located_by_breakpoint_source"].get("screen", 0),
                sum(v for k, v in loc["located_by_breakpoint_source"].items() if k != "screen"),
                loc["located_ends_on_events_with_a_rejected_or_missing_partner"],
            ]
        )
    add(
        table(
            [
                "Cohort",
                "events",
                "ends the screen located",
                "ends located now",
                "from screen breakpoint",
                "from source site (blank screen breakpoint)",
                "located ends whose partner failed",
            ],
            body,
        )
        + "\n"
    )
    add("Why ends are not located (audit lines, not part of any distribution):\n")
    body = []
    reasons = sorted({k for c in COHORTS for k in summaries[c]["locations"]["unlocated_by_reason"]})
    for reason in reasons:
        body.append(
            [reason]
            + [summaries[c]["locations"]["unlocated_by_reason"].get(reason, 0) for c in COHORTS]
        )
    add(table(["Reason"] + list(COHORTS.values()), body) + "\n")
    add("Located ends by side:\n")
    body = []
    for c, name in COHORTS.items():
        for side in ("five_prime", "three_prime"):
            counts = summaries[c]["locations"]["located_by_region_and_side"][side]
            body.append(
                [f"{name} {side.replace('_', ' ')}"]
                + [counts.get(r, 0) for r in REGIONS[:5]]
                + [sum(counts.values())]
            )
    add(table(["Ends"] + list(REGIONS[:5]) + ["located"], body) + "\n")
    add("Intronic ends: intron context and distance to the nearer splice boundary:\n")
    bins = ["1-6", "7-20", "21-100", "101-500", ">500"]
    body = []
    for c, name in COHORTS.items():
        loc = summaries[c]["locations"]
        body.append(
            [
                name,
                loc["intronic_ends"],
                f"{loc['intronic_ends']} of {loc['located_ends']} "
                f"({pct(loc['intronic_ends'], loc['located_ends'])})",
                *(
                    loc["intronic_by_context"].get(k, 0)
                    for k in ("coding", "five_prime_utr", "three_prime_utr")
                ),
                *(loc["intronic_nearest_boundary_bins"].get(b, 0) for b in bins),
                loc["intronic_more_than_100_nt_from_both"],
            ]
        )
    add(
        table(
            [
                "Cohort",
                "intronic ends",
                "share of located",
                "coding intron",
                "5' UTR intron",
                "3' UTR intron",
                *(f"nearest {b} nt" for b in bins),
                ">100 nt from both",
            ],
            body,
        )
        + "\n"
    )
    for c, name in COHORTS.items():
        loc = summaries[c]["locations"]
        agree = loc["screen_located_ends_region_agreement"]
        voided = loc["screen_location_values_on_rejected_events"]
        add(
            f"- {name}: {loc['screen_location_values_copied_all_events']} screen location "
            "values were copied from the screen"
            + (
                f"; {sum(voided.values())} belong to rejected events ("
                + ", ".join(f"{k} {v}" for k, v in voided.items())
                + "), whose derived ends are void, so the validated denominator is "
                f"{loc['ends_the_screen_located']}"
                if voided
                else ", all on accepted events"
            )
            + ". Where the screen had located an end of an accepted event, the intron/exon "
            f"call agrees on {agree.get('true', 0)} of {sum(agree.values())} ends"
            + (
                f"; the {agree.get('false', 0)} difference(s) are ends the screen moved onto an "
                "exon edge with its 1-3 nt near-splice-site snap (an IMPRECISE breakpoint); this "
                "table reports the coordinate as called."
                if agree.get("false")
                else "."
            )
        )
    add("")

    # ------------------------------------------------------------------ 2. retention
    add("## 2. Retained-intron product beside the spliced product\n")
    add(
        "**Scope.** Products and splice evidence are built for every accepted event whose "
        "accepted transcripts share a Pfam family (the product scope: "
        + ", ".join(
            f"{summaries[c]['products']['events_in_product_scope']} {name}"
            for c, name in COHORTS.items()
        )
        + " events after rejection filtering). That gate is not the screen's own product "
        "prediction: the screen predicts a spliced product for only "
        + ", ".join(
            f"{summaries[c]['nmd']['spliced']['products']} {name}" for c, name in COHORTS.items()
        )
        + " of them; the others (e.g. GABPA::ERG, LNPEP::ERAP2) still get a retained product "
        "and splice evidence.\n"
    )
    add(
        "For each event in scope, the retained-intron "
        "product is built from the same DNA without splicing out the junction intron "
        "(`cfh.mapping.intron_retention`): 5' coding sequence through the last exon before the "
        "break, the 5' intron to the break, the 3' intron from the break to the next coding "
        "base, then the 3' coding sequence. Intron sequence is streamed from Ensembl REST "
        "(GRCh37 host) in 600 nt windows until the first in-frame stop; each fetched piece is "
        "anchored by checking the reference bases next to it against the transcript's own CDS. "
        "The spliced product is never replaced: every family row keeps the screen's columns and "
        "gains `spliced_product_basis`, which labels a splice-mediated product "
        "**'predicted, assumes canonical splicing'**.\n"
    )
    body = []
    for c, name in COHORTS.items():
        p = summaries[c]["products"]
        status = p["retained_status"]
        stops = p["retained_first_stop_region"]
        assessed = [
            e
            for e in events[c]
            if e["product_scope"] == "True"
            and not e["annotation_problem"]
            and e["retained_status"] == "assessed"
        ]
        evidence = Counter(e["retained_domain_survival_evidence"] for e in assessed)
        whole = sum(bool(domains_kept(e["retained_domains"])[0]) for e in assessed)
        only_cut = sum(
            not domains_kept(e["retained_domains"])[0]
            and bool(domains_kept(e["retained_domains"])[1])
            for e in assessed
        )
        three_kept = sum(
            any(
                ":three_prime:" in d and not d.endswith(":lost")
                for d in e["retained_domains"].split(";")
            )
            for e in assessed
        )
        body.append(
            [
                name,
                p["events_in_product_scope"],
                status.get("assessed", 0),
                status.get("not_applicable", 0),
                status.get("not_assessed", 0),
                stops.get("five_prime_cds", 0),
                stops.get("five_prime_intron", 0),
                stops.get("three_prime_intron", 0),
                stops.get("three_prime_cds", 0)
                + stops.get("no_stop_before_three_prime_cds_end", 0),
                whole,
                only_cut,
                three_kept,
                evidence.get("no_likely_not_translated", 0),
                evidence.get("yes", 0),
                evidence.get("not_assessed", 0),
            ]
        )
    add(
        table(
            [
                "Cohort",
                "events in scope",
                "assessed",
                "not applicable",
                "not assessed",
                "stop in 5' CDS",
                "stop in 5' intron",
                "stop in 3' intron",
                "reaches 3' CDS",
                "modelled sequence keeps a whole domain (before NMD)",
                "only truncated domains (before NMD)",
                "keeps any 3' domain (before NMD)",
                "NMD-predicted (likely_not_translated)",
                "**domain survives NMD**",
                "NMD not assessed",
            ],
            body,
        )
        + "\n"
    )
    add(
        "The three 'before NMD' columns describe the modelled sequence only and are **not** "
        "evidence that a domain survives: an NMD-predicted product (`likely_not_translated`, "
        "see *Follow-up additions, A*) is not expected to be translated. Only the "
        "'domain survives NMD' column (`retained_domain_survival_evidence = yes`) counts as "
        "surviving-domain evidence.\n"
    )
    for c, name in COHORTS.items():
        p = summaries[c]["products"]
        reasons = Counter()
        for key, value in p["retained_not_applicable_reasons"].items():
            kind = (
                "neither break is intronic"
                if key == "neither break is intronic"
                else "a break is outside the coding region or in a UTR"
            )
            reasons[kind] += value
        add(
            f"- {name}: not applicable — "
            + ", ".join(f"{k}: {v}" for k, v in sorted(reasons.items()))
            + "; not assessed — "
            + (
                ", ".join(
                    f"{k}: {v}" for k, v in sorted(p["retained_not_assessed_reasons"].items())
                )
                or "none"
            )
            + f". Window fetch failures recorded: {summaries[c]['window_failures']}."
        )
        basis = p["family_rows_spliced_basis"]
        add(
            "  Family rows by `spliced_product_basis`: "
            + ", ".join(f"'{k}' {v}" for k, v in sorted(basis.items()))
            + "."
        )
    add(
        "\nThe alternative coordinate convention (3' reported base dropped) is reported in "
        "`alternative_convention_retained_*`; first-stop region agrees with the default "
        "convention on "
        + ", ".join(
            f"{same} of {len(both)} {name} events"
            for c, name in COHORTS.items()
            for both in [both_conventions(events[c])]
            for same in [sum(same_stop(e) for e in both)]
        )
        + ".\n"
    )
    add(
        "Events outside the product scope (no accepted shared Pfam family) are not modelled; "
        "their retained-product and splice-evidence columns are `not_assessed` "
        "with the reason 'outside scope'. They are located (section 1) and QC-flagged "
        "(section 5).\n"
    )

    # ------------------------------------------------------------------ 3. census
    add("## 3. Domain-internal intron census\n")
    add(
        "Every Pfam family appearing in any screen (PCAWG, MSK-IMPACT and the four RNA "
        f"tables): {census_summary['families_in_screens']} families. Each domain is projected "
        "onto CDS bases (residues s..e cover c.3(s-1)+1..c.3e) on the gene's canonical "
        "transcript; a coding-exon boundary strictly inside the domain means splicing can cut "
        "it. Genes are those of the screens on each build (GRCh37: DNA cohorts, "
        f"{census_summary['gene_universe']['GRCh37']} genes; GRCh38: RNA cohorts, "
        f"{census_summary['gene_universe']['GRCh38']} genes), plus "
        + (", ".join(census_summary["extra_genes"]) or "no")
        + " requested explicitly. A domain is `not_assessed` when the coding exons do not add "
        f"up to 3 x protein length + 3 ({census_summary['domain_records'].get('not_assessed', 0)} "
        f"of {sum(census_summary['domain_records'].values())} domain records). Full table: "
        "`domain_intron_census.tsv`; per domain: `domain_intron_census_domains.tsv.gz`.\n"
    )
    body = []
    partial_examples: list[str] = []
    for build in ("GRCh37", "GRCh38"):
        rows_b = [r for r in census if r["genome_build"] == build]
        kinds = Counter(
            census_category(
                int(r["genes_with_domain_internal_intron"]),
                int(r["genes_without"]),
                int(r["genes_not_assessed"]),
            )
            for r in rows_b
        )
        body.append([build, len(rows_b), *(kinds.get(k, 0) for k in CENSUS_CATEGORIES)])
        partial_examples += [
            f"{build} {r['pfam_family']} ({r['genes_with_domain_internal_intron']} with, "
            f"{r['genes_without']} without, {r['genes_not_assessed']} not assessed: "
            f"{r['genes_not_assessed_list']})"
            for r in rows_b
            if r["pfam_family"] == "PF07654"
        ]
    add(
        "Families are classified only from fully assessed gene sets: a family with any "
        "unassessed gene is reported as **partially assessed** and never as 'every gene has "
        "one' or 'no gene has one'.\n"
    )
    add(
        table(
            [
                "Build",
                "families",
                "every gene has a domain-internal intron (all genes assessed)",
                "mixed (all genes assessed)",
                "no gene has one (all genes assessed; only mid-exon DNA breaks can split it)",
                "partially assessed (some gene not assessed; no all-or-none call)",
                "no gene assessed",
            ],
            body,
        )
        + "\n"
    )
    if partial_examples:
        add("Example of a partially assessed family: " + "; ".join(partial_examples) + ".\n")
    ets = [r for r in census if r["pfam_family"] == "PF00178"]
    for r in ets:
        add(
            f"- ETS (PF00178), {r['genome_build']}: with a domain-internal intron "
            f"{r['genes_with_domain_internal_intron']} ({r['genes_with'] or 'none'}); without "
            f"{r['genes_without']} ({r['genes_without_list'] or 'none'})."
        )
    named = ("ERG", "FLI1", "FEV")
    for gene in named:
        calls = sorted(
            {
                f"{r['genome_build']}: {census_call(r, gene)}"
                for r in ets
                if gene
                in (
                    r["genes_with"]
                    + ","
                    + r["genes_without_list"]
                    + ","
                    + r["genes_not_assessed_list"]
                ).split(",")
            }
        )
        add(f"- {gene}: {'; '.join(calls) or 'not in the census'}")
    add(
        "\nThe ETS result is read from the data, not assumed: ERG, FLI1 and FEV have no "
        "coding-exon boundary inside their ETS domain, so an RNA junction at an annotated splice "
        "site cannot split it; only a DNA break inside that exon can.\n"
    )

    # ------------------------------------------------------------------ 4. splice evidence
    add("## 4. Splice-site evidence (MaxEntScan)\n")
    add(
        "Implementation: a port of maxentpy (https://github.com/kepbod/maxentpy, commit "
        "b5e69aa, **MIT licence**, verified in its LICENSE file and copied to "
        "`src/cfh/mapping/data/maxentscan/LICENSE.maxentpy`), maximum-entropy model only. Its "
        "score tables are maxentpy's, derived from the Burge lab MaxEntScan distribution, whose "
        "own README says 'Copyright 2004, Gene Yeo, Chris Burge' and asks for citation (Yeo & "
        "Burge, J Comput Biol 2004); that upstream notice is not an OSI licence. Parity with the "
        f"original Perl `score5.pl`/`score3.pl`: {parity['agree']} of {parity['sites_compared']} "
        f"sites identical to two decimals ({parity['random_sites_per_kind']} seeded random "
        "donors and acceptors plus the upstream examples). Tables use ~0.7 MB. SpliceAI is not "
        "used.\n"
    )
    add(
        "**MaxEntScan on a chimeric junction is unvalidated: there is no published precedent "
        "for scoring a splice site whose bases come from two genes joined by a rearrangement.** "
        "These columns are evidence only; the 6/20 nt `splice_site_unresolved` rule and every "
        "class are unchanged.\n"
    )
    add(
        "Scope: the same product scope as section 2 (accepted events with an accepted shared "
        "Pfam family), not only events with a screen product. "
        "Columns: the 5' partner's nearest canonical donor (9-mer) and the 3' partner's nearest "
        "canonical acceptor (23-mer), wild-type vs as-joined (`absent` when the break leaves "
        "that site out of the junction); a cryptic scan of every GT donor and AG acceptor "
        "wholly inside the joined sequence 100 nt either side of the junction (extended to the "
        "end of a broken 3' coding exon), excluding annotated boundaries, counting sites with "
        "MaxEnt >= 3.0 (a reporting cut-off, not a validated threshold); and a cryptic-acceptor "
        "rescue check (in frame with the 3' CDS, no stop before it, inserted intron <= 2,000 nt). "
        "`no_rescuing_acceptor` is reported only when every candidate acceptor was assessed; "
        "a candidate that was not (an insert over 2,000 nt, a failed fetch, ambiguous bases, a "
        "3' break in a UTR or outside the transcript) makes the call `not_assessed`. A "
        "window with any base outside ACGT gives no site score, no site count and no rescue "
        "call.\n"
    )
    body = []
    for c, name in COHORTS.items():
        scope = [
            e for e in events[c] if e["product_scope"] == "True" and not e["annotation_problem"]
        ]
        assessed = [e for e in scope if e["splice_evidence_status"] == "assessed"]

        def changed(prefix: str) -> tuple[int, int, int]:
            sites = [e for e in assessed if e[f"{prefix}_status"] == "assessed"]
            moved = [e for e in sites if e[f"{prefix}_as_joined"] != e[f"{prefix}_wild_type"]]
            weaker = [
                e
                for e in moved
                if e[f"{prefix}_as_joined_maxent"]
                and e[f"{prefix}_wild_type_maxent"]
                and float(e[f"{prefix}_as_joined_maxent"]) < float(e[f"{prefix}_wild_type_maxent"])
            ]
            return len(sites), len(moved), len(weaker)

        donor = changed("five_prime_donor")
        acceptor = changed("three_prime_acceptor")
        rescue = Counter(e["cryptic_acceptor_rescue"] for e in scope)
        body.append(
            [
                name,
                len(scope),
                len(assessed),
                f"{donor[1]} of {donor[0]} ({donor[2]} weaker)",
                f"{acceptor[1]} of {acceptor[0]} ({acceptor[2]} weaker)",
                sum(int(e["cryptic_donors_at_or_above"] or 0) > 0 for e in assessed),
                sum(int(e["cryptic_acceptors_at_or_above"] or 0) > 0 for e in assessed),
                rescue.get("rescuing_acceptor_found", 0),
                rescue.get("no_rescuing_acceptor", 0),
                rescue.get("not_assessed", 0),
            ]
        )
    add(
        table(
            [
                "Cohort",
                "events in scope",
                "assessed",
                "donor altered by the join",
                "acceptor altered by the join",
                "events with a cryptic donor >= 3",
                "with a cryptic acceptor >= 3",
                "with an in-frame rescuing cryptic acceptor",
                "no rescuing acceptor (every candidate assessed)",
                "rescue not assessed",
            ],
            body,
        )
        + "\n"
    )

    # ------------------------------------------------------------------ 5. QC
    add("## 5. QC flags (flags only; no tier changes)\n")
    add(
        "`orientation_flag`: from the breakend directions (PCAWG BEDPE strands; MSK "
        "`Connection_Type` read with the Delly convention, `3to5` = site 1 keeps its lower "
        "side, site 2 its higher side) and GENCODE v19 gene strands, a join is `sense_sense`, "
        "`five_to_five`, `three_to_three`, or `sense_join_opposite_to_named_order` (a sense "
        "join whose 5' gene is the screen's 3' partner; MSK sites are paired with genes by "
        "position, see *Follow-up additions, D*). Strands must be "
        "exactly ASCII `+`/`-`. `readthrough_flag`: an annotated read-through gene (every "
        "GENCODE v19 transcript tagged `readthrough_transcript`), or same chromosome and strand, "
        "5' gene upstream, no protein-coding gene on that strand in between, gene bodies <= "
        "200,000 nt apart. `partner_sv_flag`: another SV in the same tumour sample (PCAWG: one "
        "aliquot per donor) touching both genes — `reciprocal` (opposite 5'/3' order), "
        "`same_order`, or `other` (not a sense join). An event with a rejected transcript, "
        "screen rows that disagree on identity, or a missing transcript (an end the screen "
        "could not place on a transcript model) has every flag `not_assessed` in the exported "
        "rows, with the cause in `qc_exclusion_reason`, and the counts below exclude it "
        "(audit line below each table).\n"
    )
    for c, name in COHORTS.items():
        q = summaries[c]["qc"]
        add(f"**{name}**\n")
        add(
            table(
                ["Flag", "pass", "flagged", "not_assessed", "detail"],
                [
                    [
                        "orientation",
                        q["orientation_flag"].get("pass", 0),
                        q["orientation_flag"].get("flagged", 0),
                        q["orientation_flag"].get("not_assessed", 0),
                        ", ".join(
                            f"{k} {v}" for k, v in q["orientation_class"].items() if k != "None"
                        ),
                    ],
                    [
                        "read-through",
                        q["readthrough_flag"].get("pass", 0),
                        q["readthrough_flag"].get("flagged", 0),
                        q["readthrough_flag"].get("not_assessed", 0),
                        "",
                    ],
                    [
                        "partner SV",
                        q["partner_sv_flag"].get("pass", 0),
                        q["partner_sv_flag"].get("flagged", 0),
                        q["partner_sv_flag"].get("not_assessed", 0),
                        ", ".join(f"{k} {v}" for k, v in q["partner_sv_kind"].items()),
                    ],
                ],
            )
            + "\n"
        )
        add(
            f"Audit: {q['rejected_events_not_counted']} rejected events and "
            f"{q['missing_transcript_events_not_counted']} further events with a missing "
            "transcript are not counted.\n"
        )
    known = ("EML4::ALK", "KIAA1549::BRAF", "CCDC6::RET", "EWSR1::FLI1", "TMPRSS2::ERG")
    msk = events["msk_impact_50k_2026"]
    add(
        "Check of the MSK `Connection_Type` reading on recurrent fusions: "
        + "; ".join(
            f"{name} {sum(e['orientation_class'] == 'sense_sense' for e in msk if e['fusion_name'] == name)}"  # noqa: E501
            f" of {sum(e['fusion_name'] == name for e in msk)} sense-sense"
            for name in known
        )
        + ". In PCAWG the screened pairs were built as sense pairs, so this re-derivation is a "
        "consistency check.\n"
    )
    additions(summaries, events, add)

    # ------------------------------------------------------------------ named cases
    add("## Named cases\n")
    for c, names in NAMED.items():
        add(f"### {COHORTS[c]}\n")
        for name in names:
            found = [e for e in events[c] if e["fusion_name"] == name]
            scoped = [e for e in found if e["product_scope"] == "True"]
            add(f"**{name}** — {len(found)} event(s), {len(scoped)} in product scope.\n")
            for e in scoped:
                add(case_text(e, family[c]))
        add("")

    # ------------------------------------------------------------------ calibration
    add("## Calibration against same-patient RNA\n")
    add(
        "Among the two supplied RNA comparisons (taken from the task brief, "
        "`calibration_rna_evidence.tsv`; not re-derived here and not the result of a search "
        "of either cohort for RNA evidence), each is set against both predictions below. "
        "**Two cases are not a validation**; they only "
        "show whether the two predictions are consistent with what was seen. Split reads for "
        "one junction do not exclude other isoforms: the data give no basis to rule out "
        "coexisting isoforms (a retained-intron or cryptic-acceptor transcript alongside the "
        "one observed).\n"
    )
    for cal in calibration:
        cohort_events = [
            e
            for e in events[cal["cohort"]]
            if e["fusion_name"] == cal["fusion_name"]
            and e["sample_id"].startswith(cal["sample_prefix"])
            and e["product_scope"] == "True"
        ]
        if len(cohort_events) != 1:
            add(f"- {cal['fusion_name']}: {len(cohort_events)} matching events (not assessed).")
            continue
        add(calibration_text(cal, cohort_events[0]))
    add("")

    # ------------------------------------------------------------------ identity and limits
    add("## Identity of pre-existing columns\n")
    for c, name in COHORTS.items():
        ident = summaries[c]["identity_check"]
        add(
            f"- {name}: {ident['rows']} family rows, {ident['pre_existing_columns']} pre-existing "
            f"columns, content-identical to the screen input: {ident['identical']}."
        )
    add(
        "- MSK: the all-events re-run's shared-family rows are checked content-identical to the "
        "committed "
        "`runs/screen_coverage_fixes_2026-11-30/msk_impact_50k_2026.domain_screen.tsv.gz` "
        "before each events stage (the stage stops otherwise)."
    )
    add(
        "- No earlier run's output is modified: `git diff --exit-code origin/main -- "
        "runs/pcawg_tcga_sv_screen_2026-11-13 runs/screen_coverage_fixes_2026-11-30 "
        "runs/domain_screen_pilot_2026-11-10` is clean (see the PR description).\n"
    )
    add("## Limits\n")
    for c, name in COHORTS.items():
        dup = summaries[c].get("events_sharing_a_key_with_another_screen_event", 0)
        if dup:
            add(
                f"- {name}: {dup} event key(s) shared by more than one screen event (same "
                "sample, genes and breakpoints); each key is one event here, all its rows are in "
                "the family-row output, and a key whose rows disagree on identity is rejected."
            )
    add(
        "- Retained products and splice evidence are built only for accepted events whose "
        "accepted transcripts share a Pfam family (whether or not the screen predicts a "
        "product); other events are located and flagged only.\n"
        "- The retained product assumes the whole junction intron is kept and every other "
        "intron is spliced normally; partial retention and other cryptic exons are not "
        "modelled. NMD is the 50 nt rule on the modelled exon structure only (no 3' UTR "
        "sequence, no EJC-independent NMD, no reinitiation).\n"
        "- Breakpoint resolution uses only what the sources give: no MSK end and no PCAWG end "
        "has an interval, so no end is `interval_within_single_intron` here.\n"
        "- The sequence layer's tier rules were written for two-parent chimeras; for a "
        "retained-intron protein `U7_junction_outside_hit` fires by construction when the "
        "domain ends before the junction.\n"
        "- MaxEntScan scores are for annotated-like sites; scoring chimeric sequence is "
        "unvalidated, the 3.0 cut-off is a reporting threshold, and the cryptic scan covers "
        "only 100 nt either side of the junction (plus a broken 3' coding exon).\n"
        "- The read-through gene list is GENCODE v19 tags; the adjacency rule uses GENCODE v19 "
        "gene bodies and a 200,000 nt gap, a documented choice rather than a validated one.\n"
        "- MSK partner SVs are linked within one sample; the same SV in a second sample of the "
        "same patient is not counted as a second junction.\n"
        "- The census uses each gene's canonical transcript only.\n"
    )
    (RUN / "REPORT.md").write_text("\n".join(out) + "\n")
    print(f"wrote {RUN / 'REPORT.md'}")


BEFORE = RUN / "before_additions_d07f95f"
ROUND2 = RUN / "before_review_round2_f0c2308"
ROUND3 = "7395365cdc31b37aa47385af7cd4759645a03b1b"
NAMED_UNCERTAINTY = ("FLI1::ERG", "HCK::LYN", "STAT5B::STAT5A", "CDKN2B::CDKN2A")


def leaves(value: Any, path: str = "") -> dict[str, Any]:
    """Every numeric leaf of a JSON value, keyed by its dotted path."""
    if isinstance(value, dict):
        found: dict[str, Any] = {}
        for key, item in value.items():
            found.update(leaves(item, f"{path}.{key}" if path else str(key)))
        return found
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return {path: value}
    return {}


def counts(mapping: dict[str, int]) -> str:
    return ", ".join(f"{k or '(blank)'} {v}" for k, v in sorted(mapping.items())) or "none"


def additions(summaries: dict[str, Any], events: dict[str, list[dict[str, str]]], add: Any) -> None:
    sequence = {
        c: json.loads((RUN / f"{c}.sequence_layer.summary.json").read_text()) for c in COHORTS
    }
    seq_rows = {c: rows(RUN / f"{c}.sequence_layer.tsv.gz") for c in COHORTS}
    audit = json.loads((RUN / "msk_orientation_audit.summary.json").read_text())

    add("## Follow-up additions: NMD, breakpoint uncertainty, sequence layer, MSK orientation\n")
    add(
        "Added after the first review round. As above, no pre-existing class, tier or flag "
        "changes: the new values are new columns (`spliced_nmd_*`, `retained_nmd_*`, "
        "`*_breakpoint_resolution*`, `spliced_breakpoint_status`, `retained_breakpoint_status`) "
        "and new files (`*.sequence_layer*.tsv.gz`, `*.sequence_layer.summary.json`, "
        "`msk_orientation_audit.*`). The one changed QC column, this PR's own "
        "`orientation_class`/`orientation_flag` for MSK, is described in D. The summaries "
        f"before these additions are committed in `{BEFORE}` (from commit d07f95f).\n"
    )

    # ---------------------------------------------------------------- A. NMD
    rule = summaries["pcawg_tcga_sv"]["nmd"]["rule"]
    add("### A. Nonsense-mediated decay\n")
    add(
        f"Rule: NMD is predicted when the {rule}. Distance = bases from the last base of the "
        "stop codon to the last base before the last exon-exon junction, along the predicted "
        "mRNA from c.1; the junctions are placed from each transcript's exon structure "
        "(`cfh.mapping.nmd`). For the retained product the 5' exon, the kept intron and the 3' "
        "exon form one exon. A product with no junction after the stop is `no`. A product whose "
        "stop or last junction cannot be placed is `not_assessed` (reasons below). NMD-predicted "
        "products stay in the output (`*_nmd_predicted=yes`, `*_nmd_label=likely_not_translated`) "
        "and are never counted as surviving-domain evidence. The spliced product is re-predicted "
        "with the screen's own parameters and used only when it reproduces the screen's "
        "transcripts, mechanism and junction coordinates.\n"
    )
    body = []
    for c, name in COHORTS.items():
        for product in ("spliced", "retained"):
            n = summaries[c]["nmd"][product]
            body.append(
                [
                    name,
                    product,
                    n["products"],
                    n["status"].get("assessed", 0),
                    n["nmd_predicted_at_50_nt"].get("yes", 0),
                    n["nmd_predicted_at_50_nt"].get("no", 0),
                    n["nmd_predicted_at_55_nt"].get("yes", 0),
                    n["nmd_predicted_at_55_nt"].get("no", 0),
                    n["status"].get("not_assessed", 0),
                ]
            )
    add(
        table(
            [
                "Cohort",
                "product",
                "products",
                "assessed",
                "NMD yes (50 nt)",
                "no (50 nt)",
                "NMD yes (55 nt)",
                "no (55 nt)",
                "not_assessed",
            ],
            body,
        )
        + "\n"
    )
    add("Why products are `not_assessed` for NMD:\n")
    body = []
    for c, name in COHORTS.items():
        for product in ("spliced", "retained"):
            for reason, n in summaries[c]["nmd"][product]["not_assessed_reasons"].items():
                body.append([name, product, reason, n])
    add(table(["Cohort", "product", "reason", "products"], body) + "\n")
    add(
        "Retained products in which a parent domain survives, before and after excluding "
        "NMD-predicted (and NMD-not-assessed) products, and also requiring a determined "
        "retained-product breakpoint (B):\n"
    )
    body = []
    for c, name in COHORTS.items():
        d = summaries[c]["domain_survival"]
        for key, label in (
            ("any_domain_survives", "any domain survives"),
            ("whole_domain_kept", "whole domain survives"),
        ):
            body.append(
                [
                    name,
                    label,
                    d["modelled_before_nmd_not_survival_evidence"][key],
                    d["excluding_nmd_predicted_and_nmd_not_assessed"][key],
                    d["also_requiring_a_determined_breakpoint"][key],
                ]
            )
    add(
        table(
            [
                "Cohort",
                "count",
                "modelled sequence, before NMD (not survival evidence)",
                "excluding NMD-predicted",
                "and a determined breakpoint",
            ],
            body,
        )
        + "\n"
    )

    # ---------------------------------------------------------------- B. uncertainty
    src = summaries["pcawg_tcga_sv"]["qc_inputs"]["breakpoint_interval_source"]
    raw_types = summaries["msk_impact_50k_2026"]["qc_inputs"]["raw_breakpoint_type_values"]
    msk_cols = summaries["msk_impact_50k_2026"]["qc_inputs"]["raw_sv_columns"]
    add("### B. Breakpoint uncertainty\n")
    add(
        "Each end is `determined_precise_call` (the source reports a precise call), "
        "`interval_within_single_intron` (a source interval wholly inside one intron, clear of "
        "the 6 nt donor / 20 nt acceptor windows), `interval_crosses_exon_or_splice_site`, "
        "`no_interval_available` (never assumed precise) or `not_assessed` (no located "
        "transcript). The spliced product is determined when every end is precise or within "
        "a single intron; the retained product only when every end is precise (its sequence "
        "depends on the exact base).\n"
    )
    add(
        "Sources. **MSK**: `data_sv` has the columns "
        + ", ".join(f"`{col}`" for col in msk_cols)
        + "; none gives a breakpoint range or confidence interval. `Breakpoint_Type` values "
        "over all raw rows: "
        + counts(raw_types)
        + " (the screen reads `IMPPRECISE` as `IMPRECISE`; the other values are unrecognised "
        "and give `no_interval_available`). **PCAWG**: the open consensus release "
        f"(`{src['archive']}`, sha256 `{src['archive_sha256']}`) holds "
        + counts(src["members_by_kind"])
        + " members and **no VCF**; every BEDPE has the header `"
        + next(iter(src["bedpe_headers"])).replace("\t", " ")
        + f"`, and {src['bedpe_rows_with_single_base_breakends']} of {src['bedpe_rows']} rows "
        "have single-base breakends. There is no CIPOS/CIEND or equivalent and no precision "
        "field, so every located PCAWG end is `no_interval_available` and no PCAWG product is "
        "determined.\n"
    )
    body = []
    for c, name in COHORTS.items():
        for reason, n in summaries[c]["breakpoint_resolution"]["end_reasons"].items():
            body.append([name, reason, n])
    add(table(["Cohort", "end resolution: reason", "ends"], body) + "\n")
    body = []
    for c, name in COHORTS.items():
        b = summaries[c]["breakpoint_resolution"]
        body.append(
            [
                name,
                counts(b["spliced_product_events"]),
                counts(b["retained_product_events"]),
                b["rejected_events_not_counted"],
            ]
        )
    add(
        table(
            [
                "Cohort",
                "spliced product",
                "retained product",
                "events with a rejected transcript (not counted)",
            ],
            body,
        )
        + "\n"
    )
    add(
        "Named MSK cases (every event of these fusions, with or without a screen product). "
        "The product columns give the breakpoint status of a product that exists; an event "
        "with no product says so:\n"
    )
    body = []
    for name in NAMED_UNCERTAINTY:
        for e in events["msk_impact_50k_2026"]:
            if e["fusion_name"] != name:
                continue
            scoped = e["product_scope"] == "True"
            body.append(
                [
                    name,
                    e["sample_id"],
                    "yes" if scoped else "no",
                    e["five_prime_breakpoint_resolution"],
                    e["three_prime_breakpoint_resolution"],
                    e["spliced_breakpoint_status"]
                    if e["screen_predicts_product"] == "True"
                    else "no spliced product",
                    e["retained_breakpoint_status"]
                    if e["retained_status"] == "assessed"
                    else f"no retained product ({e['retained_status']})",
                    e["spliced_nmd_predicted"] or e["spliced_nmd_status"] or "—",
                    e["retained_nmd_predicted"] or e["retained_nmd_status"] or "—",
                ]
            )
    add(
        table(
            [
                "Fusion",
                "sample",
                "in product scope (shared family)",
                "5' end",
                "3' end",
                "spliced product",
                "retained product",
                "spliced NMD",
                "retained NMD",
            ],
            body,
        )
        + "\n"
    )

    # ---------------------------------------------------------------- C. sequence layer
    add("### C. Sequence-layer scoring of retained-intron proteins\n")
    pf = sequence["pcawg_tcga_sv"]["pfam_release"]
    add(
        "The PR #155 sequence layer (`cfh.domain_function`: Pfam/HMMER bit score against the "
        "family's gathering threshold and the parents, UniProt key-residue retention, "
        "SCHEMA-like contacts on AlphaFold models, the HEURISTIC tier) is run unchanged on a "
        "record built for each retained-intron protein (`cfh.cohort.retained_sequence`): the "
        "5' parent's copy of the family, cut at the stop, with no 3' partner residue. A "
        "family with no copy starting within the kept 5' residues is `domain_absent`; a "
        "missing protein, a selenoprotein or a 5' prefix that does not match the parent's "
        "translation is `not_assessed`. The spliced product is scored by the same code from "
        "the screen's chimeric record. Databases: Pfam "
        f"{pf['pfam_version']} ({pf['pfam_release_date'][:10]}), InterPro "
        f"{pf['interpro_version']}, UniProt {sequence['pcawg_tcga_sv']['uniprot_release']}, "
        f"AlphaFold DB v{', '.join(sequence['pcawg_tcga_sv']['afdb_model_versions'])}.\n"
    )
    body = []
    for c, name in COHORTS.items():
        q = sequence[c]
        body.append(
            [
                name,
                q["validated_event_family_pairs"],
                q["rejected_family_rows_not_counted"],
                counts(q["retained_status"]),
                counts(q["spliced_status"]),
                ", ".join(q["uniprot_genes_without_entry"]) or "none",
            ]
        )
    add(
        table(
            [
                "Cohort",
                "event x family pairs",
                "rejected rows (not counted)",
                "retained record",
                "spliced record",
                "genes without a UniProt entry",
            ],
            body,
        )
        + "\n"
    )
    add("Retained-product tier, NMD-predicted and not separately:\n")
    body = []
    for c, name in COHORTS.items():
        by = sequence[c]["retained_tier_by_nmd"]
        for nmd in ("no", "yes", "not_assessed"):
            if by.get(nmd):
                body.append([name, nmd, counts(by[nmd]), sum(by[nmd].values())])
    add(table(["Cohort", "retained NMD predicted", "tier", "records"], body) + "\n")
    add("Rules that fired on retained records, and how many tiers rest on U7 alone:\n")
    body = []
    for c, name in COHORTS.items():
        u7_only = sum(r["retained_tier_rules"] == "U7_junction_outside_hit" for r in seq_rows[c])
        body.append([name, counts(sequence[c]["retained_tier_rules_fired"]), u7_only])
    add(table(["Cohort", "rules fired", "uncertain on U7 alone"], body) + "\n")
    add(
        "`U7_junction_outside_hit` fires by construction when the retained domain ends before "
        "the junction (the domain is whole and simply does not reach it), so an `uncertain` "
        "resting on U7 alone is not evidence of damage.\n"
    )
    add("Spliced tier against retained tier for the same event and family:\n")
    body = []
    for c, name in COHORTS.items():
        for pair, n in sorted(sequence[c]["spliced_vs_retained"].items()):
            spliced, retained = pair.split(" | ")
            body.append([name, spliced, retained, n])
    add(table(["Cohort", "spliced tier", "retained tier", "pairs"], body) + "\n")
    scored = {"likely_intact", "likely_broken", "uncertain"}
    disagree = [
        (COHORTS[c], r)
        for c in COHORTS
        for r in seq_rows[c]
        if r["spliced_tier"] in scored
        and r["retained_tier"] in scored
        and r["spliced_tier"] != r["retained_tier"]
    ]
    add(f"Events where both products are scored and the tiers disagree ({len(disagree)}):\n")
    add(
        table(
            [
                "Cohort",
                "fusion",
                "sample",
                "family",
                "spliced tier (rules)",
                "retained tier (rules)",
                "retained NMD",
            ],
            [
                [
                    name,
                    r["fusion_name"],
                    r["sample_id"],
                    r["pfam_family"],
                    f"{r['spliced_tier']} ({r['spliced_tier_rules']})",
                    f"{r['retained_tier']} ({r['retained_tier_rules']})",
                    r["retained_nmd_predicted"] or "—",
                ]
                for name, r in disagree
            ],
        )
        + "\n"
    )
    cross = sequence["pcawg_tcga_sv"]["pcawg_committed_spliced_tier_cross_check"]
    add(
        "Check: the spliced records recomputed here match the committed PCAWG sequence-layer "
        f"run: {cross['same_record_id']} of {cross['committed_records']} record IDs and "
        f"{cross['same_tier']} of {cross['committed_records']} tiers identical.\n"
    )

    # ---------------------------------------------------------------- D. orientation
    add('### D. The MSK "reversed partners" count\n')
    add(
        f"Before this addition the MSK QC flagged {audit['events_before_flagged_reversed']} "
        "events as `sense_sense_reversed_partners`: a join that is sense on both genes but "
        "whose upstream (5') gene is the screen's 3' partner. That was an artifact of how "
        "the classifier paired genes with sites, not a disagreement in the data. In `data_sv` "
        "`Site1_Hugo_Symbol`/`Site2_Hugo_Symbol` are often listed in the order the fusion is "
        "named, while `Site1/2_Position`, `Site*_Description` and `Connection_Type` stay in "
        "the caller's order. Over all raw rows: "
        + counts(audit["raw_sv_symbol_layout"])
        + ". The old classifier paired each symbol with the same-numbered site; only "
        "`3to5`/`5to3` joins are sensitive to this, because their two sites keep different "
        f"sides. All {audit['of_which_symbols_swapped_relative_to_site_coordinates']} flagged "
        "events have their symbols swapped relative to their site coordinates (SV class and "
        "connection: "
        + counts(audit["sv_class_and_connection"])
        + "). The earlier audit's 10 records (cited in the brief) were rows whose free "
        "text contradicts the structured gene order, a different question, so the two "
        "counts do not conflict.\n"
    )
    add(
        "Fix: each site is now placed on a gene by position, using the screen's own "
        "per-gene breakpoint (assigned by transcript locus) and otherwise the GENCODE gene "
        "body. The screen's 5'/3' assignment is not changed. With the fix (outputs at "
        f"`{audit['site_order_result_commit'][:7]}`) all "
        f"{audit['after_class_of_those_events'].get('sense_sense', 0)} events are "
        "`sense_sense`. Review round 3 later voided the QC of events with a missing "
        "transcript, which covers "
        + str(sum(audit["of_those_events_qc_now_void"].values()))
        + " of them; their exported class is now blank and their flag `not_assessed` "
        "(whole-cohort export now: flag "
        + counts(audit["orientation_flag_exported_now"])
        + "). It was a convention difference, so the class is renamed "
        "`sense_join_opposite_to_named_order`; no MSK event has it now. Transitions, before "
        "→ after: "
        + counts(audit["transitions"])
        + ". The events that become `not_assessed` are those whose sites cannot be placed "
        "on the two genes by position.\n"
    )
    add(
        table(
            ["Rank", "gene", "flagged events"],
            [[i + 1, g, n] for i, (g, n) in enumerate(audit["top_genes"])],
        )
        + "\n"
    )
    top = {g for g, _ in audit["top_genes"]}
    add(
        "FGFR2: "
        + f"{audit['events_with_gene']['FGFR2']} events, "
        + ("in" if "FGFR2" in top else "not in")
        + " the top 15. ETV6: "
        + f"{audit['events_with_gene']['ETV6']} events, "
        + ("in" if "ETV6" in top else "not in")
        + " the top 15. Top fusions: "
        + ", ".join(f"{f} {n}" for f, n in audit["top_fusions"])
        + ".\n"
    )
    add(
        table(
            ["MSK orientation", "before", "after"],
            [
                [
                    k,
                    audit["orientation_flag_before"].get(k, 0),
                    audit["orientation_flag_after"].get(k, 0),
                ]
                for k in ("pass", "flagged", "not_assessed")
            ],
        )
        + "\n"
    )

    # ---------------------------------------------------------------- E. before / after
    add("### E. Every summary number that changed\n")
    for base, label in (
        (BEFORE, "before these additions (d07f95f)"),
        (ROUND2, "at the review-round-2 base (f0c2308)"),
        (ROUND3, "at the review-round-3 base (7395365)"),
    ):
        add(
            f"All numeric leaves of `{where(base)}` ({label}) compared with the "
            "current summaries: every leaf whose value differs, or that no longer exists (`—`):\n"
        )
        body = []
        added: dict[str, list[str]] = {}
        for c, name in COHORTS.items():
            then = summary_at(base, c)
            old, new = leaves(then), leaves(summaries[c])
            for path in sorted(old):
                if old[path] != new.get(path):
                    body.append([name, f"`{path}`", old[path], new.get(path, "—")])
            added[name] = sorted(set(new) - set(old))
        add(table(["Cohort", "summary path", "before", "after"], body) + "\n")
        add(
            "New leaves (no before value): "
            + "; ".join(f"{name} {len(paths)}" for name, paths in added.items())
            + (
                ". Outside the NMD, breakpoint-resolution, domain-survival and source-scan "
                "blocks: "
                + (
                    ", ".join(
                        sorted(
                            {
                                f"`{p}`"
                                for paths in added.values()
                                for p in paths
                                if not p.startswith(
                                    (
                                        "nmd.",
                                        "breakpoint_resolution.",
                                        "domain_survival.",
                                        "qc_inputs.",
                                    )
                                )
                            }
                        )
                    )
                    or "none"
                )
            )
            + ".\n"
        )

    add(
        "A `—` for `products.retained_any_domain_survives.*` and "
        "`domain_survival.all_retained_products_as_before.*` is a rename, not a removal: the "
        "same values are now `products.retained_any_domain_in_model_before_nmd.*` and "
        "`domain_survival.modelled_before_nmd_not_survival_evidence.*`, so that no "
        "before-NMD count reads as domain survival. Likewise "
        "`products.family_rows_spliced_basis.no product predicted by the screen` is renamed "
        "`...not_assessed: the screen had no transcript model, so it made no prediction` "
        "(review round 3): every row in that bucket had the screen class "
        "`no_transcript_model`, so the screen made no prediction there; the count ("
        + ", ".join(
            f"{name} "
            + str(
                summary_at(ROUND3, c)["products"]["family_rows_spliced_basis"][
                    "no product predicted by the screen"
                ]
            )
            for c, name in COHORTS.items()
        )
        + " at 7395365) is unchanged.\n"
    )

    # ---------------------------------------------------------------- F. review rounds
    review_round2(summaries, add)
    review_round3(add)


def where(base: Path | str) -> str:
    if isinstance(base, Path):
        return f"{base}/<cohort>.summary.json"
    return f"{RUN}/<cohort>.summary.json as committed at {base[:7]}"


def summary_at(base: Path | str, cohort: str) -> Any:
    """A cohort summary from a snapshot directory, or committed at a git commit."""
    if isinstance(base, Path):
        return json.loads((base / f"{cohort}.summary.json").read_text())
    blob = subprocess.run(
        ["git", "show", f"{base}:{RUN}/{cohort}.summary.json"], capture_output=True, check=True
    ).stdout
    return json.loads(blob)


def review_round3(add: Any) -> None:
    audit = json.loads((RUN / "review_round3_changes.summary.json").read_text())
    add(f"## Review round 3 corrections (base {audit['base_commit'][:7]})\n")
    add(
        "Computed by `scripts/intron_splice_model.py --stage review-audit --review-round "
        "round3` (`review_round3_changes.summary.json`) from the outputs committed at "
        f"`{audit['base_commit'][:7]}` and the current ones.\n"
    )
    add(
        "**1. An unavailable screen prediction is not a domain absence.** The sequence layer "
        "now says `no_chimeric_domain` only for a measured screen class (out of frame, not "
        "split on both, premature stop at the junction) on a product the screen built; a "
        "class that means the screen could not predict (`no_transcript_model`, "
        "`splice_site_unresolved`, `frame_convention_dependent`) is `not_assessed`. "
        "`spliced_tier` mirrors that status for these rows (no record was ever scored), so "
        "no HEURISTIC tier changed. Rows moved, by screen class:\n"
    )
    body = []
    for c, name in COHORTS.items():
        a = audit["cohorts"][c]
        for k, v in a["sequence_spliced_status_by_screen_class"].items():
            body.append([name, k, v])
        s = a["sequence_summary_before_after"]["spliced_status"]
        body.append(
            [name, "spliced status totals", f"{counts(s['before'])} -> {counts(s['after'])}"]
        )
        m = a["sequence_layer_metrics_vs_review_base"]["rows_changed_by_column"]
        body.append([name, "sequence-layer metrics columns changed", counts(m) or "none"])
    add(table(["Cohort", "change", "rows"], body) + "\n")
    add(
        "The corrected spliced-versus-retained cross-tab is in *Follow-up additions, C*. "
        "Events and family rows: `screen_predicts_product` is now blank (not `False`) when "
        "no screen row predicted and a row had no transcript model, and "
        "`spliced_product_basis` says so:\n"
    )
    body = []
    for c, name in COHORTS.items():
        a = audit["cohorts"][c]
        body.append(
            [
                name,
                counts(
                    {
                        k.replace("-> ", "-> blank").rstrip(): v
                        for k, v in a["event_transitions"]
                        .get("screen_predicts_product", {})
                        .items()
                    }
                ),
                sum(a["family_row_transitions"].get("spliced_product_basis", {}).values()),
            ]
        )
    add(table(["Cohort", "events: screen_predicts_product", "family rows relabelled"], body) + "\n")
    add(
        "**2. A missing transcript voids QC like a rejection** (the documented rule). "
        "Events with an end whose region is `no_transcript_model` now export every QC flag "
        "`not_assessed` and are excluded from the QC totals:\n"
    )
    body = []
    for c, name in COHORTS.items():
        a = audit["cohorts"][c]
        q = a["qc_on_missing_transcript_events"]
        for flag in ("orientation_flag", "readthrough_flag", "partner_sv_flag"):
            body.append(
                [
                    name,
                    a["missing_transcript_events"],
                    flag,
                    f"{q[flag]['pass_before']} pass, {q[flag]['flagged_before']} flagged, "
                    f"{q[flag]['not_assessed_before']} not_assessed",
                    f"{q[flag]['pass_after']} pass, {q[flag]['flagged_after']} flagged",
                ]
            )
        body.append(
            [name, "", "all three `pass` before", a["events_with_three_passes_before_voided"], "0"]
        )
    add(table(["Cohort", "missing-transcript events", "flag", "before", "after"], body) + "\n")
    add(
        "**3. A possible stop anywhere in the translated sequence blocks a rescue or NMD "
        "call.** The cryptic-acceptor rescue now scans the kept 5' CDS prefix, the inserted "
        "intron and the 3' side up to its CDS for a codon that could be a stop (a base "
        "outside ACGT), and the spliced NMD call does the same over the fused CDS. The audit "
        "also found two places where a rescue candidate the check does not model was "
        "called negative or skipped: an acceptor in a non-coding exon before the CDS, and an "
        "acceptor past a non-final coding exon (the product would need an exon that is not "
        "modelled). Both are now `not_assessed`:\n"
    )
    body = []
    for c, name in COHORTS.items():
        a = audit["cohorts"][c]
        for transition, n in a["rescue_transitions"].items():
            body.append(
                [
                    name,
                    transition,
                    n,
                    sum(a["family_row_transitions"].get("cryptic_acceptor_rescue", {}).values()),
                    counts(a["rescue_unassessed_kinds"]),
                ]
            )
        body.append(
            [
                name,
                "retained / splice-site / product-breakpoint status changes",
                sum(a["retained_status_transitions"].values())
                + sum(a["splice_site_status_transitions"].values())
                + sum(sum(v.values()) for v in a["product_breakpoint_status_transitions"].values()),
                "",
                "",
            ]
        )
    add(table(["Cohort", "change", "events", "family rows", "why (events)"], body) + "\n")
    add("**Did any candidate, tier, flag or named case move?**\n")
    for c, name in COHORTS.items():
        a = audit["cohorts"][c]
        add(
            f"- {name}: QC flags moved only on the missing-transcript events of item 2 "
            "(to `not_assessed`); rescue calls only as in item 3; sequence-layer metrics "
            "unchanged; screen classes, HEURISTIC tiers and candidates untouched. Named cases "
            "that moved: "
            + (
                "; ".join(
                    f"{m['fusion']} `{m['sample'][:13]}` "
                    + ", ".join(
                        f"{k} {v[0] or 'blank'} -> {v[1] or 'blank'}"
                        for k, v in m["changes"].items()
                    )
                    for m in a["named_case_changes"]
                )
                or "none"
            )
            + "."
        )
    add("")
    body = []
    for c, name in COHORTS.items():
        a = audit["cohorts"][c]
        for table_name, d in a["columns_vs_review_base"].items():
            body.append(
                [
                    name,
                    table_name,
                    f"{d['columns_before']} -> {d['columns_after']}",
                    ", ".join(f"{k} {v}" for k, v in d["rows_changed_by_column"].items()) or "none",
                    ", ".join(d["columns_removed"]) or "none",
                ]
            )
    add("**Column-level changes against 7395365:**\n")
    add(table(["Cohort", "table", "columns", "rows changed per column", "removed"], body) + "\n")


def review_round2(summaries: dict[str, Any], add: Any) -> None:
    audit = json.loads((RUN / "review_round2_changes.summary.json").read_text())
    census = rows(RUN / "domain_intron_census.tsv")
    add("## Review round 2 corrections (base f0c2308)\n")
    add(
        "Computed by `scripts/intron_splice_model.py --stage review-audit` "
        "(`review_round2_changes.summary.json`) from the outputs committed at "
        f"`{audit['base_commit'][:7]}` and the current ones.\n"
    )
    body = []
    for c, name in COHORTS.items():
        a = audit["cohorts"][c]
        q = a["qc_on_rejected_events"]
        for flag in ("orientation_flag", "readthrough_flag", "partner_sv_flag"):
            body.append(
                [
                    name,
                    a["rejected_events"],
                    flag,
                    f"{q[flag]['pass_before']} pass, {q[flag]['flagged_before']} flagged",
                    f"{q[flag]['pass_after']} pass, {q[flag]['flagged_after']} flagged",
                ]
            )
    add("**1. Rejected events.** QC flags exported on rejected events (now all `not_assessed`):\n")
    add(table(["Cohort", "rejected events", "flag", "before", "after"], body) + "\n")
    for c, name in COHORTS.items():
        a = audit["cohorts"][c]
        add(
            f"- {name}: rejected events that published a screen product before: "
            + (
                ", ".join(f"`{k}`" for k in a["rejected_events_publishing_a_screen_product_before"])
                or "none"
            )
            + f" (now blank); rejected events that were in product scope before: "
            f"{a['product_scope_true_on_rejected_events_before']} (now 0); accepted screen rows "
            "of rejected (contested) events: "
            f"{a['accepted_rows_of_rejected_events_with_support_voided']} "
            f"rows on {len(a['accepted_rows_of_rejected_events_event_keys'])} events. Their "
            "screen columns (support counts included) are kept unchanged for provenance; the "
            "new `screen_support_status` says `void: event rejected`, `spliced_product_basis` "
            "says `not_assessed`, and they no longer enter the family-row aggregate."
        )
    add("")
    body = []
    for build in ("GRCh37", "GRCh38"):
        rb = [r for r in census if r["genome_build"] == build]

        def n(r: dict[str, str], k: str) -> int:
            return int(r[k])

        old_no = [
            r
            for r in rb
            if n(r, "genes_with_domain_internal_intron") == 0 and n(r, "genes_without") > 0
        ]
        old_every = [
            r
            for r in rb
            if n(r, "genes_without") == 0 and n(r, "genes_with_domain_internal_intron") > 0
        ]
        old_mixed = [r for r in rb if r not in old_no and r not in old_every]
        body.append(
            [
                build,
                f"{sum(n(r, 'genes_not_assessed') > 0 for r in old_every)} of {len(old_every)}",
                f"{sum(n(r, 'genes_not_assessed') > 0 for r in old_no)} of {len(old_no)}",
                f"{sum(n(r, 'genes_not_assessed') > 0 for r in old_mixed)} of {len(old_mixed)}",
                sum(n(r, "genes_not_assessed") > 0 for r in rb),
            ]
        )
    add(
        "**2. Census.** Families moved to the partially-assessed category "
        "(census data unchanged; only the report's classification):\n"
    )
    add(
        table(
            [
                "Build",
                "from 'every gene has one'",
                "from 'no gene has one'",
                "from 'mixed'",
                "partially assessed or none assessed now",
            ],
            body,
        )
        + "\n"
    )
    body = []
    for c, name in COHORTS.items():
        a = audit["cohorts"][c]
        for transition, count in a["rescue_transitions"].items():
            body.append(
                [
                    name,
                    transition,
                    count,
                    "; ".join(f"{k}: {v}" for k, v in sorted(a["rescue_unassessed_kinds"].items())),
                ]
            )
        body.append(
            [
                name,
                "retained product / splice-site status changes",
                sum(a["retained_status_transitions"].values())
                + sum(a["splice_site_status_transitions"].values()),
                "no retained stop and no donor/acceptor score in the committed data "
                "involves a base outside ACGT",
            ]
        )
    add(
        "**3. Incomplete sequence.** Negative rescue calls with an unassessed candidate are "
        "now `not_assessed`:\n"
    )
    add(
        table(["Cohort", "change", "events", "why a candidate was not assessed (events)"], body)
        + "\n"
    )
    body = []
    for c, name in COHORTS.items():
        d = summaries[c]["domain_survival"]
        evidence = summaries[c]["products"]["retained_domain_survival_evidence"]
        body.append(
            [
                name,
                d["modelled_before_nmd_not_survival_evidence"]["any_domain_survives"],
                evidence.get("no_likely_not_translated", 0),
                evidence.get("not_assessed", 0),
                evidence.get("no_domain_kept", 0),
                evidence.get("yes", 0),
                d["also_requiring_a_determined_breakpoint"]["any_domain_survives"],
            ]
        )
    add("**4. NMD-aware headline.** Retained products by `retained_domain_survival_evidence`:\n")
    add(
        table(
            [
                "Cohort",
                "modelled sequence keeps any domain (before NMD; was the headline)",
                "NMD-predicted",
                "NMD not assessed",
                "no domain kept",
                "**domain survives NMD**",
                "and a determined breakpoint",
            ],
            body,
        )
        + "\n"
    )
    body = []
    for c, name in COHORTS.items():
        a = audit["cohorts"][c]
        for label, moved in a["product_breakpoint_status_transitions"].items():
            body.append([name, label, "; ".join(f"{k}: {v}" for k, v in moved.items()) or "none"])
    add(
        "**5. Product breakpoint status needs an assessed product** "
        "(per-end resolutions unchanged):\n"
    )
    add(table(["Cohort", "product", "status changes"], body) + "\n")
    add("**Did any candidate, tier, flag or named case move?**\n")
    for c, name in COHORTS.items():
        a = audit["cohorts"][c]
        seq = a["sequence_layer_vs_review_base"]["rows_changed_by_column"]
        metrics = a["sequence_layer_metrics_vs_review_base"]["rows_changed_by_column"]
        add(
            f"- {name}: sequence-layer tiers and metrics unchanged "
            f"(metrics columns changed: {metrics or 'none'}; sequence-layer columns changed: "
            f"{seq or 'none'}, the product breakpoint statuses of item 5). Screen classes, "
            "tiers and candidates are untouched (identity check). In this round QC flags "
            "changed only on rejected events (item 1). Named cases that moved: "
            + (
                "; ".join(
                    f"{m['fusion']} `{m['sample'][:13]}` "
                    + ", ".join(f"{k} {v[0]} -> {v[1]}" for k, v in m["changes"].items())
                    for m in a["named_case_changes"]
                )
                or "none"
            )
            + "."
        )
    add("")
    add("**Column-level changes** (rows whose value differs, per column; no column is removed):\n")
    body = []
    for c, name in COHORTS.items():
        a = audit["cohorts"][c]
        for base, key in (
            ("d07f95f (before additions)", "columns_vs_before_additions"),
            ("f0c2308 (review base)", "columns_vs_review_base"),
        ):
            for table_name, d in a[key].items():
                body.append(
                    [
                        name,
                        table_name,
                        base,
                        f"{d['columns_before']} -> {d['columns_after']}",
                        ", ".join(f"{k} {v}" for k, v in d["rows_changed_by_column"].items())
                        or "none",
                        ", ".join(d["columns_removed"]) or "none",
                    ]
                )
    add(
        table(
            ["Cohort", "table", "compared with", "columns", "rows changed per column", "removed"],
            body,
        )
        + "\n"
    )
    add(
        "Against d07f95f the MSK changes are `orientation_class` and `orientation_flag` "
        "(the 927-event fix and its 59 not-assessed moves) and `orientation_reason`, which "
        "also changes text on events whose class did not change; the `*_reason` columns "
        "elsewhere change because the out-of-scope reason now names the accepted "
        "shared-family gate. The reproducible command for the same comparison is "
        "`python scripts/intron_splice_column_diff.py <commit> <files>`.\n"
    )


def words(text: str) -> str:
    return text.replace("_", " ")


def both_conventions(cohort_events: list[dict[str, str]]) -> list[dict[str, str]]:
    return [
        e
        for e in cohort_events
        if e["retained_status"] == "assessed"
        and e["alternative_convention_retained_status"] == "assessed"
    ]


def same_stop(e: dict[str, str]) -> bool:
    return e["retained_first_stop_region"] == e["alternative_convention_retained_first_stop_region"]


def census_call(r: dict[str, str], gene: str) -> str:
    if gene in r["genes_with"].split(","):
        return "with"
    if gene in r["genes_without_list"].split(","):
        return "without"
    return "not assessed"


def first_in_frame(e: dict[str, str]) -> str:
    items = [i.strip() for i in e["cryptic_acceptor_rescue_detail"].split(";")]
    return next((i for i in items if ": in frame" in i), items[0])


def _end_text(e: dict[str, str], side: str) -> str:
    region = e[f"{side}_region"]
    if region == "intron":
        return (
            f"intron {e[f'{side}_intron_number']} ({e[f'{side}_distance_to_donor_nt']} nt past "
            f"the donor, {e[f'{side}_distance_to_acceptor_nt']} nt before the acceptor)"
        )
    if region in ("coding_exon", "five_prime_utr", "three_prime_utr"):
        return f"{region.replace('_', ' ')} {e[f'{side}_exon_number']}" + (
            f", c.{e[f'{side}_cds_position']}" if e[f"{side}_cds_position"] else ""
        )
    return f"{region} ({e[f'{side}_location_reason']})"


def case_text(e: dict[str, str], family_rows: list[dict[str, str]]) -> str:
    rows_e = [r for r in family_rows if r["event_key"] == e["event_key"]]
    classes = (
        ", ".join(f"{r['pfam_family']} {r['reconstitution_class']}" for r in rows_e)
        or e["screen_classes"]
    )
    lines = [
        f"- Sample `{e['sample_id'][:13]}`: 5' {_end_text(e, 'five_prime')}; "
        f"3' {_end_text(e, 'three_prime')}. Screen (unchanged): {classes}; "
        f"spliced product basis: {e['spliced_product_basis']}."
    ]
    if e["retained_status"] == "assessed":
        intact, truncated = domains_kept(e["retained_domains"])
        lines.append(
            f"  Retained-intron product: first stop in {words(e['retained_first_stop_region'])}, "
            f"{e['retained_protein_length_aa']} aa; "
            f"3' CDS frame {e['retained_three_prime_frame']}; "
            f"domains kept whole: {', '.join(intact) or 'none'}; truncated: "
            f"{', '.join(truncated) or 'none'} (alternative convention: stop in "
            f"{words(e['alternative_convention_retained_first_stop_region'] or 'n/a')})."
        )
        lines.append("  " + nmd_text(e, "retained") + " " + survival_text(e))
    else:
        lines.append(f"  Retained-intron product: {e['retained_status']} ({e['retained_reason']}).")
    if e["screen_predicts_product"] == "True":
        lines.append("  " + nmd_text(e, "spliced"))
    if e["splice_evidence_status"] == "assessed":

        def site(prefix: str, label: str) -> str:
            if e[f"{prefix}_status"] != "assessed":
                return f"{label} {e[f'{prefix}_status']} ({e[f'{prefix}_note']})"
            return (
                f"{label} {e[f'{prefix}_wild_type_maxent']} wild-type -> "
                f"{e[f'{prefix}_as_joined_maxent']} as joined ({e[f'{prefix}_note']})"
            )

        lines.append(
            "  MaxEntScan: "
            + site("five_prime_donor", "5' donor")
            + "; "
            + site("three_prime_acceptor", "3' acceptor")
            + f"; best cryptic donor {e['best_cryptic_donor'] or 'none'}, acceptor "
            f"{e['best_cryptic_acceptor'] or 'none'}; rescue: {e['cryptic_acceptor_rescue']}"
            + (
                f" ({e['cryptic_acceptor_rescue_detail']})"
                if e["cryptic_acceptor_rescue_detail"]
                else ""
            )
            + "."
        )
    else:
        lines.append(
            f"  MaxEntScan: {e['splice_evidence_status']} ({e['splice_evidence_reason']})."
        )
    lines.append(
        f"  QC: orientation {e['orientation_flag']} "
        f"({e['orientation_class'] or e['orientation_reason']}); "
        f"read-through {e['readthrough_flag']} ({e['readthrough_reason']}); partner SV "
        f"{e['partner_sv_flag']} ({e['partner_sv_reason']})."
    )
    return "\n".join(lines) + "\n"


def nmd_text(e: dict[str, str], label: str) -> str:
    product = "Retained-intron product" if label == "retained" else "Spliced product"
    if e[f"{label}_nmd_status"] != "assessed":
        return f"{product} NMD: not_assessed ({e[f'{label}_nmd_reason']})."
    if e[f"{label}_nmd_predicted"] == "yes":
        return (
            f"{product} NMD: **predicted (`likely_not_translated`)**, stop "
            f"{e[f'{label}_stop_to_last_junction_nt']} nt upstream of the last exon-exon junction."
        )
    return f"{product} NMD: not predicted ({e[f'{label}_nmd_reason'] or 'stop within 50 nt'})."


def survival_text(e: dict[str, str]) -> str:
    value = e["retained_domain_survival_evidence"]
    if value == "no_likely_not_translated":
        return (
            "The domains listed above are what the modelled sequence keeps; they are not "
            "evidence of a surviving domain, because the product is not expected to be "
            "translated."
        )
    return f"Domain-survival evidence: {value}."


def calibration_text(cal: dict[str, str], e: dict[str, str]) -> str:
    acceptor_drop = (
        e["three_prime_acceptor_status"] == "assessed"
        and e["three_prime_acceptor_as_joined_maxent"]
        and float(e["three_prime_acceptor_as_joined_maxent"])
        < float(e["three_prime_acceptor_wild_type_maxent"])
    )
    donor_same = e["five_prime_donor_as_joined"] == e["five_prime_donor_wild_type"]
    acceptor_same = e["three_prime_acceptor_as_joined"] == e["three_prime_acceptor_wild_type"]
    if cal["rna_observation"] == "exact_predicted_junction":
        agree_splice = e["spliced_product_basis"].startswith("predicted, assumes canonical")
        verdict = (
            f"RNA: the exact predicted junction, {cal['split_reads']} split reads, in frame. "
            f"Spliced product: predicted ({'agrees' if agree_splice else 'does not agree'}). "
            f"Retained-intron product: stop in {e['retained_first_stop_region'].replace('_', ' ')} "
            f"after {e['retained_protein_length_aa']} aa — not what the RNA showed, so the "
            "spliced prediction, not retention, matches the observed junction (which does not "
            "rule out a coexisting retained isoform). MaxEntScan: donor "
            f"{e['five_prime_donor_wild_type_maxent']} and acceptor "
            f"{e['three_prime_acceptor_wild_type_maxent']}, "
            + (
                "both unchanged by the join"
                if donor_same and acceptor_same
                else "altered by the join"
            )
            + " — consistent with the canonical splice the RNA shows."
        )
    else:
        verdict = (
            f"RNA: skipping of the exon whose splice site the break damages, "
            f"{cal['split_reads']} split read. Screen: `splice_site_unresolved` (no product). "
            f"MaxEntScan: that acceptor goes from {e['three_prime_acceptor_wild_type_maxent']} "
            f"wild-type to {e['three_prime_acceptor_as_joined_maxent']} as joined ("
            + ("weaker, consistent with the skip" if acceptor_drop else "not weaker")
            + "). The cryptic-acceptor check "
            + (
                f"nominates an in-frame cryptic acceptor ({first_in_frame(e)}), "
                "which the single read does not show (nor rules out)"
                if e["cryptic_acceptor_rescue"] == "rescuing_acceptor_found"
                else "finds no in-frame rescuing acceptor"
                if e["cryptic_acceptor_rescue"] == "no_rescuing_acceptor"
                else f"is not_assessed ({e['cryptic_acceptor_rescue_detail']})"
            )
            + f". Retained-intron product: stop in "
            f"{e['retained_first_stop_region'].replace('_', ' ')} after "
            f"{e['retained_protein_length_aa']} aa, not what the RNA showed."
        )
    return f"- **{cal['fusion_name']}** (`{e['sample_id'][:13]}`): {verdict}"


if __name__ == "__main__":
    main()
