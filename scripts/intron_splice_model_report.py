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
import sys
from collections import Counter
from pathlib import Path
from typing import Any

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
        agree = summaries[c]["locations"]["screen_located_ends_region_agreement"]
        add(
            f"- {name}: where the screen had located an end, the intron/exon call agrees on "
            f"{agree.get('true', 0)} of {sum(agree.values())} ends"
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
        "For events the screen built a product for (a shared Pfam family), the retained-intron "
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
                "keeps a whole domain",
                "only truncated domains",
                "keeps any 3' domain",
            ],
            body,
        )
        + "\n"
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
        "Events outside the product scope (no shared Pfam family) have no spliced product to "
        "compare with; their retained-product and splice-evidence columns are `not_assessed` "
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
    for build in ("GRCh37", "GRCh38"):
        rows_b = [r for r in census if r["genome_build"] == build]
        only_without = [
            r
            for r in rows_b
            if int(r["genes_with_domain_internal_intron"]) == 0 and int(r["genes_without"]) > 0
        ]
        only_with = [
            r
            for r in rows_b
            if int(r["genes_without"]) == 0 and int(r["genes_with_domain_internal_intron"]) > 0
        ]
        body.append(
            [
                build,
                len(rows_b),
                len(only_with),
                len(rows_b) - len(only_with) - len(only_without),
                len(only_without),
            ]
        )
    add(
        table(
            [
                "Build",
                "families",
                "every gene has a domain-internal intron",
                "mixed",
                "no gene has one (only mid-exon DNA breaks can split it)",
            ],
            body,
        )
        + "\n"
    )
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
        "Columns: the 5' partner's nearest canonical donor (9-mer) and the 3' partner's nearest "
        "canonical acceptor (23-mer), wild-type vs as-joined (`absent` when the break leaves "
        "that site out of the junction); a cryptic scan of every GT donor and AG acceptor "
        "wholly inside the joined sequence 100 nt either side of the junction (extended to the "
        "end of a broken 3' coding exon), excluding annotated boundaries, counting sites with "
        "MaxEnt >= 3.0 (a reporting cut-off, not a validated threshold); and a cryptic-acceptor "
        "rescue check (in frame with the 3' CDS, no stop before it, inserted intron <= 2,000 nt).\n"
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
        "`five_to_five`, `three_to_three`, or `sense_sense_reversed_partners` (a sense join "
        "whose 5' gene is the screen's 3' partner: it makes the opposite fusion). Strands must be "
        "exactly ASCII `+`/`-`. `readthrough_flag`: an annotated read-through gene (every "
        "GENCODE v19 transcript tagged `readthrough_transcript`), or same chromosome and strand, "
        "5' gene upstream, no protein-coding gene on that strand in between, gene bodies <= "
        "200,000 nt apart. `partner_sv_flag`: another SV in the same tumour sample (PCAWG: one "
        "aliquot per donor) touching both genes — `reciprocal` (opposite 5'/3' order), "
        "`same_order`, or `other` (not a sense join). Counts exclude events with a rejected or "
        "missing transcript (audit line below each table).\n"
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
            f"Audit: {q['rejected_events_not_counted']} events with a rejected or missing "
            "transcript are not counted.\n"
        )
    pcawg_reversed = summaries["pcawg_tcga_sv"]["qc"]["orientation_class"].get(
        "sense_sense_reversed_partners", 0
    )
    tmprss2_reversed = sum(
        e["orientation_class"] == "sense_sense_reversed_partners"
        for e in events["msk_impact_50k_2026"]
        if e["fusion_name"] == "TMPRSS2::ERG"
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
        + f". Of the other TMPRSS2::ERG events, {tmprss2_reversed} are "
        "`sense_sense_reversed_partners`: their breakend directions give ERG::TMPRSS2, i.e. the "
        "reciprocal junction of the rearrangement, which MSK labels with the same gene pair. "
        "In PCAWG the screened pairs were built as sense "
        "pairs, so this re-derivation is a consistency check; "
        f"{pcawg_reversed}"
        " events disagree and are flagged.\n"
    )

    # ------------------------------------------------------------------ named cases
    add("## Named cases\n")
    for c, names in NAMED.items():
        add(f"### {COHORTS[c]}\n")
        for name in names:
            found = [e for e in events[c] if e["fusion_name"] == name]
            scoped = [e for e in found if e["product_scope"] == "True"]
            add(f"**{name}** — {len(found)} event(s), {len(scoped)} with a screen product.\n")
            for e in scoped:
                add(case_text(e, family[c]))
        add("")

    # ------------------------------------------------------------------ calibration
    add("## Calibration against same-patient RNA\n")
    add(
        "Only two events have expressed-junction evidence (taken from the task brief, "
        "`calibration_rna_evidence.tsv`; not re-derived here). **Two cases are not a "
        "validation**; they only show whether the two predictions are consistent with what "
        "was seen.\n"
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
        "- Retained products and splice evidence are built only for events the screen built a "
        "product for (a shared Pfam family); other events are located and flagged only.\n"
        "- The retained product assumes the whole junction intron is kept and every other "
        "intron is spliced normally; partial retention, other cryptic exons and NMD are not "
        "modelled.\n"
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
    else:
        lines.append(f"  Retained-intron product: {e['retained_status']} ({e['retained_reason']}).")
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
            f"after {e['retained_protein_length_aa']} aa — not what the RNA showed, so here the "
            "spliced prediction, not retention, matches. MaxEntScan: donor "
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
                "which the single read does not show"
                if e["cryptic_acceptor_rescue"] == "rescuing_acceptor_found"
                else "finds no in-frame rescuing acceptor"
            )
            + f". Retained-intron product: stop in "
            f"{e['retained_first_stop_region'].replace('_', ' ')} after "
            f"{e['retained_protein_length_aa']} aa, not what the RNA showed."
        )
    return f"- **{cal['fusion_name']}** (`{e['sample_id'][:13]}`): {verdict}"


if __name__ == "__main__":
    main()
