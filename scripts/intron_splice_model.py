"""Breakpoint location, retained-intron products, splice evidence and QC flags.

uv run python scripts/intron_splice_model.py --stage events --cohort <cohort>
uv run python scripts/intron_splice_model.py --stage census

Run from the repository root. Inputs (not committed; see run_manifest.json):

- PCAWG: the committed screen ``runs/pcawg_tcga_sv_screen_2026-11-13/domain_screen.tsv.gz``
  (every screened sense gene pair, including ``no_shared_family`` rows) and its
  committed ``breakend_gene_audit.tsv.gz`` (every SV, for the partner-SV flag).
- MSK-IMPACT 50k: a re-run of the domain screen on the archive with
  ``--omit-unshared-rows`` dropped, so every screened event is present; its
  shared-family rows are checked to be content-identical to the committed
  ``runs/screen_coverage_fixes_2026-11-30/msk_impact_50k_2026.domain_screen.tsv.gz``
  before anything else runs. The raw ``data_sv.txt`` gives connection types and
  the other SVs of each patient.
- GENCODE v19 gene tables (UCSC hg19 ``wgEncodeGencodeCompV19``/``AttrsV19``/``TagV19``).

Outputs go to ``runs/intron_splice_model_2026-12-03``; caches and work files to
``runs/.intron_splice_work``. Committed screen outputs are only read.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import subprocess
import sys
import tarfile
import time
from collections import Counter, defaultdict
from collections.abc import Callable, Mapping
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

from cfh.cohort.fusion_qc import (
    FLAG_NOT_ASSESSED,
    SENSE_REVERSED,
    SENSE_SENSE,
    Flag,
    GeneAnnotation,
    LinkedSv,
    kept_sign_from_connection,
    orientation,
    pair_key,
    partner_sv,
    place_on_sites,
    readthrough,
    void_qc,
)
from cfh.cohort.intron_splice_model import (
    EVENT_REJECTION_COLUMN,
    PROBLEM_MISSING,
    PROBLEM_REJECTED,
    QC_EXCLUSION_COLUMN,
    EndInput,
    EventContext,
    contested_identity,
    counts_as_domain_survival,
    counts_in_family_aggregate,
    event_columns,
    event_rejection,
    family_retained_status,
    family_row_fields,
    in_product_scope,
    qc_exclusion,
    screen_product_fields,
    void_contested_ends,
)
from cfh.cohort.retained_sequence import STATUS_NOT_ASSESSED as RETAINED_NOT_ASSESSED
from cfh.cohort.retained_sequence import (
    RetainedRecord,
    retained_record,
    spliced_sequence_status,
)
from cfh.domain_function.pfam_hmm import fetch_pfam_release
from cfh.domain_function.record import ChimeraRecord, build_core
from cfh.domain_function.run import assess_all, load_hmms, load_structures, write_tsv
from cfh.domain_function.uniprot import UniProtClient
from cfh.mapping.breakpoint_context import parse_strand, valid_gene_id
from cfh.mapping.domain_intron_census import domain_boundaries
from cfh.mapping.genome_nexus_source import parse_canonical_transcript
from cfh.mapping.genomic_windows import GenomicWindowSource
from cfh.mapping.junction_event import REJECTION_COLUMN
from cfh.mapping.nmd import NMD_RULE, NMD_SENSITIVITY_NT, NMD_THRESHOLD_NT
from cfh.mapping.splice_evidence import RESCUE_MAX_INSERT_NT
from cfh.mapping.transcript_models import TranscriptModelSource, source_annotated_transcripts

csv.field_size_limit(sys.maxsize)
OUT = Path("runs/intron_splice_model_2026-12-03")
WORK = Path("runs/.intron_splice_work")
INPUTS = WORK / "inputs"
PCAWG_SCREEN = Path("runs/pcawg_tcga_sv_screen_2026-11-13/domain_screen.tsv.gz")
PCAWG_AUDIT = Path("runs/pcawg_tcga_sv_screen_2026-11-13/breakend_gene_audit.tsv.gz")
MSK_COMMITTED = Path(
    "runs/screen_coverage_fixes_2026-11-30/msk_impact_50k_2026.domain_screen.tsv.gz"
)
MSK_ALL = WORK / "msk_all_events" / "domain_screen.tsv"
MSK_ARCHIVE = INPUTS / "msk_impact_50k_2026.tar.gz"
MSK_ARCHIVE_SHA256 = "ef15dd34a56590befa65967c0c5db5c8c5a10da2612c65612fd55197e3f7a85e"
GENCODE = {
    "comp": (
        INPUTS / "gencode_comp.txt.gz",
        "630ca235b9daf221b512ad0ed8def4ae3aadc71e06ff4e86c9bc45cbb7063b4f",
    ),
    "attrs": (
        INPUTS / "gencode_attrs.txt.gz",
        "d464efa58f6b72f0fcfea646addfe121c9b79a93cc1c02148562a841e492c941",
    ),
    "tags": (
        INPUTS / "wgEncodeGencodeTagV19.txt.gz",
        "71491553374f2ab3f39194d8b8e59027ec04c246a5ca2d370c3f2fdb4ce0050b",
    ),
}
CACHES = {
    "pcawg_tcga_sv": WORK / "cache_pcawg_GRCh37",
    "msk_impact_50k_2026": WORK / "cache_msk_GRCh37",
}
WINDOW_CACHE = WORK / "cache_windows"
PCAWG_CONSENSUS = INPUTS / "pcawg_consensus_sv_tcga_open.tgz"
PCAWG_CONSENSUS_SHA256 = "3be5502baa2726142137ac83c234623ca215fb356b8645c63933ee516e5c94f6"
PCAWG_CONSENSUS_URL = (
    "https://object.genomeinformatics.org/icgc25k-open/PCAWG/consensus_sv/"
    "final_consensus_sv_bedpe_passonly.tcga.public.tgz"
)
PCAWG_PRECISION_NOTE = (
    "the PCAWG open consensus SV release gives single-base BEDPE breakends with no "
    "confidence interval (no CIPOS/CIEND or equivalent) and no precision field"
)
BUILD = "GRCh37"
RNA_SCREENS = {
    name: Path(f"runs/screen_coverage_fixes_2026-11-30/{name}.domain_screen.tsv.gz")
    for name in ("tcga_gtex", "target_starfusion", "target_consolidated", "depmap_22q2")
}

KEY_COLUMNS = {
    "pcawg_tcga_sv": ("aliquot_id", "sv_id", "five_prime_gene", "three_prime_gene"),
    "msk_impact_50k_2026": (
        "sample_id",
        "five_prime_gene",
        "three_prime_gene",
        "five_prime_breakpoint",
        "three_prime_breakpoint",
    ),
}
EVENT_PASSTHROUGH = (
    "sample_id",
    "patient_id",
    "fusion_name",
    "five_prime_gene",
    "three_prime_gene",
    "five_prime_chromosome",
    "five_prime_breakpoint",
    "three_prime_chromosome",
    "three_prime_breakpoint",
    "five_prime_ensembl_transcript",
    "three_prime_ensembl_transcript",
    "junction_evidence",
    REJECTION_COLUMN,
)


def log(message: str) -> None:
    print(time.strftime("%H:%M:%S"), message, flush=True)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(path: Path, digest: str | None = None) -> Path:
    if not path.is_file():
        raise FileNotFoundError(f"required input is missing: {path}")
    if digest is not None and sha256(path) != digest:
        raise ValueError(f"{path} does not have the recorded SHA-256 {digest}")
    return path


def read_rows(path: Path) -> list[dict[str, str]]:
    opener: Callable[..., Any] = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_rows(path: Path, rows: list[dict[str, Any]], columns: list[str] | None = None) -> None:
    columns = columns or list(dict.fromkeys(key for row in rows for key in row))
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".gz":
        # mtime=0 so a re-run with the same content writes the same bytes.
        with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as packed:
            text = io.TextIOWrapper(packed, newline="")
            _write(text, rows, columns)
            text.flush()
            text.detach()
    else:
        with open(path, "w", newline="") as handle:
            _write(handle, rows, columns)


def _write(handle: Any, rows: list[dict[str, Any]], columns: list[str]) -> None:
    writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({key: "" if row.get(key) is None else row.get(key) for key in columns})


def annotation() -> GeneAnnotation:
    return GeneAnnotation.from_ucsc(*(require(path, digest) for path, digest in GENCODE.values()))


# --------------------------------------------------------------------------- inputs


def msk_rows() -> list[dict[str, str]]:
    """All MSK events; the shared-family rows must equal the committed ones."""
    rows = read_rows(require(MSK_ALL))
    committed = read_rows(require(MSK_COMMITTED))
    columns = list(committed[0])
    shared = sorted(tuple(r.get(c, "") for c in columns) for r in rows if r["pfam_family"])
    expected = sorted(tuple(r[c] for c in columns) for r in committed)
    if shared != expected:
        raise ValueError("the all-events MSK screen's shared-family rows differ from the committed")
    return rows


def msk_archive_tables() -> tuple[list[dict[str, str]], dict[str, str]]:
    """``data_sv.txt`` rows and sample -> patient, from the verified archive."""
    require(MSK_ARCHIVE, MSK_ARCHIVE_SHA256)
    with tarfile.open(MSK_ARCHIVE) as archive:

        def table(name: str) -> list[dict[str, str]]:
            member = archive.extractfile(f"msk_impact_50k_2026/{name}")
            if member is None:
                raise FileNotFoundError(name)
            lines = [
                line
                for line in io.TextIOWrapper(member, encoding="utf-8")
                if not line.startswith("#")
            ]
            return list(csv.DictReader(lines, delimiter="\t"))

        sv = table("data_sv.txt")
        samples = {r["SAMPLE_ID"]: r["PATIENT_ID"] for r in table("data_clinical_sample.txt")}
    return sv, samples


# --------------------------------------------------------------------------- QC


def pcawg_qc(
    rows: dict[tuple, list[dict[str, str]]], genes: GeneAnnotation
) -> dict[tuple, dict[str, Any]]:
    linked: dict[str, dict[str, list[LinkedSv]]] = defaultdict(lambda: defaultdict(list))
    donors_read = set()
    for sv in read_rows(require(PCAWG_AUDIT)):
        donors_read.add(sv["donor_unique_id"])
        ends = []
        for site in ("1", "2"):
            parsed = []
            for item in filter(None, sv[f"genes{site}"].split(";")):
                symbol, strand, _ = item.rsplit(":", 2)
                parsed.append((symbol, strand))
            ends.append(parsed)
        for a, a_strand in ends[0]:
            for b, b_strand in ends[1]:
                if a == b:
                    continue
                flag = orientation(a, a_strand, sv["strand1"], b, b_strand, sv["strand2"], a)
                five = {SENSE_SENSE: a, SENSE_REVERSED: b}.get(flag.kind or "")
                linked[sv["donor_unique_id"]][pair_key(a, b)].append(
                    LinkedSv(f"{sv['aliquot_id']}:{sv['sv_id']}", five)
                )
    result = {}
    for key, event in rows.items():
        row = event[0]
        orient = pcawg_orientation(row, genes)
        through = readthrough(
            genes,
            row["five_prime_gene"],
            row["three_prime_gene"],
            row["five_gene_id"] or None,
            row["three_gene_id"] or None,
        )
        donor = row["donor_unique_id"]
        partner = partner_sv(
            row["five_prime_gene"],
            row["three_prime_gene"],
            f"{row['aliquot_id']}:{row['sv_id']}",
            linked[donor] if donor in donors_read else None,
        )
        result[key] = qc_columns(orient, through, partner)
    return result


def pcawg_orientation(row: Mapping[str, str], genes: GeneAnnotation) -> Flag:
    """Sense check from the BEDPE strands, with each gene placed on the site it contains.

    Sites are matched to genes by GENCODE v19 gene body, not by the screen's
    breakpoint, so a blank or shared screen breakpoint does not decide it.
    """
    placed = {}
    for side, label in (("five_prime", "five"), ("three_prime", "three")):
        gene, problem = genes.gene(row[f"{side}_gene"], row[f"{label}_gene_id"] or None)
        if gene is None:
            return Flag(FLAG_NOT_ASSESSED, problem)
        placed[side] = (
            gene,
            {
                s
                for s in ("1", "2")
                if row[f"chrom{s}"] == gene.chromosome
                and row[f"end{s}"].isdigit()
                and gene.start <= int(row[f"end{s}"]) <= gene.end
            },
        )
    options = [(f, t) for f in placed["five_prime"][1] for t in placed["three_prime"][1] if f != t]
    if len(options) != 1:
        return Flag(
            FLAG_NOT_ASSESSED,
            f"{len(options)} ways to place the two genes on the two BEDPE sites",
        )
    five_site, three_site = options[0]
    return orientation(
        row["five_prime_gene"],
        row["five_gene_strand"],
        row[f"strand{five_site}"],
        row["three_prime_gene"],
        row["three_gene_strand"],
        row[f"strand{three_site}"],
        row["five_prime_gene"],
    )


def qc_columns(orient: Flag, through: Flag, partner: Flag) -> dict[str, Any]:
    return {
        "orientation_flag": orient.value,
        "orientation_class": orient.kind,
        "orientation_reason": orient.reason,
        "readthrough_flag": through.value,
        "readthrough_reason": through.reason,
        "partner_sv_flag": partner.value,
        "partner_sv_kind": partner.kind,
        "partner_sv_reason": partner.reason,
    }


def msk_qc(
    rows: dict[tuple, list[dict[str, str]]], genes: GeneAnnotation
) -> tuple[dict[tuple, dict[str, Any]], dict[str, Any], dict[tuple, dict[str, EndInput]]]:
    sv_rows, _ = msk_archive_tables()
    by_sample: dict[str, list[tuple[str, dict[str, str]]]] = defaultdict(list)
    linked: dict[str, dict[str, list[LinkedSv]]] = defaultdict(lambda: defaultdict(list))
    for index, sv in enumerate(sv_rows):
        sv_id = f"{sv['Sample_Id']}:row{index + 2}"
        by_sample[sv["Sample_Id"]].append((sv_id, sv))
        a, b = sv["Site1_Hugo_Symbol"], sv["Site2_Hugo_Symbol"]
        if not a or not b or a == b:
            continue
        flag = msk_sv_orientation(sv, a, b, genes)
        five = {SENSE_SENSE: a, SENSE_REVERSED: b}.get(flag.kind or "")
        # Linked within one tumour sample: a second sample of the same patient
        # usually re-reports the same SV, which is not a second junction.
        linked[sv["Sample_Id"]][pair_key(a, b)].append(LinkedSv(sv_id, five))
    result = {}
    msk_ends: dict[tuple, dict[str, EndInput]] = {}
    matches: Counter[str] = Counter()
    for key, event in rows.items():
        row = event[0]
        five, three = row["five_prime_gene"], row["three_prime_gene"]
        candidates = msk_candidates(row, by_sample)
        if len(candidates) != 1:
            matches["unmatched" if not candidates else "multiple"] += 1
            orient = Flag(
                FLAG_NOT_ASSESSED,
                f"{len(candidates)} raw SV rows match this event; cannot read its connection",
            )
            own = ""
        else:
            matches["unique"] += 1
            own, sv = candidates[0]
            orient = msk_sv_orientation(
                sv,
                five,
                three,
                genes,
                {five: row["five_prime_breakpoint"], three: row["three_prime_breakpoint"]},
            )
        through = readthrough(genes, five, three)
        partner = (
            partner_sv(five, three, own, linked[row["sample_id"]])
            if own
            else Flag(FLAG_NOT_ASSESSED, "event not matched to one raw SV row")
        )
        result[key] = qc_columns(orient, through, partner)
        msk_ends[key] = {
            side: msk_end(row, side, candidates[0][1] if len(candidates) == 1 else None)
            for side in ("five_prime", "three_prime")
        }
    return (
        result,
        {
            "raw_sv_rows": len(sv_rows),
            "raw_sv_columns": list(sv_rows[0]),
            "raw_breakpoint_type_values": dict(Counter(sv["Breakpoint_Type"] for sv in sv_rows)),
            "event_to_raw_sv_match": dict(matches),
        },
        msk_ends,
    )


def msk_sv_orientation(
    sv: Mapping[str, str],
    five: str,
    three: str,
    genes: GeneAnnotation,
    assigned: Mapping[str, str] | None = None,
) -> Flag:
    """Sense check of one raw MSK SV, ``five`` being the gene named 5'.

    Each gene is paired with the site its GENCODE gene body contains. In
    ``data_sv.txt`` the ``Site1/2_Hugo_Symbol`` columns are often ordered as the
    fusion is named (5' gene first) while ``Site1/2_Position``,
    ``Site1/2_Description`` and ``Connection_Type`` stay in the caller's site
    order, so pairing a symbol with the same-numbered position would read the
    wrong breakend direction for that gene.

    ``assigned`` maps each gene to the screen's breakpoint for it (the screen
    assigns positions by transcript locus); when both are given and each
    matches exactly one, distinct site position, that placement is used, else
    the gene-body placement.
    """
    signs = kept_sign_from_connection(sv["Connection_Type"])
    if signs is None:
        return Flag(FLAG_NOT_ASSESSED, f"unknown connection type {sv['Connection_Type']!r}")
    annotated = {}
    for symbol in (five, three):
        gene, problem = genes.gene(symbol)
        if gene is None:
            return Flag(FLAG_NOT_ASSESSED, problem)
        annotated[symbol] = gene
    sites = {s: (sv[f"Site{s}_Chromosome"], sv[f"Site{s}_Position"]) for s in ("1", "2")}
    placed: tuple[str, str] | None = None
    problem = ""
    if assigned and assigned.get(five) and assigned.get(three):
        by_position = [
            [s for s in sites if sites[s][1] == assigned[gene]] for gene in (five, three)
        ]
        if all(len(found) == 1 for found in by_position) and by_position[0] != by_position[1]:
            placed = (by_position[0][0], by_position[1][0])
    if placed is None:
        placed, problem = place_on_sites(annotated[five], annotated[three], sites)
    if placed is None:
        return Flag(FLAG_NOT_ASSESSED, problem)
    kept = {"1": signs[0], "2": signs[1]}
    return orientation(
        five,
        annotated[five].strand,
        kept[placed[0]],
        three,
        annotated[three].strand,
        kept[placed[1]],
        five,
    )


def msk_candidates(
    row: Mapping[str, str], by_sample: Mapping[str, list[tuple[str, dict[str, str]]]]
) -> list[tuple[str, dict[str, str]]]:
    """Raw SV rows of the sample naming both genes, narrowed by the screen's positions."""
    five, three = row["five_prime_gene"], row["three_prime_gene"]
    named = [
        (sv_id, sv)
        for sv_id, sv in by_sample.get(row["sample_id"], [])
        if {sv["Site1_Hugo_Symbol"], sv["Site2_Hugo_Symbol"]} == {five, three}
    ]
    known = {row["five_prime_breakpoint"], row["three_prime_breakpoint"]} - {""}
    return [
        (sv_id, sv) for sv_id, sv in named if known <= {sv["Site1_Position"], sv["Site2_Position"]}
    ]


def msk_end(row: Mapping[str, str], side: str, sv: Mapping[str, str] | None) -> EndInput:
    """A blank screen breakpoint is taken from the raw site naming this gene."""
    if row[f"{side}_breakpoint"]:
        return EndInput()
    if sv is None:
        return EndInput(breakpoint_problem="screen breakpoint blank; no unique raw SV row")
    gene = row[f"{side}_gene"]
    sites = [s for s in ("1", "2") if sv[f"Site{s}_Hugo_Symbol"] == gene]
    if len(sites) != 1 or not sv[f"Site{sites[0]}_Position"].isdigit():
        return EndInput(breakpoint_problem="screen breakpoint blank; raw site ambiguous")
    return EndInput(
        breakpoint=int(sv[f"Site{sites[0]}_Position"]), breakpoint_source="msk_raw_sv_site"
    )


def pcawg_end(
    row: Mapping[str, str], side: str, source: TranscriptModelSource, genes: GeneAnnotation
) -> EndInput:
    """The screen's identity and strand check on one end alone, and its coordinate."""
    label = "five" if side == "five_prime" else "three"
    gene = row[f"{side}_gene"]
    problem: str | None = None
    kind: str | None = None
    transcript = source.canonical(gene)
    expected = valid_gene_id(row[f"{label}_gene_id"])
    expected_strand = parse_strand(row[f"{label}_gene_strand"])
    if transcript is None:
        problem, kind = f"no canonical transcript mapping for {gene}", PROBLEM_MISSING
    elif expected is None or expected_strand is None:
        problem, kind = f"{gene}: malformed GENCODE gene ID or strand", PROBLEM_REJECTED
    else:
        directory = source._canonical_cache_dir
        symbol = source.current_symbol(gene)
        payload = (
            json.loads((directory / f"{symbol.upper()}.json").read_text()) if directory else {}
        )
        observed = str(payload.get("geneId") or "").split(".")[0]
        if observed != expected:
            problem = f"{gene}: canonical gene ID {observed or 'missing'} disagrees with {expected}"
            kind = PROBLEM_REJECTED
        elif {e.strand for e in transcript.exons} != {expected_strand}:
            problem = f"{gene}: canonical exon strand missing or inconsistent with breakend gene"
            kind = PROBLEM_REJECTED
    if row[f"{side}_breakpoint"]:
        return EndInput(problem, kind)
    # The screen found no breakpoint inside the canonical transcript's locus;
    # the BEDPE site this gene was paired on still has a coordinate.
    annotated, _ = genes.gene(gene, row[f"{label}_gene_id"] or None)
    sites = [
        s
        for s in ("1", "2")
        if annotated is not None
        and row[f"chrom{s}"] == annotated.chromosome
        and row[f"end{s}"].isdigit()
        and annotated.start <= int(row[f"end{s}"]) <= annotated.end
        and (row[f"strand{s}"] == annotated.strand) == (side == "five_prime")
    ]
    if len(sites) != 1:
        return EndInput(
            problem,
            kind,
            breakpoint_problem=f"screen breakpoint blank; {len(sites)} BEDPE sites fit {gene}",
        )
    return EndInput(
        problem, kind, breakpoint=int(row[f"end{sites[0]}"]), breakpoint_source="pcawg_bedpe_site"
    )


# --------------------------------------------------------------------------- events


def events_stage(cohort: str, workers: int) -> None:
    rows = read_rows(require(PCAWG_SCREEN)) if cohort == "pcawg_tcga_sv" else msk_rows()
    keys = KEY_COLUMNS[cohort]
    grouped: dict[tuple, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[tuple(row[k] for k in keys)].append(row)
    # Two screen events with the same key (same sample, genes and breakpoints)
    # are one event here; their rows are all kept in the family-row output.
    duplicate_keys = sum(
        len(event) != len({r["pfam_family"] for r in event}) for event in grouped.values()
    )
    log(f"{cohort}: {len(rows)} screen rows, {len(grouped)} events")
    source = TranscriptModelSource(BUILD, cache_dir=CACHES[cohort])
    windows = GenomicWindowSource(BUILD, WINDOW_CACHE)
    context = EventContext(
        source, windows, BUILD, PCAWG_PRECISION_NOTE if cohort == "pcawg_tcga_sv" else ""
    )
    genes = annotation()
    # Resolve every gene once, serially, so the transcript caches are filled in order.
    source.prefetch_canonical(
        sorted({r["five_prime_gene"] for r in rows} | {r["three_prime_gene"] for r in rows})
    )
    ends: dict[tuple, dict[str, EndInput]]
    if cohort == "pcawg_tcga_sv":
        qc = pcawg_qc(grouped, genes)
        qc_meta: dict[str, Any] = {}
        ends = {
            key: {side: pcawg_end(event[0], side, source, genes) for side in SIDES}
            for key, event in grouped.items()
        }
        qc_meta["per_end_check_vs_screen"] = per_end_agreement(grouped, ends)
        qc_meta["breakpoint_interval_source"] = pcawg_interval_source()
    else:
        qc, qc_meta, ends = msk_qc(grouped, genes)
    contested = [key for key, event in grouped.items() if contested_identity(event)]
    qc_meta["events_with_contested_identity_all_ends_voided"] = len(contested)
    ends = {key: void_contested_ends(grouped[key], ends[key]) for key in grouped}
    log("QC flags done")

    def assess(item: tuple[tuple, list[dict[str, str]]]) -> tuple[tuple, dict[str, Any]]:
        key, event = item
        scope = in_product_scope(event)
        columns = event_columns(context, event, build_products=scope, ends=ends[key])
        return key, {"product_scope": scope, **columns}

    computed: dict[tuple, dict[str, Any]] = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for index, (key, columns) in enumerate(pool.map(assess, grouped.items()), 1):
            computed[key] = columns
            if index % 1000 == 0:
                log(f"{index}/{len(grouped)} events")
    events = []
    family_rows = []
    for key, event in grouped.items():
        first = event[0]
        rejection = event_rejection(event)
        exclusion = qc_exclusion(rejection, computed[key])
        new = {
            **computed[key],
            **void_qc(qc[key], exclusion),
            EVENT_REJECTION_COLUMN: rejection or "",
            QC_EXCLUSION_COLUMN: exclusion or "",
        }
        events.append(
            {
                "cohort": cohort,
                "event_key": "|".join(key),
                **{name: first.get(name) for name in EVENT_PASSTHROUGH},
                REJECTION_COLUMN: rejection or "",
                "screen_classes": ";".join(sorted({r["reconstitution_class"] for r in event})),
                "screen_five_prime_break_location": first.get("five_prime_break_location"),
                "screen_three_prime_break_location": first.get("three_prime_break_location"),
                "screen_mechanisms": ";".join(sorted({r["junction_mechanism"] for r in event})),
                **screen_product_fields(event),
                **new,
            }
        )
        for row in event:
            clash = set(new) & set(row)
            if clash:
                raise ValueError(f"new columns would overwrite screen columns: {sorted(clash)}")
            if not row["pfam_family"]:
                continue
            family_rows.append(
                {
                    **row,
                    "event_key": "|".join(key),
                    **family_row_fields(row, rejection),
                    "retained_family_five_prime_status": family_retained_status(
                        new["retained_domains"], row["pfam_family"], "five_prime"
                    ),
                    "retained_family_three_prime_status": family_retained_status(
                        new["retained_domains"], row["pfam_family"], "three_prime"
                    ),
                    **new,
                }
            )
    write_rows(OUT / f"{cohort}.events.tsv.gz", events)
    write_rows(OUT / f"{cohort}.family_rows.tsv.gz", family_rows)
    identity = verify_family_rows(rows, family_rows)
    summary = summarize(events, family_rows)
    summary.update(
        cohort=cohort,
        genome_build=BUILD,
        screen_rows=len(rows),
        events_sharing_a_key_with_another_screen_event=duplicate_keys,
        identity_check=identity,
        qc_inputs=qc_meta,
        window_requests=windows.requests_made,
        window_failures=len(windows.failures),
        window_failure_examples=windows.failures[:20],
    )
    (OUT / f"{cohort}.summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    log(f"{cohort} done: {json.dumps(summary['locations']['by_region'])}")


SIDES = ("five_prime", "three_prime")


def pcawg_interval_source() -> dict[str, Any]:
    """What the open consensus archive offers for breakpoint uncertainty (checked, not assumed)."""
    require(PCAWG_CONSENSUS, PCAWG_CONSENSUS_SHA256)
    kinds: Counter[str] = Counter()
    headers: Counter[str] = Counter()
    rows = single_base = 0
    with tarfile.open(PCAWG_CONSENSUS, "r:gz") as archive:
        for member in archive.getmembers():
            if not member.isfile():
                continue
            name = member.name
            kinds[
                "bedpe.gz"
                if name.endswith(".bedpe.gz")
                else "md5"
                if name.endswith(".md5")
                else "vcf"
                if ".vcf" in name
                else "other"
            ] += 1
            if not name.endswith(".bedpe.gz"):
                continue
            stream = archive.extractfile(member)
            assert stream is not None
            with gzip.open(stream, "rt") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                headers["\t".join(reader.fieldnames or ())] += 1
                for row in reader:
                    rows += 1
                    single_base += (
                        int(row["end1"]) - int(row["start1"]) == 1
                        and int(row["end2"]) - int(row["start2"]) == 1
                    )
    columns = {c for header in headers for c in header.split("\t")}
    return {
        "archive": PCAWG_CONSENSUS_URL,
        "archive_sha256": PCAWG_CONSENSUS_SHA256,
        "members_by_kind": dict(kinds),
        "bedpe_headers": dict(headers),
        "bedpe_rows": rows,
        "bedpe_rows_with_single_base_breakends": single_base,
        "interval_or_precision_columns": sorted(
            c for c in columns if any(k in c.lower() for k in ("ci", "precis", "conf", "interval"))
        ),
    }


def per_end_agreement(
    grouped: Mapping[tuple, list[dict[str, str]]], ends: Mapping[tuple, Mapping[str, EndInput]]
) -> dict[str, int]:
    """The per-end check must agree with the screen's row-level verdict."""
    counts: Counter[str] = Counter()
    for key, event in grouped.items():
        screen_rejected = bool(event[0][REJECTION_COLUMN])
        failed = [side for side in SIDES if ends[key][side].problem]
        if screen_rejected and failed:
            counts["both_reject"] += 1
        elif not screen_rejected and not failed:
            counts["both_accept"] += 1
        elif screen_rejected:
            counts["screen_rejects_ends_pass"] += 1
        else:
            counts["screen_accepts_an_end_fails"] += 1
    if counts["screen_rejects_ends_pass"] or counts["screen_accepts_an_end_fails"]:
        raise ValueError(f"per-end identity check disagrees with the screen: {dict(counts)}")
    return dict(counts)


def verify_family_rows(
    screen: list[dict[str, str]], family_rows: list[dict[str, Any]]
) -> dict[str, Any]:
    """Every pre-existing column of every shared-family row is copied unchanged."""
    columns = list(screen[0])
    before = sorted(tuple(r[c] for c in columns) for r in screen if r["pfam_family"])
    after = sorted(tuple(r[c] for c in columns) for r in family_rows)
    if before != after:
        raise ValueError("a pre-existing screen column changed in the family-row output")
    return {"pre_existing_columns": len(columns), "rows": len(after), "identical": True}


# --------------------------------------------------------------------------- summaries


def _bin(distance: object) -> str:
    if not isinstance(distance, int):
        return "none"
    if distance <= 6:
        return "1-6"
    if distance <= 20:
        return "7-20"
    if distance <= 100:
        return "21-100"
    if distance <= 500:
        return "101-500"
    return ">500"


def _count(values: Any) -> dict[str, int]:
    """Counts keyed by ``str(value)``, so ``None`` is the key ``"None"``."""
    return {str(key): value for key, value in sorted(Counter(values).items(), key=str)}


def summarize(events: list[dict[str, Any]], family_rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Aggregates over validated events only; rejected and unlocated ends counted apart."""
    ends = []
    for event in events:
        for side in ("five_prime", "three_prime"):
            end = {k.removeprefix(f"{side}_"): v for k, v in event.items()}
            end["screen_break_location"] = event[f"screen_{side}_break_location"] or ""
            ends.append(end | {"side": side})
    located = [e for e in ends if e["location_status"] == "assessed"]
    intronic = [e for e in located if e["region"] == "intron"]
    deep = [
        e
        for e in intronic
        if e["distance_to_donor_nt"] > 100 and e["distance_to_acceptor_nt"] > 100
    ]
    unlocated = [e for e in ends if e["location_status"] != "assessed"]

    def reason_kind(end: Mapping[str, Any]) -> str:
        reason = end["location_reason"] or ""
        if "disagree on transcript identity" in reason:
            return "screen_rows_disagree_on_identity"
        if reason.startswith("transcript rejected"):
            return "transcript_rejected_identity_or_strand"
        if reason.startswith("no canonical transcript mapping"):
            return "no_canonical_transcript"
        if "not protein coding" in reason:
            return "canonical_transcript_not_protein_coding"
        if "breakpoint" in reason:
            return "no_breakpoint_coordinate"
        if end["region"] == "no_transcript_model":
            return "no_transcript_model_other"
        return "other"

    scope = [e for e in events if e["product_scope"] and not e[REJECTION_COLUMN]]
    retained = [e for e in scope if e["retained_status"] == "assessed"]
    rejected_events = [e for e in events if e[REJECTION_COLUMN]]
    return {
        "events": len(events),
        "events_rejected_transcript": len(rejected_events),
        "ends": len(ends),
        "locations": {
            "located_ends": len(located),
            "unlocated_ends": len(unlocated),
            "unlocated_by_reason": _count((reason_kind(e) for e in unlocated)),
            "unlocated_by_region": _count((e["region"] for e in unlocated)),
            "located_by_breakpoint_source": _count(
                (e["location_breakpoint_source"] for e in located)
            ),
            "located_ends_on_events_with_a_rejected_or_missing_partner": sum(
                bool(e[REJECTION_COLUMN]) for e in located
            ),
            "by_region": _count((e["region"] for e in ends)),
            "located_by_region_and_side": {
                side: _count((e["region"] for e in located if e["side"] == side))
                for side in ("five_prime", "three_prime")
            },
            "intronic_ends": len(intronic),
            "intronic_by_context": _count((e["intron_context"] for e in intronic)),
            "intronic_nearest_boundary_bins": dict(
                Counter(_bin(e["nearest_splice_boundary_nt"]) for e in intronic)
            ),
            "intronic_more_than_100_nt_from_both": len(deep),
            "ends_the_screen_located": sum(
                bool(e["screen_break_location"]) for e in ends if not e[REJECTION_COLUMN]
            ),
            "screen_location_values_copied_all_events": sum(
                bool(e["screen_break_location"]) for e in ends
            ),
            "screen_location_values_on_rejected_events": _count(
                e["fusion_name"] for e in ends if e["screen_break_location"] and e[REJECTION_COLUMN]
            ),
            "screen_located_ends_region_agreement": dict(
                Counter(
                    ("intron" in e["screen_break_location"]) == (e["region"] == "intron")
                    for e in located
                    if e["screen_break_location"]
                )
            ),
        },
        "products": {
            "events_in_product_scope": len(scope),
            "retained_status": _count((e["retained_status"] for e in scope)),
            "retained_not_applicable_reasons": dict(
                Counter(
                    e["retained_reason"] for e in scope if e["retained_status"] == "not_applicable"
                )
            ),
            "retained_not_assessed_reasons": dict(
                Counter(
                    (e["retained_reason"] or "").split(":")[0]
                    for e in scope
                    if e["retained_status"] == "not_assessed"
                )
            ),
            "retained_first_stop_region": dict(
                Counter(e["retained_first_stop_region"] for e in retained)
            ),
            # Before NMD: what the modelled sequence keeps, NOT evidence that a domain survives.
            "retained_any_domain_in_model_before_nmd": dict(
                Counter(str(e["retained_any_domain_survives"]) for e in retained)
            ),
            "retained_domain_survival_evidence": _count(
                e["retained_domain_survival_evidence"] for e in retained
            ),
            "alternative_retained_status": dict(
                Counter(e["alternative_convention_retained_status"] for e in scope)
            ),
            "splice_evidence_status": _count((e["splice_evidence_status"] for e in scope)),
            "cryptic_acceptor_rescue": _count((e["cryptic_acceptor_rescue"] for e in scope)),
            "family_rows": len(family_rows),
            "family_rows_spliced_basis": dict(
                Counter(
                    r["spliced_product_basis"] for r in family_rows if counts_in_family_aggregate(r)
                )
            ),
        },
        "qc": {
            flag: _count((e[flag] for e in events if not e[QC_EXCLUSION_COLUMN]))
            for flag in (
                "orientation_flag",
                "orientation_class",
                "readthrough_flag",
                "partner_sv_flag",
            )
        }
        | {
            "partner_sv_kind": dict(
                Counter(
                    e["partner_sv_kind"]
                    for e in events
                    if not e[QC_EXCLUSION_COLUMN] and e["partner_sv_flag"] == "flagged"
                )
            ),
            "rejected_events_not_counted": len(rejected_events),
            "missing_transcript_events_not_counted": sum(
                bool(e[QC_EXCLUSION_COLUMN]) and not e[REJECTION_COLUMN] for e in events
            ),
        },
        **additions_summary(events),
    }


def additions_summary(events: list[dict[str, Any]]) -> dict[str, Any]:
    """NMD, breakpoint resolution and NMD-aware domain survival (validated events only)."""
    valid = [e for e in events if not e[REJECTION_COLUMN]]
    scope = [e for e in valid if e["product_scope"]]
    spliced = [e for e in scope if e["screen_predicts_product"]]
    retained = [e for e in scope if e["retained_status"] == "assessed"]

    def nmd(group: list[dict[str, Any]], label: str) -> dict[str, Any]:
        assessed = [e for e in group if e[f"{label}_nmd_status"] == "assessed"]
        return {
            "products": len(group),
            "status": _count(e[f"{label}_nmd_status"] for e in group),
            "nmd_predicted_at_50_nt": _count(e[f"{label}_nmd_predicted"] for e in assessed),
            "nmd_predicted_at_55_nt": _count(
                e[f"{label}_nmd_predicted_at_55_nt"] for e in assessed
            ),
            "not_assessed_reasons": _count(
                e[f"{label}_nmd_reason"] for e in group if e[f"{label}_nmd_status"] != "assessed"
            ),
        }

    def survives(group: list[dict[str, Any]], *, nmd_aware: bool = True) -> dict[str, int]:
        return {
            "any_domain_survives": sum(
                counts_as_domain_survival(e)
                if nmd_aware
                else e["retained_any_domain_survives"] is True
                for e in group
            ),
            "whole_domain_kept": sum(
                (counts_as_domain_survival(e) or not nmd_aware)
                and any(d.endswith(":intact") for d in (e["retained_domains"] or "").split(";"))
                for e in group
            ),
        }

    escapes = [e for e in retained if e["retained_nmd_predicted"] == "no"]
    assert all(
        counts_as_domain_survival(e) == (e["retained_any_domain_survives"] is True) for e in escapes
    )
    determined = [e for e in escapes if e["retained_breakpoint_status"] == "determined"]
    ends = [(e, side) for e in valid for side in ("five_prime", "three_prime")]
    return {
        "nmd": {
            "rule": NMD_RULE,
            "threshold_nt": NMD_THRESHOLD_NT,
            "sensitivity_nt": NMD_SENSITIVITY_NT,
            "spliced": nmd(spliced, "spliced"),
            "retained": nmd(retained, "retained"),
        },
        "domain_survival": {
            "retained_assessed": len(retained),
            "modelled_before_nmd_not_survival_evidence": survives(retained, nmd_aware=False),
            "excluding_nmd_predicted_and_nmd_not_assessed": survives(escapes),
            "also_requiring_a_determined_breakpoint": survives(determined),
            "retained_products_escaping_nmd": len(escapes),
            "retained_products_escaping_nmd_with_determined_breakpoint": len(determined),
        },
        "breakpoint_resolution": {
            "ends": _count(e[f"{side}_breakpoint_resolution"] for e, side in ends),
            "end_reasons": _count(
                f"{e[f'{side}_breakpoint_resolution']}: {e[f'{side}_breakpoint_resolution_reason']}"
                for e, side in ends
            ),
            "spliced_product_events": _count(e["spliced_breakpoint_status"] for e in spliced),
            "retained_product_events": _count(e["retained_breakpoint_status"] for e in retained),
            "rejected_events_not_counted": len(events) - len(valid),
        },
    }


# --------------------------------------------------------------------------- sequence layer

SEQUENCE_CACHE = WORK / "sequence_cache"
PCAWG_COMMITTED_TIERS = Path("runs/pcawg_tcga_sv_screen_2026-11-13/domain_function_metrics.tsv.gz")
TIER_COLUMNS = (
    "tier",
    "tier_rules",
    "tier_missing_inputs",
    "chimera_domain_bits",
    "parent5_domain_bits",
    "ga_domain",
    "chimera_passes_ga",
    "chimera_match_coverage",
    "key_lost",
    "key_point_lost",
)


def _natural(item: str) -> list[Any]:
    return [int(part) if part.isdigit() else part for part in re.split(r"(\d+)", item)]


def canonical_feature_lists(metric: dict[str, Any]) -> None:
    """Sort the ``;``-joined UniProt feature lists (``key_*``) of one metrics row.

    The sequence layer orders key features by (start, end, type) only, so features
    at the same residue (e.g. two ligands of one binding site) come out in set order,
    which varies between runs. Sorting the items here makes the written files
    reproducible; no count, rule or tier depends on the order.
    """
    for column, value in metric.items():
        if column.startswith("key_") and isinstance(value, str) and ";" in value:
            metric[column] = ";".join(sorted(value.split(";"), key=_natural))


def sequence_stage(cohort: str) -> None:
    """The PR #155 sequence layer on spliced and retained-intron products (validated rows)."""
    events = {e["event_key"]: e for e in read_rows(require(OUT / f"{cohort}.events.tsv.gz"))}
    family = read_rows(require(OUT / f"{cohort}.family_rows.tsv.gz"))
    source = TranscriptModelSource(BUILD, cache_dir=CACHES[cohort])
    pairs: dict[tuple[str, str], dict[str, str]] = {}
    rejected_rows = 0
    for row in family:
        event = events[row["event_key"]]
        if row[REJECTION_COLUMN] or event[REJECTION_COLUMN]:
            rejected_rows += 1
            continue
        pairs.setdefault((row["event_key"], row["pfam_family"]), row)
    log(f"{cohort}: {len(pairs)} validated event/family pairs ({rejected_rows} rejected rows)")
    records: dict[str, ChimeraRecord] = {}
    built: list[dict[str, Any]] = []
    for (event_key, family_id), row in sorted(pairs.items()):
        event = events[event_key]
        entry: dict[str, Any] = {
            "event_key": event_key,
            "fusion_name": event["fusion_name"],
            "sample_id": event["sample_id"],
            "pfam_family": family_id,
            "screen_class": row["reconstitution_class"],
        }
        untranslated = spliced_sequence_status(row)
        if untranslated is None:
            core, problem = build_core(row, source)
            if core is not None:
                records[core.record_id] = core
            entry.update(
                spliced_record=core.record_id if core else None,
                spliced_status="record" if core else "not_assessed",
                spliced_reason=problem,
            )
        else:
            entry.update(
                spliced_record=None,
                spliced_status=untranslated[0],
                spliced_reason=untranslated[1],
            )
        if event["retained_status"] != "assessed":
            outcome = RetainedRecord(
                RETAINED_NOT_ASSESSED, f"retained product {event['retained_status']}"
            )
        else:
            gene = row["five_prime_gene"]
            resolved = source.resolve(
                gene, source_annotated_transcripts(row.get("source_annotation"), gene)
            )
            model, problem = source.model(resolved)
            if model is None:
                outcome = RetainedRecord(RETAINED_NOT_ASSESSED, problem or "no 5' model")
            elif model.transcript_id != event["five_prime_location_transcript"]:
                outcome = RetainedRecord(
                    RETAINED_NOT_ASSESSED,
                    f"{gene} resolves to {model.transcript_id}, the product used "
                    f"{event['five_prime_location_transcript']}",
                )
            else:
                outcome = retained_record(
                    family_id,
                    model,
                    event["retained_protein"],
                    int(event["retained_five_prime_cds_nt"]),
                )
        if outcome.record is not None:
            records[outcome.record.record_id] = outcome.record
        entry.update(
            retained_record=outcome.record.record_id if outcome.record else None,
            retained_status=outcome.status,
            retained_reason=outcome.reason,
            retained_nmd_predicted=event["retained_nmd_predicted"] or "not_assessed",
            retained_breakpoint_status=event["retained_breakpoint_status"],
            spliced_nmd_predicted=event["spliced_nmd_predicted"] or "not_assessed",
            spliced_breakpoint_status=event["spliced_breakpoint_status"],
        )
        built.append(entry)
    ordered = sorted(records.values(), key=lambda r: r.record_id)
    log(f"{len(ordered)} records to assess")
    hmms, hmm_problems = load_hmms(
        {r.pfam_family for r in ordered}, SEQUENCE_CACHE / "pfam_hmm", progress=log
    )
    uniprot = UniProtClient(SEQUENCE_CACHE / "uniprot")
    genes = sorted({g for r in ordered for g in (r.five.gene, r.three.gene)})
    uniprot.prefetch(genes)
    entries = {gene: uniprot.entry(gene) for gene in genes}
    structures, structure_problems = load_structures(
        {e.accession for e in entries.values() if e}, SEQUENCE_CACHE / "afdb", progress=log
    )
    metrics = assess_all(
        ordered, hmms, entries, structures, progress=log, structure_problems=structure_problems
    )
    for metric in metrics:
        canonical_feature_lists(metric)
    by_id = {m["record_id"]: m for m in metrics}
    for entry in built:
        for product in ("spliced", "retained"):
            metric = by_id.get(entry[f"{product}_record"] or "")
            for column in TIER_COLUMNS:
                entry[f"{product}_{column}"] = metric.get(column) if metric else None
            if metric is None:
                entry[f"{product}_tier"] = entry[f"{product}_status"]
    write_rows(OUT / f"{cohort}.sequence_layer.tsv.gz", built)
    write_tsv(metrics, OUT / f"{cohort}.sequence_layer_metrics.tsv.gz")
    cross_check: dict[str, Any] = {}
    if cohort == "pcawg_tcga_sv":
        committed = {r["record_id"]: r["tier"] for r in read_rows(PCAWG_COMMITTED_TIERS)}
        spliced_ids = {e["spliced_record"] for e in built if e["spliced_record"]}
        cross_check = {
            "committed_records": len(committed),
            "recomputed_spliced_records": len(spliced_ids),
            "same_record_id": len(spliced_ids & set(committed)),
            "same_tier": sum(
                by_id[i]["tier"] == committed[i] for i in spliced_ids & set(committed)
            ),
            "tier_changes": {
                i: f"{committed[i]} -> {by_id[i]['tier']}"
                for i in sorted(spliced_ids & set(committed))
                if by_id[i]["tier"] != committed[i]
            },
        }
    summary = {
        "cohort": cohort,
        "validated_event_family_pairs": len(pairs),
        "rejected_family_rows_not_counted": rejected_rows,
        "records_assessed": len(ordered),
        "spliced_status": _count(e["spliced_status"] for e in built),
        "spliced_tier": _count(e["spliced_tier"] for e in built if e["spliced_record"]),
        "retained_status": _count(e["retained_status"] for e in built),
        "retained_tier_by_nmd": {
            nmd: _count(
                e["retained_tier"]
                for e in built
                if e["retained_record"] and e["retained_nmd_predicted"] == nmd
            )
            for nmd in ("no", "yes", "not_assessed")
        },
        "retained_tier_rules_fired": _count(
            rule
            for e in built
            if e["retained_record"]
            for rule in (e["retained_tier_rules"] or "").split(";")
            if rule
        ),
        "spliced_vs_retained": _count(f"{e['spliced_tier']} | {e['retained_tier']}" for e in built),
        "pcawg_committed_spliced_tier_cross_check": cross_check,
        "hmm_problems": hmm_problems,
        "uniprot_release": uniprot.release,
        "uniprot_genes_without_entry": sorted(g for g, e in entries.items() if e is None),
        "afdb_problems": structure_problems,
        "afdb_model_versions": sorted(
            {s.model_version for s in structures.values() if s is not None}
        ),
        "pfam_release": fetch_pfam_release(),
    }
    (OUT / f"{cohort}.sequence_layer.summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    log(f"{cohort} sequence layer done: {summary['retained_tier_by_nmd']}")


# --------------------------------------------------------------------------- orientation audit

BEFORE_COMMIT = "d07f95f4c2cc9c6c843857332866209111791ca3"
OLD_REVERSED = "sense_sense_reversed_partners"
_DESCRIPTION_GENE = re.compile(r"(?:^|\s)(?:of|Of)\s+([A-Za-z0-9.\-]+)\(([+-])\)")


def description_gene(text: str) -> str | None:
    """The gene a ``Site*_Description`` names (``Intron of ERG(-): ...`` -> ``ERG``)."""
    found = _DESCRIPTION_GENE.search(text or "")
    return found.group(1) if found else None


REVIEW_BASE_COMMIT = "f0c230802eae81dc6e14f35378e79379f98a9a4b"
"""Head reviewed in review round 2 (Codex); the review audit compares against it."""
REVIEW_NAMED = (
    "MAP3K3::STRADA",
    "GNA14::GNAQ",
    "ABCA6::ABCA10",
    "AKR1C2::AKR1C3",
    "KIAA1919::SLC16A10",
    "NFASC::NTRK1",
    "LNPEP::ERAP2",
    "ISY1::ISY1-RAB43",
    "CHURC1::CHURC1-FNTB",
    "FLI1::ERG",
    "GABPA::ERG",
    "HCK::LYN",
    "STAT5B::STAT5A",
    "CDKN2B::CDKN2A",
)


def _rows_at(commit: str, path: str) -> list[dict[str, str]]:
    payload = subprocess.run(["git", "show", f"{commit}:{path}"], capture_output=True, check=True)
    return list(
        csv.DictReader(io.StringIO(gzip.decompress(payload.stdout).decode()), delimiter="\t")
    )


def _column_changes(old: list[dict[str, str]], new: list[dict[str, Any]]) -> dict[str, Any]:
    if len(old) != len(new):
        raise ValueError(f"row count changed: {len(old)} -> {len(new)}")
    columns = list(old[0]) if old else []
    changed: Counter[str] = Counter()
    for before, after in zip(old, new, strict=True):
        for column in columns:
            if column in after and before[column] != after[column]:
                changed[column] += 1
    return {
        "rows": len(new),
        "columns_before": len(columns),
        "columns_after": len(new[0]) if new else 0,
        "columns_removed": [c for c in columns if new and c not in new[0]],
        "rows_changed_by_column": dict(sorted(changed.items())),
    }


def _rescue_kind(item: str) -> str:
    if "would insert" in item:
        return f"inserted intron > {RESCUE_MAX_INSERT_NT} nt"
    if "fetch failed" in item:
        return "sequence fetch failed"
    if "non-coding exon before the CDS" in item:
        return "acceptor in a non-coding exon before the CDS (previously called negative)"
    if "would need an exon that is not modelled" in item:
        return "acceptor past a non-final coding exon (previously skipped silently)"
    if "could be a stop" in item:
        return "possible stop (ambiguous base) before the 3' CDS"
    if "is not modelled" in item:
        return "3' break in a UTR or outside the transcript (previously skipped silently)"
    if "outside ACGT" in item:
        return "ambiguous bases in the inserted sequence"
    return "other"


REVIEW_ROUNDS = {
    "round2": (REVIEW_BASE_COMMIT, "review_round2_changes.summary.json"),
    "round3": (
        "7395365cdc31b37aa47385af7cd4759645a03b1b",
        "review_round3_changes.summary.json",
    ),
}
TRANSITION_COLUMNS = (
    "orientation_flag",
    "readthrough_flag",
    "partner_sv_flag",
    "screen_predicts_product",
    "spliced_product_basis",
    "cryptic_acceptor_rescue",
    "spliced_nmd_status",
    "retained_nmd_status",
    "retained_status",
    "splice_evidence_status",
    "five_prime_donor_status",
    "three_prime_acceptor_status",
    "spliced_breakpoint_status",
    "retained_breakpoint_status",
)


def _transitions(
    old: list[dict[str, str]], new: list[dict[str, str]], columns: tuple[str, ...]
) -> dict[str, dict[str, int]]:
    found = {}
    for column in columns:
        moved = _count(
            f"{a.get(column, '')} -> {b.get(column, '')}"
            for a, b in zip(old, new, strict=True)
            if a.get(column, "") != b.get(column, "")
        )
        if moved:
            found[column] = moved
    return found


def review_audit_stage(round_name: str) -> None:
    """Before/after of one review round, from the committed outputs at its base commit."""
    base_commit, out_name = REVIEW_ROUNDS[round_name]
    out: dict[str, Any] = {"base_commit": base_commit, "cohorts": {}}
    for cohort in KEY_COLUMNS:
        events_path = OUT / f"{cohort}.events.tsv.gz"
        family_path = OUT / f"{cohort}.family_rows.tsv.gz"
        old = _rows_at(base_commit, str(events_path))
        new = read_rows(require(events_path))
        old_family = _rows_at(base_commit, str(family_path))
        new_family = read_rows(require(family_path))
        if [e["event_key"] for e in old] != [e["event_key"] for e in new]:
            raise ValueError(f"{cohort}: event order changed")
        rejected = [(a, b) for a, b in zip(old, new, strict=True) if b[REJECTION_COLUMN]]
        qc = {
            flag: {
                "pass_before": sum(a[flag] == "pass" for a, _ in rejected),
                "flagged_before": sum(a[flag] == "flagged" for a, _ in rejected),
                "pass_after": sum(b[flag] == "pass" for _, b in rejected),
                "flagged_after": sum(b[flag] == "flagged" for _, b in rejected),
            }
            for flag in ("orientation_flag", "readthrough_flag", "partner_sv_flag")
        }
        rescue: Counter[str] = Counter()
        kinds: Counter[str] = Counter()
        for a, b in zip(old, new, strict=True):
            if a["cryptic_acceptor_rescue"] == b["cryptic_acceptor_rescue"]:
                continue
            rescue[f"{a['cryptic_acceptor_rescue']} -> {b['cryptic_acceptor_rescue']}"] += 1
            unassessed = [
                item
                for item in (b["cryptic_acceptor_rescue_detail"] or "").split("; ")
                if item.endswith("(not assessed)")
            ]
            kinds[" + ".join(sorted({_rescue_kind(i) for i in unassessed}))] += 1
        status: dict[str, dict[str, int]] = {}
        for label in ("spliced", "retained"):
            column = f"{label}_breakpoint_status"
            status[label] = _count(
                f"{a[column]} -> {b[column]}"
                for a, b in zip(old, new, strict=True)
                if a[column] != b[column]
            )
        named = []
        stable = ("cryptic_acceptor_rescue_detail",)
        for a, b in zip(old, new, strict=True):
            if a["fusion_name"] not in REVIEW_NAMED or b["product_scope"] != "True":
                continue
            moved = {
                k: [a[k], b[k]]
                for k in a
                if k in b and a[k] != b[k] and not k.endswith("reason") and k not in stable
            }
            if moved:
                named.append(
                    {"fusion": a["fusion_name"], "sample": a["sample_id"], "changes": moved}
                )
        product = [
            a["event_key"]
            for a, b in zip(old, new, strict=True)
            if b[REJECTION_COLUMN] and a["screen_predicts_product"] == "True"
        ]
        support = [
            r["event_key"]
            for r in new_family
            if r[EVENT_REJECTION_COLUMN] and not r[REJECTION_COLUMN]
        ]
        missing = [
            (a, b)
            for a, b in zip(old, new, strict=True)
            if (b.get(QC_EXCLUSION_COLUMN) or "").startswith("transcript missing")
        ]
        out["cohorts"][cohort] = {
            "event_transitions": _transitions(old, new, TRANSITION_COLUMNS),
            "family_row_transitions": _transitions(
                old_family, new_family, ("spliced_product_basis", "cryptic_acceptor_rescue")
            ),
            "missing_transcript_events": len(missing),
            "qc_on_missing_transcript_events": {
                flag: {
                    "pass_before": sum(a[flag] == "pass" for a, _ in missing),
                    "flagged_before": sum(a[flag] == "flagged" for a, _ in missing),
                    "not_assessed_before": sum(a[flag] == "not_assessed" for a, _ in missing),
                    "pass_after": sum(b[flag] == "pass" for _, b in missing),
                    "flagged_after": sum(b[flag] == "flagged" for _, b in missing),
                }
                for flag in ("orientation_flag", "readthrough_flag", "partner_sv_flag")
            },
            "events_with_three_passes_before_voided": sum(
                all(
                    a[f] == "pass"
                    for f in ("orientation_flag", "readthrough_flag", "partner_sv_flag")
                )
                for a, _ in missing
            ),
            "rejected_events": len(rejected),
            "qc_on_rejected_events": qc,
            "rejected_events_publishing_a_screen_product_before": product,
            "accepted_rows_of_rejected_events_with_support_voided": len(support),
            "accepted_rows_of_rejected_events_event_keys": sorted(set(support)),
            "product_scope_true_on_rejected_events_before": sum(
                a["product_scope"] == "True" for a, _ in rejected
            ),
            "rescue_transitions": dict(rescue),
            "rescue_unassessed_kinds": dict(kinds),
            "product_breakpoint_status_transitions": status,
            "retained_status_transitions": _count(
                f"{a['retained_status']} -> {b['retained_status']}"
                for a, b in zip(old, new, strict=True)
                if a["retained_status"] != b["retained_status"]
            ),
            "splice_site_status_transitions": _count(
                f"{side}: {a[side]} -> {b[side]}"
                for a, b in zip(old, new, strict=True)
                for side in ("five_prime_donor_status", "three_prime_acceptor_status")
                if a[side] != b[side]
            ),
            "named_case_changes": named,
            "columns_vs_review_base": {
                "events": _column_changes(old, new),
                "family_rows": _column_changes(old_family, new_family),
            },
            "columns_vs_before_additions": {
                "events": _column_changes(_rows_at(BEFORE_COMMIT, str(events_path)), new),
                "family_rows": _column_changes(
                    _rows_at(BEFORE_COMMIT, str(family_path)), new_family
                ),
            },
        }
        old_sequence = _rows_at(base_commit, str(OUT / f"{cohort}.sequence_layer.tsv.gz"))
        new_sequence = read_rows(require(OUT / f"{cohort}.sequence_layer.tsv.gz"))
        out["cohorts"][cohort]["sequence_spliced_status_by_screen_class"] = _count(
            f"{a['screen_class']}: {a['spliced_status']} -> {b['spliced_status']}"
            for a, b in zip(old_sequence, new_sequence, strict=True)
            if a["spliced_status"] != b["spliced_status"]
        )
        for name in ("sequence_layer.summary.json",):
            then = json.loads(
                subprocess.run(
                    ["git", "show", f"{base_commit}:{OUT / f'{cohort}.{name}'}"],
                    capture_output=True,
                    check=True,
                ).stdout
            )
            now = json.loads((OUT / f"{cohort}.{name}").read_text())
            out["cohorts"][cohort]["sequence_summary_before_after"] = {
                key: {"before": then.get(key), "after": now.get(key)}
                for key in (
                    "spliced_status",
                    "spliced_tier",
                    "spliced_vs_retained",
                    "retained_status",
                )
                if then.get(key) != now.get(key)
            }
        for suffix in ("sequence_layer", "sequence_layer_metrics"):
            path = OUT / f"{cohort}.{suffix}.tsv.gz"
            out["cohorts"][cohort][f"{suffix}_vs_review_base"] = _column_changes(
                _rows_at(base_commit, str(path)), read_rows(require(path))
            )
    (OUT / out_name).write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    log("review audit done")


SITE_ORDER_COMMIT = "7395365cdc31b37aa47385af7cd4759645a03b1b"
"""Last export whose orientation columns are the site-pairing fix alone (before round 3's
missing-transcript QC voiding)."""


def orientation_audit_stage() -> None:
    """Why the first MSK run flagged events as reversed partners, and what the fix changed."""
    old_path = "runs/intron_splice_model_2026-12-03/msk_impact_50k_2026.events.tsv.gz"
    payload = subprocess.run(
        ["git", "show", f"{BEFORE_COMMIT}:{old_path}"], capture_output=True, check=True
    ).stdout
    old = {
        e["event_key"]: e
        for e in csv.DictReader(io.StringIO(gzip.decompress(payload).decode()), delimiter="\t")
    }
    new = {e["event_key"]: e for e in read_rows(require(OUT / "msk_impact_50k_2026.events.tsv.gz"))}
    sv_rows, _ = msk_archive_tables()
    by_sample: dict[str, list[tuple[str, dict[str, str]]]] = defaultdict(list)
    for index, sv in enumerate(sv_rows):
        by_sample[sv["Sample_Id"]].append((f"{sv['Sample_Id']}:row{index + 2}", sv))
    layout: Counter[str] = Counter()
    for sv in sv_rows:
        a, b = sv["Site1_Hugo_Symbol"], sv["Site2_Hugo_Symbol"]
        d1, d2 = (
            description_gene(sv["Site1_Description"]),
            description_gene(sv["Site2_Description"]),
        )
        if not a or not b or a == b:
            layout["same_gene_or_blank_symbol"] += 1
        elif (d1, d2) == (a, b):
            layout["symbols_in_site_order"] += 1
        elif (d1, d2) == (b, a):
            layout["symbols_swapped_relative_to_sites"] += 1
        else:
            layout["description_names_no_symbol_or_one_side_only"] += 1
    # The site-pairing fix's own result is the classification as exported at
    # SITE_ORDER_COMMIT; later rounds void QC for other reasons (a missing
    # transcript), which the current-export fields below show separately.
    exported = new
    new = {
        e["event_key"]: e
        for e in _rows_at(SITE_ORDER_COMMIT, str(OUT / "msk_impact_50k_2026.events.tsv.gz"))
    }
    rows = []
    for key, before in sorted(old.items()):
        if before["orientation_class"] != OLD_REVERSED:
            continue
        after = new[key]
        candidates = msk_candidates(before, by_sample)
        sv = candidates[0][1] if len(candidates) == 1 else {}
        rows.append(
            {
                "event_key": key,
                "fusion_name": before["fusion_name"],
                "five_prime_gene": before["five_prime_gene"],
                "three_prime_gene": before["three_prime_gene"],
                "before_orientation_class": before["orientation_class"],
                "after_orientation_class": after["orientation_class"],
                "after_orientation_reason": after["orientation_reason"],
                "exported_orientation_flag_now": exported[key]["orientation_flag"],
                "qc_exclusion_reason_now": exported[key].get(QC_EXCLUSION_COLUMN) or "",
                "sv_class": sv.get("Class"),
                "connection_type": sv.get("Connection_Type"),
                "site1_hugo_symbol": sv.get("Site1_Hugo_Symbol"),
                "site1_description_gene": description_gene(sv.get("Site1_Description", "")),
                "site2_hugo_symbol": sv.get("Site2_Hugo_Symbol"),
                "site2_description_gene": description_gene(sv.get("Site2_Description", "")),
                "event_info": sv.get("Event_Info"),
            }
        )
    write_rows(OUT / "msk_orientation_audit.tsv.gz", rows)
    genes: Counter[str] = Counter()
    for row in rows:
        genes[row["five_prime_gene"]] += 1
        genes[row["three_prime_gene"]] += 1
    swapped = sum(
        row["site1_description_gene"] == row["site2_hugo_symbol"]
        and row["site2_description_gene"] == row["site1_hugo_symbol"]
        for row in rows
    )
    before_counts = Counter(e["orientation_class"] or "None" for e in old.values())
    after_counts = Counter(e["orientation_class"] or "None" for e in new.values())
    summary = {
        "before_commit": BEFORE_COMMIT,
        "events_before_flagged_reversed": len(rows),
        "of_which_symbols_swapped_relative_to_site_coordinates": swapped,
        "after_class_of_those_events": _count(r["after_orientation_class"] for r in rows),
        "site_order_result_commit": SITE_ORDER_COMMIT,
        "of_those_events_qc_now_void": _count(
            r["qc_exclusion_reason_now"].split(" (")[0]
            for r in rows
            if r["qc_exclusion_reason_now"]
        ),
        "orientation_flag_exported_now": dict(
            Counter(e["orientation_flag"] for e in exported.values())
        ),
        "orientation_class_exported_now": dict(
            Counter(e["orientation_class"] or "None" for e in exported.values())
        ),
        "sv_class_and_connection": _count(f"{r['sv_class']} {r['connection_type']}" for r in rows),
        "top_genes": genes.most_common(15),
        "top_fusions": Counter(r["fusion_name"] for r in rows).most_common(15),
        "events_with_gene": {g: genes.get(g, 0) for g in ("FGFR2", "ETV6")},
        "raw_sv_symbol_layout": dict(layout),
        "orientation_class_before": dict(before_counts),
        "orientation_class_after": dict(after_counts),
        "orientation_flag_before": dict(Counter(e["orientation_flag"] for e in old.values())),
        "orientation_flag_after": dict(Counter(e["orientation_flag"] for e in new.values())),
        "transitions": _count(
            f"{old[k]['orientation_class'] or 'None'} -> {new[k]['orientation_class'] or 'None'}"
            for k in old
        ),
    }
    (OUT / "msk_orientation_audit.summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n"
    )
    log(f"orientation audit: {len(rows)} events; after {summary['after_class_of_those_events']}")


# --------------------------------------------------------------------------- census


def _payload(cache: Path, gene: str) -> dict | None:
    path = cache / f"{gene.upper()}.json"
    if not path.exists():
        return None
    return json.loads(path.read_text())


def census_stage(extra_genes: list[str]) -> None:
    families: set[str] = set()
    universe: dict[str, set[str]] = {"GRCh37": set(), "GRCh38": set()}
    for path in (PCAWG_SCREEN, MSK_COMMITTED):
        for row in read_rows(require(path)):
            if row["pfam_family"]:
                families.add(row["pfam_family"])
    for row in read_rows(require(MSK_ALL)) + read_rows(require(PCAWG_SCREEN)):
        if not row.get(REJECTION_COLUMN):
            universe["GRCh37"] |= {row["five_prime_gene"], row["three_prime_gene"]}
    for path in RNA_SCREENS.values():
        for row in read_rows(require(path)):
            if row["pfam_family"]:
                families.add(row["pfam_family"])
            if not row.get(REJECTION_COLUMN):
                universe["GRCh38"] |= {row["five_prime_gene"], row["three_prime_gene"]}
    for build in universe:
        universe[build] |= set(extra_genes)
    caches = {
        "GRCh37": CACHES["msk_impact_50k_2026"],
        "GRCh38": WORK / "cache_rna_GRCh38",
    }
    records = []
    lookup_counts: Counter[str] = Counter()
    for build, genes in universe.items():
        source = TranscriptModelSource(build, cache_dir=caches[build])
        pcawg = CACHES["pcawg_tcga_sv"] / "genome_nexus_canonical_transcripts_mskcc" / "GRCh37"
        missing = []
        for gene in sorted(genes):
            payload = None
            if build == "GRCh37":
                payload = _payload(pcawg, source.current_symbol(gene))
            if payload is None:
                missing.append(gene)
        source.prefetch_canonical(missing)
        for gene in sorted(genes):
            payload = _payload(pcawg, gene) if build == "GRCh37" else None
            transcript = parse_canonical_transcript(payload) if payload else source.canonical(gene)
            lookup_counts[f"{build}:{'found' if transcript else 'no_transcript'}"] += 1
            for record in domain_boundaries(gene, transcript, build):
                if record.family and record.family not in families:
                    continue
                records.append(
                    {
                        "genome_build": build,
                        "gene": gene,
                        "transcript": record.transcript_id,
                        "pfam_family": record.family,
                        "start_aa": record.start_aa,
                        "end_aa": record.end_aa,
                        "status": record.status,
                        "reason": record.reason,
                        "internal_boundaries_cds": ",".join(map(str, record.internal_boundaries)),
                        "has_domain_internal_intron": record.has_internal_intron,
                        "requested_extra_gene": gene in extra_genes,
                    }
                )
    write_rows(OUT / "domain_intron_census_domains.tsv.gz", records)
    by_family: dict[tuple[str, str], dict[str, set[str]]] = defaultdict(
        lambda: {"with": set(), "without": set(), "not_assessed": set()}
    )
    for record in records:
        if not record["pfam_family"]:
            continue
        key = (record["genome_build"], record["pfam_family"])
        gene = record["gene"]
        if record["status"] != "assessed":
            by_family[key]["not_assessed"].add(gene)
        elif record["has_domain_internal_intron"]:
            by_family[key]["with"].add(gene)
        else:
            by_family[key]["without"].add(gene)
    table = []
    for (build, family), groups in sorted(by_family.items()):
        # A gene with several copies: "with" if any copy has an internal intron.
        without = groups["without"] - groups["with"]
        not_assessed = groups["not_assessed"] - groups["with"] - without
        table.append(
            {
                "genome_build": build,
                "pfam_family": family,
                "genes_with_domain_internal_intron": len(groups["with"]),
                "genes_without": len(without),
                "genes_not_assessed": len(not_assessed),
                "genes_with": ",".join(sorted(groups["with"])),
                "genes_without_list": ",".join(sorted(without)),
                "genes_not_assessed_list": ",".join(sorted(not_assessed)),
            }
        )
    write_rows(OUT / "domain_intron_census.tsv", table)
    (OUT / "domain_intron_census.summary.json").write_text(
        json.dumps(
            {
                "families_in_screens": len(families),
                "family_build_rows": len(table),
                "gene_universe": {b: len(g) for b, g in universe.items()},
                "extra_genes": extra_genes,
                "transcript_lookups": dict(lookup_counts),
                "domain_records": dict(Counter(r["status"] for r in records)),
            },
            indent=2,
            sort_keys=True,
        )
        + "\n"
    )
    log(f"census: {len(table)} family/build rows")


def manifest_stage() -> None:
    """Inputs, their SHA-256, caches and the commands that made this run."""
    inputs = {
        "pcawg_domain_screen": PCAWG_SCREEN,
        "pcawg_breakend_gene_audit": PCAWG_AUDIT,
        "msk_committed_domain_screen": MSK_COMMITTED,
        "msk_all_events_domain_screen": MSK_ALL,
        "msk_archive": MSK_ARCHIVE,
        **{f"gencode_v19_{name}": path for name, (path, _) in GENCODE.items()},
        "maxentpy_source_archive": INPUTS / "maxentpy_b5e69aa.tar.gz",
        "pcawg_consensus_sv_open_archive": PCAWG_CONSENSUS,
        "pcawg_committed_sequence_tiers": PCAWG_COMMITTED_TIERS,
        **{f"rna_screen_{name}": path for name, path in RNA_SCREENS.items()},
    }
    manifest = {
        "run": OUT.name,
        "genome_build": "GRCh37 (PCAWG, MSK-IMPACT); census also GRCh38 for the RNA screens",
        "inputs": {
            name: {"path": str(path), "sha256": sha256(require(path))}
            for name, path in inputs.items()
        },
        "input_notes": {
            "msk_all_events_domain_screen": (
                "domain-screen re-run on msk_archive without --omit-unshared-rows; its "
                "shared-family rows are checked content-identical to the committed MSK "
                "screen before every events stage"
            ),
            "gencode_v19_tags": (
                "http://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/"
                "wgEncodeGencodeTagV19.txt.gz, downloaded 2026-12-03"
            ),
            "pcawg_consensus_sv_open_archive": (
                f"{PCAWG_CONSENSUS_URL} (the archive the PCAWG screen read; scanned for "
                "breakpoint-interval fields)"
            ),
            "maxentpy_source_archive": (
                "https://github.com/kepbod/maxentpy commit "
                "b5e69aadd745fcd9ee65c9dd0ff21b902a63a825 (MIT); its maxent/ directory holds "
                "the original Burge lab Perl scripts used for the parity check"
            ),
        },
        "caches": {
            "transcripts_pcawg": str(CACHES["pcawg_tcga_sv"]),
            "transcripts_msk": str(CACHES["msk_impact_50k_2026"]),
            "transcripts_rna_GRCh38": str(WORK / "cache_rna_GRCh38"),
            "ensembl_windows": str(WINDOW_CACHE / "ensembl_region" / BUILD),
            "sequence_layer": str(SEQUENCE_CACHE),
            "note": (
                "transcript caches are build-stamped copies of the caches the committed "
                "screens used; window cache holds only validated windows"
            ),
        },
        "commands": [
            "caffeinate -i .venv/bin/python -I -m cfh.cli domain-screen "
            "runs/.intron_splice_work/inputs/msk_impact_50k_2026.tar.gz --cohort "
            "msk_impact_50k_2026 --genome-build GRCh37 --input-format cbioportal-sv --mode "
            "any-domain --genome-nexus-batch-size 200 --output-dir "
            "runs/.intron_splice_work/msk_all_events --cache-dir "
            "runs/.intron_splice_work/cache_msk_GRCh37",
            "uv run python scripts/maxentscan_parity.py --perl-dir "
            "runs/.intron_splice_work/maxentscan_perl --out runs/intron_splice_model_2026-12-03",
            "uv run python scripts/intron_splice_model.py --stage events --cohort "
            "msk_impact_50k_2026",
            "uv run python scripts/intron_splice_model.py --stage events --cohort pcawg_tcga_sv",
            "uv run python scripts/intron_splice_model.py --stage sequence --cohort "
            "msk_impact_50k_2026",
            "uv run python scripts/intron_splice_model.py --stage sequence --cohort pcawg_tcga_sv",
            "uv run python scripts/intron_splice_model.py --stage orientation-audit",
            "uv run python scripts/intron_splice_model.py --stage review-audit "
            "--review-round round2  # recorded at 7395365; not rerun after round 3",
            "uv run python scripts/intron_splice_model.py --stage review-audit "
            "--review-round round3",
            "uv run python scripts/intron_splice_model.py --stage census --extra-genes FEV",
            "uv run python scripts/intron_splice_model.py --stage manifest",
            "uv run python scripts/intron_splice_model_report.py",
        ],
    }
    (OUT / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--stage",
        choices=(
            "events",
            "sequence",
            "orientation-audit",
            "review-audit",
            "census",
            "manifest",
        ),
        required=True,
    )
    parser.add_argument("--cohort", choices=tuple(KEY_COLUMNS))
    parser.add_argument("--review-round", choices=tuple(REVIEW_ROUNDS), default="round3")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--extra-genes", nargs="*", default=[])
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if args.stage in ("events", "sequence"):
        if not args.cohort:
            parser.error(f"--cohort is required for --stage {args.stage}")
        if args.stage == "events":
            events_stage(args.cohort, args.workers)
        else:
            sequence_stage(args.cohort)
    elif args.stage == "orientation-audit":
        orientation_audit_stage()
    elif args.stage == "review-audit":
        review_audit_stage(args.review_round)
    elif args.stage == "census":
        census_stage(args.extra_genes)
    else:
        manifest_stage()
