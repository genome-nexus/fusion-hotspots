"""A retained-intron protein as input to the sequence layer (:mod:`cfh.domain_function`).

The sequence layer scores a *chimeric* domain: the 5' parent's residues up to
the junction followed by the 3' parent's. A retained-intron product never
reaches the 3' partner's coding sequence in these cohorts (its first stop is in
the 5' CDS, the 5' intron or the 3' intron), so the only parent residues it
carries are the 5' partner's, followed by intron-encoded residues up to the
stop. This module builds a :class:`~cfh.domain_function.record.ChimeraRecord`
for that protein so the existing assessment (:func:`cfh.domain_function.run.
assess_all`: Pfam/HMMER score against the family's gathering threshold and the
parents, UniProt key-residue retention, SCHEMA-like contacts, the HEURISTIC
tier) runs on it unchanged:

- ``five``: the 5' parent's copy of the family (the last copy starting at or
  before the last 5'-encoded residue), with its junction at that residue;
- ``three``: the same 5' parent copy again. No 3' partner residue is in the
  protein, so the only reference the retained domain can be compared with is
  the 5' parent's own; the 3' slot's junction residue is set past the end of
  the parent protein (``len(parent protein) + 1``), so it contributes no
  residue and the intron-encoded residues are never placed on a parent column;
- the chimeric domain spans the 5' copy's residues, cut at the stop.

Caveats the report states: the tier rules were written for two-parent
chimeras; ``U7_junction_outside_hit`` fires by construction when the 5' copy
ends before the retained junction (the domain is then whole and simply does
not reach the junction), so tier counts are reported with the rules that fired.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

from cfh.domain_function.record import (
    NOT_ASSESSED_SELENOPROTEIN,
    TRANSLATED_CLASSES,
    ChimeraRecord,
    ParentDomain,
    record_key,
    sequence_key,
)
from cfh.mapping.junction_domain_classifier import (
    NOT_SPLIT_ON_BOTH,
    OUT_OF_FRAME,
    PREMATURE_STOP_AT_JUNCTION,
)
from cfh.mapping.junction_translation import (
    MECHANISM_MID_EXON,
    MECHANISM_SPLICE,
    TranscriptModel,
)

RETAINED_CLASS = "retained_intron_product"

SPLICED_RECORD = "record"
SPLICED_NO_CHIMERIC_DOMAIN = "no_chimeric_domain"
SPLICED_NOT_ASSESSED = "not_assessed"
MEASURED_WITHOUT_CHIMERA = frozenset({OUT_OF_FRAME, NOT_SPLIT_ON_BOTH, PREMATURE_STOP_AT_JUNCTION})
"""Screen classes that are a measured result with no in-frame chimeric domain.

Every other untranslated class (``no_transcript_model``, ``splice_site_unresolved``,
``frame_convention_dependent``) means the screen could not make the prediction, so
the sequence layer has nothing to score: ``not_assessed``, never a negative.
"""


def spliced_sequence_status(row: Mapping[str, Any]) -> tuple[str, str] | None:
    """Sequence-layer status of the screen's spliced product for an untranslated class.

    ``None`` for a translated class (it is scored). A measured class gives
    ``no_chimeric_domain`` only when the screen built a product (splice-mediated or a
    direct DNA join); anything else is ``not_assessed`` with the reason.
    """
    screen_class = row.get("reconstitution_class")
    if screen_class in TRANSLATED_CLASSES:
        return None
    mechanism = row.get("junction_mechanism")
    if screen_class in MEASURED_WITHOUT_CHIMERA and mechanism in (
        MECHANISM_SPLICE,
        MECHANISM_MID_EXON,
    ):
        return (
            SPLICED_NO_CHIMERIC_DOMAIN,
            f"screen class {screen_class} has no in-frame chimeric domain (the sequence "
            "layer scores translated classes only)",
        )
    return (
        SPLICED_NOT_ASSESSED,
        f"the screen made no spliced prediction to score (class {screen_class}, "
        f"mechanism {mechanism})",
    )


STATUS_RECORD = "record"
STATUS_DOMAIN_ABSENT = "domain_absent"
STATUS_NOT_ASSESSED = "not_assessed"


@dataclass(frozen=True)
class RetainedRecord:
    status: str
    reason: str | None = None
    record: ChimeraRecord | None = None


def retained_record(
    family: str, five: TranscriptModel, protein: str | None, five_cds_nt: int | None
) -> RetainedRecord:
    """The record for ``family`` in a retained-intron ``protein`` of ``five``'s gene."""
    if not protein or five_cds_nt is None:
        return RetainedRecord(STATUS_NOT_ASSESSED, "no retained protein")
    if "*" in five.protein:
        return RetainedRecord(STATUS_NOT_ASSESSED, NOT_ASSESSED_SELENOPROTEIN)
    kept = min(five_cds_nt // 3, len(protein))
    if protein[:kept] != five.protein[:kept]:
        return RetainedRecord(
            STATUS_NOT_ASSESSED,
            "the retained protein's 5' residues differ from the 5' parent's translation",
        )
    copies = sorted(
        (d for d in five.domains if d.family == family), key=lambda d: (d.start_aa, d.end_aa)
    )
    if not copies:
        return RetainedRecord(STATUS_NOT_ASSESSED, f"{five.gene} has no {family} domain")
    upstream = [d for d in copies if d.start_aa <= kept]
    if not upstream:
        return RetainedRecord(
            STATUS_DOMAIN_ABSENT,
            f"no {family} copy of {five.gene} starts within the {kept} 5' residues kept",
        )
    copy = upstream[-1]
    if not 1 <= copy.start_aa <= copy.end_aa <= len(five.protein):
        return RetainedRecord(STATUS_NOT_ASSESSED, f"{family} span outside {five.gene} protein")
    parent = ParentDomain(
        five.gene, five.transcript_id, five.protein, copy.start_aa, copy.end_aa, kept
    )
    mirror = ParentDomain(
        five.gene,
        five.transcript_id,
        five.protein,
        copy.start_aa,
        copy.end_aa,
        len(five.protein) + 1,
    )
    record = ChimeraRecord(
        record_id="",
        pfam_family=family,
        junction_class=RETAINED_CLASS,
        class_reason="retained-intron product (no 3' partner residues)",
        five=parent,
        three=mirror,
        hybrid_residue="",
        chimeric_protein=protein,
        domain_start=copy.start_aa,
        domain_end=min(len(protein), copy.end_aa),
        junction_index=kept,
        pilot_indel_residues=None,
        pilot_indel_sequence="",
        pilot_alignment_parent="",
        pilot_alignment_identity=None,
    )
    record.record_id = record_key(record)
    record.sequence_id = sequence_key(record)
    return RetainedRecord(STATUS_RECORD, None, record)
