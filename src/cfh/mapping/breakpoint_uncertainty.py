"""Whether a breakpoint's uncertainty leaves the predicted products determined.

Each gene end is classified from what its source gives:

``determined_precise_call``
    The caller reports the breakpoint as precise (base-pair resolution); the
    spliced and retained products are determined at the reported base.
``interval_within_single_intron``
    The source gives an interval, and every base of it lies inside one intron
    and outside that intron's splice-site windows (fewer than ``DONOR_SITE_NT`` after the
    donor, ``ACCEPTOR_SITE_NT`` before the acceptor, the screen's 6/20 nt
    rule). The spliced product is the same for every base in the interval, so
    it is determined; the retained product depends on the exact base, so it is
    not.
``interval_crosses_exon_or_splice_site``
    The interval reaches an exon, a splice-site window, a second intron or the
    outside of the transcript: ``not_assessed``.
``no_interval_available``
    The source gives neither a precise call nor an interval (an imprecise call
    without a range, a missing or unrecognised precision value, or a source
    with no precision field at all): ``not_assessed``. A breakpoint is never
    assumed to be precise.

Precision values are read strictly: only the exact strings ``PRECISE`` and
``IMPRECISE`` are recognised.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass

from cfh.mapping.junction_translation import (
    ACCEPTOR_SITE_NT,
    DONOR_SITE_NT,
    REGION_INTRON,
    TranscriptModel,
    locate_breakpoint,
)

PRECISE_CALL = "determined_precise_call"
WITHIN_SINGLE_INTRON = "interval_within_single_intron"
CROSSES = "interval_crosses_exon_or_splice_site"
NO_INTERVAL = "no_interval_available"
NOT_LOCATED = "not_assessed"
RESOLUTIONS = (PRECISE_CALL, WITHIN_SINGLE_INTRON, CROSSES, NO_INTERVAL, NOT_LOCATED)
SPLICED_DETERMINED = frozenset({PRECISE_CALL, WITHIN_SINGLE_INTRON})
RETAINED_DETERMINED = frozenset({PRECISE_CALL})

STATUS_DETERMINED = "determined"
STATUS_NOT_ASSESSED = "not_assessed"


@dataclass(frozen=True)
class EndResolution:
    resolution: str
    reason: str
    interval: tuple[int, int] | None = None

    def columns(self, prefix: str) -> dict[str, object]:
        return {
            f"{prefix}_breakpoint_resolution": self.resolution,
            f"{prefix}_breakpoint_resolution_reason": self.reason,
            f"{prefix}_breakpoint_interval": (
                f"{self.interval[0]}-{self.interval[1]}" if self.interval else None
            ),
        }


def _intron_key(model: TranscriptModel, position: int) -> tuple[int, int] | None:
    """``(upstream rank, downstream rank)`` when ``position`` is in an intron, clear of
    its splice-site windows; else ``None``."""
    location = locate_breakpoint(model, position)
    if location.region != REGION_INTRON:
        return None
    donor = location.distance_from_upstream_exon_nt
    acceptor = location.distance_to_downstream_exon_nt
    if donor is None or acceptor is None or donor < DONOR_SITE_NT or acceptor < ACCEPTOR_SITE_NT:
        return None
    assert location.upstream_exon_rank is not None and location.downstream_exon_rank is not None
    return location.upstream_exon_rank, location.downstream_exon_rank


def classify_interval(model: TranscriptModel, low: int, high: int) -> EndResolution:
    """Classify a source interval ``low..high`` (inclusive) on ``model``."""
    if high < low:
        return EndResolution(NO_INTERVAL, f"malformed interval {low}-{high}")
    keys = {_intron_key(model, low), _intron_key(model, high)}
    # Introns are contiguous between exons: both ends in the same intron (and
    # clear of its splice sites) means every base between them is too.
    if len(keys) == 1 and None not in keys:
        return EndResolution(WITHIN_SINGLE_INTRON, "interval inside one intron", (low, high))
    return EndResolution(
        CROSSES, "interval reaches an exon, a splice-site window or another intron", (low, high)
    )


def classify_end(
    model: TranscriptModel | None,
    *,
    precision: object,
    interval: tuple[int, int] | None = None,
    source_note: str = "",
) -> EndResolution:
    """Classify one end. ``precision`` is the source's raw precision value."""
    if model is None:
        return EndResolution(NOT_LOCATED, "the end has no located transcript")
    if interval is not None:
        return classify_interval(model, *interval)
    if precision == "PRECISE":
        return EndResolution(PRECISE_CALL, "the caller reports a precise breakpoint")
    if precision == "IMPRECISE":
        return EndResolution(
            NO_INTERVAL, source_note or "imprecise call; the source gives no breakpoint range"
        )
    if precision in (None, ""):
        return EndResolution(NO_INTERVAL, source_note or "the source gives no precision")
    return EndResolution(
        NO_INTERVAL, source_note or f"unrecognised precision value {str(precision)!r}"
    )


def product_status(
    resolutions: Iterable[EndResolution], determined: frozenset[str]
) -> tuple[str, str | None]:
    """``determined`` when every end's resolution is in ``determined``."""
    blocking = [r for r in resolutions if r.resolution not in determined]
    if not blocking:
        return STATUS_DETERMINED, None
    return STATUS_NOT_ASSESSED, "; ".join(f"{r.resolution}: {r.reason}" for r in blocking)
