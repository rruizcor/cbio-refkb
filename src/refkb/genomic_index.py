"""Canonical segment-based genomic index shared by reference and assay pipelines.

Coordinates passed to this module are zero-based, half-open, as in BED. GDC
segment coordinates are one-based inclusive and must be converted by callers.
Masks must use the same assembly as the segments; assembly is a caller-level
contract because coordinates alone cannot establish it.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Iterable


@dataclass(frozen=True)
class Segment:
    chrom: str
    start: int
    end: int
    log2_ratio: float | None = None
    total_cn: float | None = None
    probes: int | None = None
    original_size: int | None = None


@dataclass(frozen=True)
class MaskInterval:
    chrom: str
    start: int
    end: int


@dataclass(frozen=True)
class ArmInterval:
    chrom: str
    start: int
    end: int
    arm: str


@dataclass(frozen=True)
class GIConfig:
    mode: str = "log2"
    gain_threshold: float = 0.25
    loss_threshold: float = -0.25
    min_probes: int | None = 10
    min_size: int = 0
    merge: bool = True
    autosomes_only: bool = True
    max_merge_gap: int | None = None
    low_purity_threshold: float = 0.3
    # Whole-arm / whole-chromosome rule, pre-specified in docs/gi_arm_rule.md. Off by default, so callers that do
    # not ask for it get the v1 counts exactly; it needs the build's arms passed as ``arms``.
    arm_collapse: bool = False
    arm_fraction: float = 0.9


@dataclass(frozen=True)
class GIResult:
    A: int
    C: int
    GI: float
    n_gains: int
    n_losses: int
    fraction_genome_altered: float
    covered_bases: int
    altered_bases: int
    qc_flags: tuple[str, ...]
    arm_events_collapsed: int = 0


def _chrom(value: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError("chromosome must be a nonempty string")
    value = value.strip()
    if value.lower().startswith("chr"):
        value = value[3:]
    value = value.upper()
    if value.isdigit():
        return str(int(value))
    return value


def _interval(chrom: str, start: int, end: int) -> tuple[str, int, int]:
    if (not isinstance(start, int) or isinstance(start, bool) or
            not isinstance(end, int) or isinstance(end, bool) or
            start < 0 or end <= start):
        raise ValueError("interval must have integer 0-based start >= 0 and end > start")
    return _chrom(chrom), start, end


def _finite(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"{name} must be a finite number")
    return float(value)


def _mask_union(masks: Iterable[MaskInterval]) -> dict[str, list[tuple[int, int]]]:
    result: dict[str, list[tuple[int, int]]] = {}
    for m in masks:
        chrom, start, end = _interval(m.chrom, m.start, m.end)
        result.setdefault(chrom, []).append((start, end))
    for chrom, intervals in result.items():
        merged: list[tuple[int, int]] = []
        for start, end in sorted(intervals):
            if merged and start <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
            else:
                merged.append((start, end))
        result[chrom] = merged
    return result


def _unmasked(start: int, end: int, masks: list[tuple[int, int]]) -> list[tuple[int, int]]:
    pieces: list[tuple[int, int]] = []
    cursor = start
    for left, right in masks:
        if right <= cursor:
            continue
        if left >= end:
            break
        if left > cursor:
            pieces.append((cursor, min(left, end)))
        cursor = max(cursor, right)
        if cursor >= end:
            break
    if cursor < end:
        pieces.append((cursor, end))
    return pieces


def compute_genomic_index(
    segments: Iterable[Segment],
    masks: Iterable[MaskInterval] = (),
    config: GIConfig = GIConfig(),
    *,
    purity: float | None = None,
    ploidy: float | None = None,
    arms: Iterable[ArmInterval] = (),
) -> GIResult:
    """Compute GI = A²/C (zero when A=C=0) for one sample.

    A counts gains and losses, C counts affected chromosomes. Filtering by probe
    count and length uses original segment counts and lengths, before clipping
    and merging; entirely masked segments are discarded before those filters.
    Segments must not overlap. ``original_size`` preserves the source length
    if a caller has trimmed an overlapping shared endpoint before passing it in.
    A source segment split by a mask remains one
    event. With merging enabled, consecutive same-state events are combined if
    consecutive retained records on a chromosome with the same state, unless
    an integer ``max_merge_gap`` bounds their gap; neutral or filtered records
    prevent merging. Fully masked gaps are always bridged. Probe coordinates do
    not establish the state of any intervening unobserved bases. Missing probe
    counts are errors when the filter is enabled, including in absolute mode.

    Fraction genome altered is altered / covered *unmasked* bases among retained
    segments, not the fraction of the entire reference assembly. Empty callable
    coverage is an error, not a flat genome. Purity-adjusted thresholds scale
    each configured magnitude by the expected one-copy amplitude at p relative
    to that amplitude at p=1; gain and loss are asymmetric. Absolute baseline
    uses Python's round(ploidy), including ties-to-even at exact half-integers.
    """
    if config.mode not in {"log2", "log2_purity_adjusted", "absolute_cn"}:
        raise ValueError("unknown GI mode")
    gain = _finite(config.gain_threshold, "gain_threshold")
    loss = _finite(config.loss_threshold, "loss_threshold")
    if gain <= 0 or loss >= 0:
        raise ValueError("thresholds must be positive for gain and negative for loss")
    if not isinstance(config.min_size, int) or isinstance(config.min_size, bool) or config.min_size < 0:
        raise ValueError("min_size must be a nonnegative integer")
    if config.max_merge_gap is not None and (not isinstance(config.max_merge_gap, int) or
                                              isinstance(config.max_merge_gap, bool) or config.max_merge_gap < 0):
        raise ValueError("max_merge_gap must be a nonnegative integer or None")
    if not isinstance(config.arm_collapse, bool):
        raise ValueError("arm_collapse must be a boolean")
    arm_fraction = _finite(config.arm_fraction, "arm_fraction")
    if not 0 < arm_fraction <= 1:
        raise ValueError("arm_fraction must be in (0, 1]")
    arms_by_chr: dict[str, list[tuple[int, int, str]]] = {}
    for a in arms:
        chrom, start, end = _interval(a.chrom, a.start, a.end)
        arms_by_chr.setdefault(chrom, []).append((start, end, a.arm))
    if config.arm_collapse and not arms_by_chr:
        raise ValueError("arm_collapse requires the build's chromosome arms")
    low_purity = _finite(config.low_purity_threshold, "low_purity_threshold")
    if not 0 <= low_purity <= 1:
        raise ValueError("low_purity_threshold must be in [0, 1]")
    if config.min_probes is not None and (not isinstance(config.min_probes, int) or
                                           isinstance(config.min_probes, bool) or config.min_probes < 0):
        raise ValueError("min_probes must be a nonnegative integer or None")
    if purity is not None:
        purity = _finite(purity, "purity")
        if not 0 < purity <= 1:
            raise ValueError("purity must be in (0, 1]")
    if config.mode == "log2_purity_adjusted":
        if purity is None:
            raise ValueError("purity is required for purity-adjusted mode")
        gain *= math.log2((2 + purity) / 2) / math.log2(1.5)
        loss *= math.log2((2 - purity) / 2) / math.log2(0.5)
    baseline = None
    if config.mode == "absolute_cn":
        if ploidy is None:
            raise ValueError("ploidy is required for absolute-CN mode")
        ploidy = _finite(ploidy, "ploidy")
        baseline = round(ploidy)
        if ploidy <= 0 or baseline < 1:
            raise ValueError("ploidy must round to at least one copy")

    masks_by_chr = _mask_union(masks)
    ordered: list[tuple[str, int, int, Segment]] = []
    for segment in segments:
        chrom, start, end = _interval(segment.chrom, segment.start, segment.end)
        if config.autosomes_only and chrom not in {str(i) for i in range(1, 23)}:
            continue
        ordered.append((chrom, start, end, segment))
    ordered.sort(key=lambda row: (row[0], row[1], row[2]))
    last_end: dict[str, int] = {}
    for chrom, start, end, _ in ordered:
        if start < last_end.get(chrom, 0):
            raise ValueError(f"overlapping segments on chromosome {chrom}")
        last_end[chrom] = end

    covered = altered = n_gains = n_losses = 0
    changed_chroms: set[str] = set()
    # Only the previous unmasked event can be merged. An excluded or neutral
    # segment breaks the run, preventing bridging of unobserved/neutral sequence.
    previous: tuple[str, int, int] | None = None  # chromosome, state, end
    # Bookkeeping for the arm rule only; it does not change the counts above it.
    retained: list[tuple[str, list[tuple[int, int]]]] = []      # every retained record's unmasked pieces
    events: list[tuple[str, int, list[tuple[int, int]]]] = []   # each counted event's unmasked pieces
    for chrom, start, end, segment in ordered:
        if segment.original_size is not None and (not isinstance(segment.original_size, int) or isinstance(segment.original_size, bool)
                                                  or segment.original_size < end - start):
            raise ValueError("original_size must be an integer at least the retained interval length")
        # A fully masked record contains no evidence and must not split an
        # otherwise continuous same-state event at a centromere or gap.
        pieces = _unmasked(start, end, masks_by_chr.get(chrom, []))
        if not pieces:
            continue
        if config.min_probes is not None:
            if (not isinstance(segment.probes, int) or isinstance(segment.probes, bool)
                    or segment.probes < 0):
                raise ValueError("valid probe count required when min_probes is enabled")
            if segment.probes < config.min_probes:
                previous = None
                continue
        if (segment.original_size if segment.original_size is not None else end - start) < config.min_size:
            previous = None
            continue
        if config.mode == "absolute_cn":
            value = _finite(segment.total_cn, "total_cn")
            if value < 0 or not value.is_integer():
                raise ValueError("absolute total_cn must be a nonnegative integer")
            state = (value > baseline) - (value < baseline)
        else:
            value = _finite(segment.log2_ratio, "log2_ratio")
            state = 1 if value >= gain else -1 if value < loss else 0
        length = sum(right - left for left, right in pieces)
        covered += length
        retained.append((chrom, pieces))
        if state == 0:
            previous = None
            continue
        altered += length
        changed_chroms.add(chrom)
        piece_start, piece_end = pieces[0][0], pieces[-1][1]
        merge = False
        if config.merge and previous is not None:
            prev_chrom, prev_state, prev_end = previous
            if prev_chrom == chrom and prev_state == state:
                gap = piece_start - prev_end
                # Completely masked gaps are not evidence of a new event.
                merge = (config.max_merge_gap is None or gap <= config.max_merge_gap or
                         not _unmasked(prev_end, piece_start, masks_by_chr.get(chrom, [])))
        if not merge:
            if state == 1:
                n_gains += 1
            else:
                n_losses += 1
            events.append((chrom, state, list(pieces)))
        else:
            events[-1][2].extend(pieces)
        previous = (chrom, state, piece_end)
    if covered == 0:
        raise ValueError("no callable unmasked bases after filtering")
    collapsed = 0
    if config.arm_collapse:
        # docs/gi_arm_rule.md: per arm and state, if that state's altered unmasked bases are >= arm_fraction of the
        # arm's callable bases, every event of that state touching the arm (or both arms) becomes ONE event.
        def inside(pieces: list[tuple[int, int]], lo: int, hi: int) -> int:
            return sum(max(0, min(r, hi) - max(l, lo)) for l, r in pieces)
        for chrom in sorted({e[0] for e in events}):
            chrom_arms = arms_by_chr.get(chrom, [])
            callable_bp = {arm: sum(inside(p, lo, hi) for c, p in retained if c == chrom) for lo, hi, arm in chrom_arms}
            for state in (1, -1):
                evs = [e for e in events if e[0] == chrom and e[1] == state]
                if not evs:
                    continue
                qualifying = [(lo, hi) for lo, hi, arm in chrom_arms
                              if callable_bp[arm] > 0 and sum(inside(e[2], lo, hi) for e in evs) >= arm_fraction * callable_bp[arm]]
                if not qualifying:
                    continue
                group = [e for e in evs if any(inside(e[2], lo, hi) > 0 for lo, hi in qualifying)]
                drop = len(group) - 1
                if drop > 0:
                    collapsed += drop
                    if state == 1:
                        n_gains -= drop
                    else:
                        n_losses -= drop
    alterations = n_gains + n_losses
    chromosomes = len(changed_chroms)
    flags = ("low_purity",) if purity is not None and purity < low_purity else ()
    return GIResult(alterations, chromosomes,
                    alterations * alterations / chromosomes if chromosomes else 0.0,
                    n_gains, n_losses, altered / covered, covered, altered, flags, collapsed)
