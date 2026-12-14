# GI whole-arm / whole-chromosome rule (pre-specified 2026-12-13, before implementation and before any re-run)

## Why

The Genomic Index counts segmental alterations, A. A single numeric change, such as a trisomy, is one alteration
biologically, but noisy segmentation can cut it into many same-state pieces separated by short neutral or filtered
records, and the core then counts every piece. Observed on a public SNP6 ovarian fibroma series (GEO GSE67189):
trisomy 12 was counted as 7 to 8 alterations, giving GI 49 to 64 instead of 1. Merging alone cannot fix this,
because a neutral record between two pieces breaks the merge run, as designed.

This document fixes the rule before it is implemented or applied to any data. Any later change to it is a dated
amendment below, with the reason, and every result computed under the earlier version is kept.

## The rule (`arm_collapse`)

Applied per sample after probe filtering, size filtering, masking, state calling and merging, exactly as before.

1. **Arms.** Chromosome arms come from the checked-in arms BED of the segments' build
   (`workflow/resources/GRCh38.arms.bed`, `GRCh37.arms.bed`). An arm's *callable bases* are the unmasked bases of
   all retained records (gain, loss or neutral) inside that arm.
2. **Arm-level event.** For each arm and each state (gain, loss): if that state's unmasked altered bases inside the
   arm are at least `arm_fraction` of the arm's callable bases, every event of that state that touches the arm is
   replaced by ONE arm-level event of that state. An arm with no callable bases cannot qualify.
3. **Whole-chromosome event.** If both arms of a chromosome qualify for the same state, the two arm-level events
   are one whole-chromosome event. An acrocentric chromosome whose p arm is fully masked qualifies on its q arm
   alone.
4. **An event spanning both arms** that is not replaced by rule 2 or 3 stays one event, as before.
5. **Other events are untouched.** Events of the other state on the same arm, and events on arms that do not
   qualify, are counted exactly as before.
6. **C**, the number of chromosomes with at least one alteration, is unchanged by the rule except through the
   events it removes (it never removes the last event of a chromosome).

## Parameters, fixed now

| Key | Primary value | Sensitivity values |
| --- | --- | --- |
| `arm_collapse` | on | off (the v1 behaviour) |
| `arm_fraction` | 0.90 | 0.80 |

0.90 means "a near-complete arm": the rule is meant to undo fragmentation of whole-arm changes, not to absorb
large partial ones. 0.80 is reported only as a sensitivity value.

## What is NOT changed

Thresholds, masking, probe and size filters, merging, FGA, purity adjustment and absolute-CN mode are unchanged.
With `arm_collapse` off the core reproduces v1 exactly; a test asserts this on the 20-sample TCGA regression
fixture.

## How results are versioned

- Config: a new `workflow/config/gi_v2.json`; `gi.json` (v1) stays as it is.
- Results: `results/gi_tcga_v2/`; `results/gi_tcga/` (v1) is kept unchanged.
- The pre-specified SARC sanity gate is re-run unchanged; v2 results are promoted only if it passes.
- The v1 to v2 comparison reports, per cancer type and SARC histology, the change in median GI, in the fraction at
  10 and 35, and in the Cox estimates. No cut-off is tuned to outcome.

## Acceptance checks, fixed now

1. A synthetic trisomy cut into 8 same-state pieces with neutral gaps counts as 1 alteration.
2. A whole-arm loss plus a focal gain on the same arm counts as 2.
3. A gain covering 85% of an arm is NOT collapsed at 0.90 and IS at 0.80.
4. `arm_collapse` off gives v1 results on the 20-sample regression fixture, byte for byte.
5. On GSE67189, the normal ovaries' GI must not rise, and each trisomy-12 fibroma must count chromosome 12 once.
   This check is reported, not used to tune anything.

## Amendments

- 2026-12-13, during implementation, before any data run. Check 4 ("byte for byte") is read as: every v1 field
  of the regression fixture's output equals the frozen v1 `expected.json`, and the three fields the rule adds
  (`arm_collapse`, `arm_fraction` in the parameters; `arm_events_collapsed` per sample) read off, 0.9 and 0. The
  output cannot stay literally byte-identical once the parameters record the new keys; the frozen file is left
  as v1 generated it. Also: the first draft of check 2's test was built with losses covering 87.8% of the arm,
  below the threshold, so it correctly counted 3; the test was rebuilt to 96% coverage as the check intends. The
  rule did not change.

## Acceptance check results (2026-12-13)

1–3. Pass (`tests/test_gi_arm_rule.py`).
4. Pass on the 20-sample fixture, and at full scale: re-running v1 with this core reproduced every published v1
   analysis table for all 10,489 TCGA tumours byte for byte.
5. GSE67189 (public SNP6 fibromas, re-segmented outside this repository): the three normal ovaries' GI did not rise
   at any setting. With events under 5 Mb excluded, all four trisomy-12 tumours count chromosome 12 once (GI 49–64
   → 1). At the primary setting chromosome 12 counts once in 1 of 4; that series fails its normal-tissue control at
   the primary setting anyway (normal ovaries GI 386–566), so this is reported, not acted on.
