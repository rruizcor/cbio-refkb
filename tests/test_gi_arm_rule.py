"""Acceptance checks fixed in docs/gi_arm_rule.md before the rule was implemented."""
import pytest

from refkb.genomic_index import ArmInterval, GIConfig, MaskInterval, Segment, compute_genomic_index

ARMS = [ArmInterval("1", 0, 1000, "p"), ArmInterval("1", 1200, 3000, "q"),
        ArmInterval("2", 0, 1000, "p"), ArmInterval("2", 1200, 3000, "q"),
        ArmInterval("13", 0, 1000, "p"), ArmInterval("13", 1200, 3000, "q")]
CEN = [MaskInterval("1", 1000, 1200), MaskInterval("2", 1000, 1200), MaskInterval("13", 0, 1200)]
ON = GIConfig(min_probes=None, arm_collapse=True)
OFF = GIConfig(min_probes=None)


def seg(chrom, start, end, log2):
    return Segment(chrom, start, end, log2_ratio=log2)


def fragmented_trisomy(chrom="1"):
    """a whole-chromosome gain cut into 8 gain pieces by 7 short neutral records (the GSE67189 trisomy-12 pattern)"""
    out, pos = [], 0
    for i in range(8):
        lo, hi = i * 375, i * 375 + 355
        if pos < lo:
            out.append(seg(chrom, pos, lo, 0.05))
        out.append(seg(chrom, lo, hi, 0.5))
        pos = hi
    if pos < 3000:
        out.append(seg(chrom, pos, 3000, 0.5))
    return out


def test_fragmented_trisomy_counts_once():                       # acceptance check 1
    segs = fragmented_trisomy() + [seg("2", 0, 3000, 0.0)]
    off = compute_genomic_index(segs, CEN, OFF, arms=ARMS)
    on = compute_genomic_index(segs, CEN, ON, arms=ARMS)
    assert off.A > 1
    assert (on.A, on.C, on.GI, on.n_gains) == (1, 1, 1.0, 1)
    assert on.arm_events_collapsed == off.A - 1


def test_whole_arm_loss_plus_focal_gain_is_two():               # acceptance check 2
    # losses cover (300 + 1430) / 1800 = 96% of 1q's callable bases; the focal gain is 50 bp
    segs = [seg("1", 0, 1000, 0.0), seg("1", 1200, 1500, -0.5), seg("1", 1500, 1510, -0.02),
            seg("1", 1510, 1560, 0.6), seg("1", 1560, 1570, -0.02), seg("1", 1570, 3000, -0.5)]
    on = compute_genomic_index(segs, CEN, ON, arms=ARMS)
    assert (on.n_losses, on.n_gains, on.A) == (1, 1, 2)


def test_partial_arm_threshold():                                 # acceptance check 3: 85% of q
    segs = [seg("1", 0, 1000, 0.0), seg("1", 1200, 1500, 0.5), seg("1", 1500, 1530, 0.0),
            seg("1", 1530, 2730, 0.5), seg("1", 2730, 3000, 0.0)]
    callable_q, gained = 1800, 300 + 1200
    assert round(gained / callable_q, 3) == 0.833
    segs = [seg("1", 0, 1000, 0.0), seg("1", 1200, 1500, 0.5), seg("1", 1500, 1530, 0.0),
            seg("1", 1530, 2760, 0.5), seg("1", 2760, 3000, 0.0)]
    assert round((300 + 1230) / 1800, 2) == 0.85
    assert compute_genomic_index(segs, CEN, ON, arms=ARMS).A == 2
    assert compute_genomic_index(segs, CEN, GIConfig(min_probes=None, arm_collapse=True, arm_fraction=0.8), arms=ARMS).A == 1


def test_off_is_v1_exactly():                                     # acceptance check 4 (fixture check: test_tcga_gi_regression)
    segs = fragmented_trisomy() + [seg("2", 0, 500, -0.4), seg("2", 500, 600, 0.0), seg("2", 600, 900, -0.4)]
    assert compute_genomic_index(segs, CEN, OFF) == compute_genomic_index(segs, CEN, OFF, arms=ARMS)


def test_acrocentric_q_arm_alone_qualifies():
    segs = [seg("13", 1200, 1800, 0.5), seg("13", 1800, 1820, 0.0), seg("13", 1820, 3000, 0.5)]
    assert compute_genomic_index(segs, CEN, ON, arms=ARMS).A == 1


def test_needs_arms_and_valid_fraction():
    with pytest.raises(ValueError, match="arms"):
        compute_genomic_index([seg("1", 0, 100, 0.5)], (), ON)
    with pytest.raises(ValueError, match="arm_fraction"):
        compute_genomic_index([seg("1", 0, 100, 0.5)], (), GIConfig(min_probes=None, arm_collapse=True, arm_fraction=0), arms=ARMS)
