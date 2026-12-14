import math

import pytest

from refkb.genomic_index import GIConfig, MaskInterval, Segment, compute_genomic_index


def s(chrom, start, end, log2_ratio=0.0, *, probes=10, total_cn=None):
    return Segment(chrom, start, end, log2_ratio, total_cn, probes)


def test_flat_and_two_chromosomes():
    flat = compute_genomic_index([s("1", 0, 100)])
    assert (flat.A, flat.C, flat.GI, flat.fraction_genome_altered) == (0, 0, 0, 0)
    two = compute_genomic_index([s("chr1", 0, 100, 0.3), s("2", 0, 100, -0.3)])
    assert (two.A, two.C, two.GI, two.n_gains, two.n_losses) == (2, 2, 2, 1, 1)


def test_merge_oscillation_and_neutral_barrier():
    segments = [s("1", 0, 100, .3), s("1", 100, 200, .4),
                s("1", 200, 300, -.3), s("1", 300, 400, -.4),
                s("1", 400, 500), s("1", 500, 600, -.3)]
    merged = compute_genomic_index(segments)
    unmerged = compute_genomic_index(segments, config=GIConfig(merge=False))
    assert (merged.n_gains, merged.n_losses) == (1, 2)
    assert (unmerged.n_gains, unmerged.n_losses) == (2, 3)


def test_mask_removes_pericentromeric_deletion_and_preserves_spanning_event():
    segments = [s("1", 0, 100, .4), s("1", 100, 200, -4), s("1", 200, 300, .3)]
    masked = compute_genomic_index(segments, [MaskInterval("chr1", 100, 200)])
    assert masked.n_losses == 0
    assert masked.n_gains == 1
    assert masked.covered_bases == 200
    # Masked records are transparent even if they fail the probe filter.
    low_probe_centromere = [s("1", 0, 100, .4), s("1", 100, 200, -4, probes=1), s("1", 200, 300, .3)]
    assert compute_genomic_index(low_probe_centromere, [MaskInterval("1", 100, 200)]).n_gains == 1
    one_event = compute_genomic_index([s("1", 0, 300, .3)], [MaskInterval("1", 100, 200)], GIConfig(merge=False))
    assert one_event.n_gains == 1
    assert one_event.altered_bases == 200


def test_absolute_tetraploid_baseline_and_missing_inputs():
    cfg = GIConfig(mode="absolute_cn", min_probes=None)
    segments = [s("1", 0, 100, total_cn=4), s("1", 100, 200, total_cn=3),
                s("2", 0, 100, total_cn=5)]
    result = compute_genomic_index(segments, config=cfg, ploidy=4)
    assert (result.A, result.C, result.GI, result.n_gains, result.n_losses) == (2, 2, 2, 1, 1)
    with pytest.raises(ValueError, match="ploidy"):
        compute_genomic_index(segments, config=cfg)
    with pytest.raises(ValueError, match="integer"):
        compute_genomic_index([s("1", 0, 100, total_cn=3.5)], config=cfg, ploidy=4)
    with pytest.raises(ValueError, match="probe count"):
        compute_genomic_index([s("1", 0, 100, probes=None, total_cn=3)], config=GIConfig(mode="absolute_cn"), ploidy=4)


def test_boundaries_purity_thresholds_and_qc():
    result = compute_genomic_index([s("1", 0, 100, .25), s("2", 0, 100, -.25)])
    assert (result.n_gains, result.n_losses) == (1, 0)
    purity_result = compute_genomic_index([s("1", 0, 100, .10), s("2", 0, 100, -.10)],
                                          config=GIConfig(mode="log2_purity_adjusted"), purity=.2)
    assert (purity_result.n_gains, purity_result.n_losses) == (1, 1)
    assert purity_result.qc_flags == ("low_purity",)
    with pytest.raises(ValueError, match="purity"):
        compute_genomic_index([s("1", 0, 100)], config=GIConfig(mode="log2_purity_adjusted"))


def test_filtering_masked_denominator_and_no_data_are_not_flat():
    cfg = GIConfig(min_size=50)
    segments = [s("1", 0, 100, .3), s("1", 100, 200), s("1", 200, 240, .3)]
    result = compute_genomic_index(segments, [MaskInterval("1", 0, 50)], cfg)
    assert result.covered_bases == 150
    assert result.altered_bases == 50
    assert math.isclose(result.fraction_genome_altered, result.altered_bases / result.covered_bases)
    with pytest.raises(ValueError, match="no callable"):
        compute_genomic_index([s("1", 0, 100)], [MaskInterval("1", 0, 100)])
    with pytest.raises(ValueError, match="no callable"):
        compute_genomic_index([s("X", 0, 100)])
    with pytest.raises(ValueError, match="log2_ratio"):
        compute_genomic_index([Segment("1", 0, 100, probes=10)])


def test_no_merging_across_unobserved_or_filtered_segment():
    segments = [s("1", 0, 100, .3), s("1", 100, 200, .3, probes=9), s("1", 200, 300, .3)]
    assert compute_genomic_index(segments).n_gains == 2
    # Consecutive SNP6 records usually have unmeasured gaps between probes.
    assert compute_genomic_index([s("1", 0, 100, .3), s("1", 110, 200, .3)]).n_gains == 1
    assert compute_genomic_index([s("1", 0, 100, .3), s("1", 110, 200, .3)], config=GIConfig(max_merge_gap=0)).n_gains == 2
    assert compute_genomic_index([s("1", 0, 100, .3), s("1", 110, 200, .3)], config=GIConfig(max_merge_gap=10)).n_gains == 1


def test_reject_invalid_overlapping_intervals_and_bad_values():
    with pytest.raises(ValueError, match="overlapping"):
        compute_genomic_index([s("1", 0, 101), s("chr1", 100, 200)])
    with pytest.raises(ValueError, match="interval"):
        compute_genomic_index([s("1", 100, 100)])
    with pytest.raises(ValueError, match="finite"):
        compute_genomic_index([s("1", 0, 100, float("nan"))])


def test_low_purity_threshold_is_configurable_and_validated():
    segments = [s("1", 0, 100)]
    assert compute_genomic_index(segments, purity=.4, config=GIConfig(low_purity_threshold=.5)).qc_flags == ("low_purity",)
    assert compute_genomic_index(segments, purity=.4, config=GIConfig(low_purity_threshold=.4)).qc_flags == ()
    with pytest.raises(ValueError, match="low_purity_threshold"):
        compute_genomic_index(segments, config=GIConfig(low_purity_threshold=1.1))
