"""Parser tests against real HG002 chr20 outputs (values checked by hand)."""

import pytest

from germlineqc.parsers import (
    BcftoolsStatsParser,
    FastpParser,
    HsMetricsParser,
    MosdepthParser,
    PicardDupParser,
    SamtoolsStatsParser,
)


def as_dict(metrics):
    return {m.name: m.value for m in metrics}


def test_fastp(sample_files):
    m = as_dict(FastpParser(sample_files["fastp"]).parse())
    assert m["total_reads"] == 1800566
    assert m["pct_q30"] == pytest.approx(94.141)
    assert m["pct_reads_kept"] == pytest.approx(100 * 1786954 / 1800566)


def test_samtools_stats(sample_files):
    m = as_dict(SamtoolsStatsParser(sample_files["samtools_stats"]).parse())
    assert m["pct_mapped"] == pytest.approx(100 * 1786647 / 1786954)
    assert m["pct_properly_paired"] == pytest.approx(100 * 1779534 / 1786954)
    assert 200 < m["median_insert_size"] < 300  # mean is 273.6 bp


def test_median_from_histogram():
    assert SamtoolsStatsParser._median([(100, 1), (200, 1), (300, 1)]) == 200
    assert SamtoolsStatsParser._median([]) is None


def test_picard_duplicates(sample_files):
    m = as_dict(PicardDupParser(sample_files["dup_metrics"]).parse())
    assert m["pct_duplicates"] == pytest.approx(16.4505)


def test_hs_metrics(sample_files):
    m = as_dict(HsMetricsParser(sample_files["hs_metrics"]).parse())
    assert m["median_target_depth"] == 103
    assert m["fold80_penalty"] == pytest.approx(1.72155)
    assert m["pct_on_near_target"] == pytest.approx(96.1522)


def test_mosdepth_agrees_with_picard(sample_files):
    m = as_dict(
        MosdepthParser(sample_files["mosdepth_summary"], sample_files["mosdepth_thresholds"]).parse()
    )
    assert m["mean_target_depth"] == pytest.approx(110.14)
    # Independent tools, same quantity: within half a percentage point.
    assert m["pct_target_20x"] == pytest.approx(98.86, abs=0.5)
    assert m["pct_target_30x"] == pytest.approx(97.24, abs=0.5)


def test_bcftools_stats(sample_files):
    m = as_dict(BcftoolsStatsParser(sample_files["bcftools_stats"]).parse())
    assert m["n_snvs"] == 1693
    assert m["n_indels"] == 239
    assert m["ti_tv"] == pytest.approx(2.66)
    assert m["het_hom_ratio"] == pytest.approx(1272 / 650)


def test_bcftools_without_per_sample_counts(tmp_path):
    f = tmp_path / "stats.txt"
    f.write_text("SN\t0\tnumber of SNPs:\t10\nSN\t0\tnumber of indels:\t2\nTSTV\t0\t7\t3\t2.33\n")
    m = as_dict(BcftoolsStatsParser(f).parse())
    assert m["het_hom_ratio"] is None  # needs bcftools stats -s -


def test_missing_file_is_a_clear_error(tmp_path):
    with pytest.raises(FileNotFoundError, match="fastp"):
        FastpParser(tmp_path / "nope.json")


def test_picard_undefined_values_become_na(data, tmp_path):
    """Picard writes '?' for metrics it cannot compute (e.g. tiny inputs)."""
    text = (data / "HG002.hs_metrics.txt").read_text()
    lines = text.splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith("BAIT_SET"))
    header, values = lines[i].split("\t"), lines[i + 1].split("\t")
    values[header.index("FOLD_80_BASE_PENALTY")] = "?"
    lines[i + 1] = "\t".join(values)
    f = tmp_path / "hs.txt"
    f.write_text("\n".join(lines))
    m = as_dict(HsMetricsParser(f).parse())
    assert m["fold80_penalty"] is None
    assert m["median_target_depth"] == 103
