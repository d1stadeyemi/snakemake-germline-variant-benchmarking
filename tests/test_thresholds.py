import math

import pytest

from germlineqc import QCStatus, Threshold, load_thresholds


def test_worst_status_ignores_na():
    S = QCStatus
    assert S.worst([S.PASS, S.WARN, S.NA]) is S.WARN
    assert S.worst([S.PASS, S.FAIL, S.WARN]) is S.FAIL
    assert S.worst([S.NA, S.NA]) is S.NA
    assert S.worst([]) is S.NA


@pytest.mark.parametrize(
    "value, expected",
    [(99.0, "PASS"), (95.0, "PASS"), (94.9, "WARN"), (90.0, "WARN"), (89.9, "FAIL")],
)
def test_min_threshold_including_boundaries(value, expected):
    t = Threshold("pct_target_20x", "min", warn=95.0, fail=90.0)
    assert t.evaluate(value).value == expected


@pytest.mark.parametrize("value, expected", [(10, "PASS"), (20, "PASS"), (25, "WARN"), (31, "FAIL")])
def test_max_threshold(value, expected):
    t = Threshold("pct_duplicates", "max", warn=20.0, fail=30.0)
    assert t.evaluate(value).value == expected


@pytest.mark.parametrize(
    "value, expected",
    [(2.8, "PASS"), (2.5, "PASS"), (2.4, "WARN"), (3.4, "WARN"), (1.9, "FAIL"), (3.7, "FAIL")],
)
def test_range_threshold(value, expected):
    t = Threshold("ti_tv", "range", warn=(2.5, 3.3), fail=(2.0, 3.6))
    assert t.evaluate(value).value == expected


@pytest.mark.parametrize("value", [None, math.nan])
def test_missing_values_are_na(value):
    assert Threshold("x", "min", 1.0, 0.5).evaluate(value) is QCStatus.NA


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(direction="min", warn=90.0, fail=95.0),          # fail stricter than warn
        dict(direction="max", warn=30.0, fail=20.0),
        dict(direction="range", warn=(2.0, 3.6), fail=(2.5, 3.3)),  # warn outside fail
        dict(direction="sideways", warn=1.0, fail=0.0),
    ],
)
def test_inconsistent_thresholds_are_rejected(kwargs):
    with pytest.raises(ValueError):
        Threshold("m", **kwargs)


def test_load_thresholds_from_yaml(tmp_path):
    f = tmp_path / "t.yaml"
    f.write_text(
        "sample:\n"
        "  pct_q30: {direction: min, warn: 85, fail: 75}\n"
        "  ti_tv: {direction: range, warn: [2.5, 3.3], fail: [2.0, 3.6]}\n"
        "run: {}\n"
    )
    t = load_thresholds(f)
    assert set(t) == {"pct_q30", "ti_tv"}
    assert t["ti_tv"].warn == (2.5, 3.3)
    assert load_thresholds(f, "run") == {}


def test_project_thresholds_file_is_valid(data):
    t = load_thresholds(data.parent.parent / "config" / "qc_thresholds.yaml")
    assert "mean_target_depth" in t
