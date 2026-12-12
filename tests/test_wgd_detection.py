import numpy as np
import pytest

from nwkit.cli import main
from nwkit.wgd_count import _detection, read_counts
from nwkit.wgd_detection import _per_copy, estimate_detection


def test_copy_histogram_inversion():
    # At p=.7, 1000 singletons and 1000 duplicated families have this
    # expected histogram. Occupancy (.805) alone overstates p.
    y = np.repeat([0, 1, 2], [390, 1120, 490])
    assert _per_copy(y, "focal") == pytest.approx(0.7, abs=1e-10)
    assert _per_copy(np.array([1, 2, 2**31]), "high") == 1
    with pytest.raises(ValueError, match="unresolved: no stable"):
        _per_copy(np.array([0, 0, 1]), "unresolved")


@pytest.mark.parametrize("n", [3, 7, 24, 51])
def test_leave_one_out_and_permutation_invariance(n):
    tips = [f"t{i}" for i in range(n)]
    ids = [f"f{i}" for i in range(100)]
    x = np.ones((100, n), dtype=int)
    held, baseline = estimate_detection(ids, tips, x, seed=7)
    assert len(held) == 20
    assert estimate_detection(ids, tips, x, seed=8)[0] != held
    for f in sorted(held)[:5]:
        x[ids.index(f), 0] = 0
    other, report = estimate_detection(ids[::-1], tips[::-1], x[::-1, ::-1], seed=7)
    assert other == held
    assert report[-1]["panel_size"] == baseline[0]["panel_size"] == 20
    assert report[-1]["leaf_name"] == "t0"
    assert report[-1]["detection_probability"] == pytest.approx(0.75)
    assert all(r["detection_probability"] == 1.0 for r in report[:-1])
    assert report[0]["panel_size"] == (15 if n < 11 else 20)


def test_panel_excludes_multiple_copy_references():
    ids = [str(i) for i in range(100)]
    x = np.ones((100, 11), int)
    panel, _ = estimate_detection(ids, list("abcdefghijk"), x)
    for f in sorted(panel)[:5]:
        x[int(f), :3] = 2
    _, rows = estimate_detection(ids, list("abcdefghijk"), x)
    assert [r["panel_size"] for r in rows] == [20] * 3 + [15] * 8


def test_invalid_calibration():
    tips = list("abc")
    families = list("abcdefghij")
    x = np.ones((10, 3), int)
    for samples, names, counts, opts in [
        (families, tips[:2], x[:, :2], {}),
        (families, list("aaa"), x, {}),
        (["f"] * 10, tips, x, {}),
        (families, tips, x, {"panel_fraction": np.nan}),
        (families, tips, x, {"seed": -1}),
        (families, tips, x, {"panel_fraction": 0.01}),
        (families, tips, -x, {}),
        (families, tips, x.astype(float), {}),
        (families, tips, 2 * x, {}),
    ]:
        with pytest.raises(ValueError):
            estimate_detection(samples, names, counts, **opts)


def test_orthofinder_split_and_count_consumer(tmp_path):
    raw = tmp_path / "Orthogroups.GeneCount.tsv"
    ids = [f"OG{i}" for i in range(50)]
    raw.write_text(
        "Orthogroup\tB\tA\tC\tTotal\n" + "".join(f"{f}\t1\t1\t1\t3\n" for f in ids)
    )
    subset = tmp_path / "subset.tsv"
    subset.write_text(
        "family_id\tA\tB\tC\n" + "".join(f"{f}\t1\t1\t1\n" for f in ids[1:])
    )
    fit, report, panel, det = (
        str(tmp_path / f) for f in ["fit", "audit", "panel", "det"]
    )
    argv = [
        "wgd-detection",
        "-i",
        str(raw),
        "--counts",
        str(subset),
        "--panel-out",
        panel,
        "--counts-out",
        fit,
        "--report-out",
        report,
        "-o",
        det,
    ]
    main(argv)
    assert _detection(det, list("abc".upper())).tolist() == [1, 1, 1]
    cal, _ = read_counts(panel, list("ABC"), set())
    eligible, _ = read_counts(fit, list("ABC"), set())
    assert len(cal) == 10 and set(eligible) == set(ids[1:]) - set(cal)
    original = (tmp_path / "fit").read_bytes()
    for invalid in [
        "family_id\tC\tA\tZ\nOG1\t1\t1\t1\n",
        "family_id\tC\tB\tA\nOG1\t1\t1\t2\n",
    ]:
        subset.write_text(invalid)
        with pytest.raises(ValueError):
            main(argv)
        assert (tmp_path / "fit").read_bytes() == original
    for path in (fit, report, str(raw), str(subset)):
        with pytest.raises(ValueError):
            main([*argv, "--audit", path])


@pytest.mark.parametrize(
    "row",
    [
        "OG\t1\t2\t1\t3",
        "OG\t1\tNA\t1\t2",
        "OG\t1\t-1\t1\t1",
        "OG\t1\t1\t1\t3\nOG\t1\t1\t1\t3",
    ],
)
def test_invalid_orthofinder_rows(tmp_path, row):
    p = tmp_path / "raw.tsv"
    p.write_text("Orthogroup\tA\tB\tC\tTotal\n" + row + "\n")
    with pytest.raises(ValueError):
        main(
            [
                "wgd-detection",
                "-i",
                str(p),
                "--counts-out",
                str(tmp_path / "fit"),
                "--report-out",
                str(tmp_path / "report"),
            ]
        )
    assert not (tmp_path / "fit").exists()


def test_rollback_on_late_output_failure(tmp_path, monkeypatch):
    from nwkit import wgd_detection

    path = tmp_path / "counts"
    path.write_text(
        "family_id\tA\tB\tC\n" + "".join(f"f{i}\t1\t1\t1\n" for i in range(30))
    )
    fit = tmp_path / "fit"
    fit.write_text("before")
    original = wgd_detection._write

    def fail_on_report(dest, header, rows):
        original(dest, header, rows)
        if "coverage" in header:
            raise OSError("report failed")

    monkeypatch.setattr(wgd_detection, "_write", fail_on_report)
    with pytest.raises(OSError, match="report failed"):
        main(
            [
                "wgd-detection",
                "-i",
                str(path),
                "--counts-out",
                str(fit),
                "--report-out",
                str(tmp_path / "report"),
            ]
        )
    assert fit.read_text() == "before" and not (tmp_path / "report").exists()
