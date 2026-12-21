import csv
import gzip
import random
from itertools import product

import numpy as np
import pytest
from scipy.optimize import approx_fprime

from nwkit import ksdist
from nwkit import ksdist_model as model
from nwkit.cli import main


def _pairs():
    # Independent CODEML comparisons, runmode=-2, CodonFreq=2, cleandata=1.
    rng = random.Random(235)
    codons = [
        "".join(x)
        for x in product("TCAG", repeat=3)
        if "".join(x) not in {"TAA", "TAG", "TGA"}
    ]
    for index in range(19):
        left = rng.choices(codons, k=400)
        right = left.copy()
        for j in rng.sample(range(400), 30 + index % 9 * 9):
            right[j] = rng.choice(
                [
                    c
                    for c in codons
                    if sum(a != b for a, b in zip(c, left[j], strict=True)) == 1
                ]
            )
        yield "".join(left), "".join(right)


def test_pairwise_codeml_reference():
    pairs = list(_pairs())
    for i, ka, ks, kappa in [(0, 0.0291, 0.0176, 1.62803), (18, 0.0233, 0.0342, 0.4)]:
        a, b = pairs[i]
        (row,) = ksdist.estimate_family({"z": b, "x": a})
        assert row["status"] == "ok" and row["codons"] == 400
        assert row["Ka"] == pytest.approx(ka, abs=5e-5)
        assert row["Ks"] == pytest.approx(ks, abs=5e-5)
        assert row["kappa"] == pytest.approx(kappa, abs=2e-5)
        assert row["Node"] == 2 and row["Weight"] == 1
        assert row["Distance"] == row["Ks"]
        assert row["Omega"] == pytest.approx(row["Ka"] / row["Ks"])


def test_score_multihit():
    a, b = next(_pairs())
    b = "AAC" * 4 + b[12:]
    data = model._pair_data(model.encode(a, 1), model.encode(b, 1), 1)
    x = np.log([0.05, 1.5, 0.5])
    _, grad = model._likelihood(x, *data)
    numeric = approx_fprime(x, lambda v: model._likelihood(v, *data)[0], 1e-7)
    np.testing.assert_allclose(grad, numeric, atol=1e-4)
    assert ksdist.estimate_family({"a": a, "b": b})[0]["status"] == "ok"


def test_repeated_sequences(monkeypatch):
    a, b = next(_pairs())
    fits = []

    def record(*args):
        fits.append(1)
        return model.fit_pair(*args)

    monkeypatch.setattr(ksdist, "fit_pair", record)
    rows = ksdist.estimate_family({"d": b, "b": a, "c": b, "a": a})
    assert len(fits) == 3 and len(rows) == 6
    assert rows[0]["status"] == "identical" and rows[0]["Ks"] == 0
    assert rows[0]["Paralog1"] == "a" and rows[0]["Paralog2"] == "b"
    assert [row["Weight"] for row in rows] == [1, 0.25, 0.25, 0.25, 0.25, 1]
    assert sum(row["Weight"] for row in rows) == 3


def test_pair_deletion_and_incomplete_linkage():
    base = "TTCGCTGGACTG"
    rows = ksdist.estimate_family(
        {"a": base + "TGA", "b": base + "TGA", "c": "NNN---???TAA---"}
    )
    assert rows[0]["codons"] == 4 and rows[0]["Ks"] == 0
    assert rows[1]["status"] == "no_aligned_codons"
    assert all("Weight" not in row for row in rows)
    assert (
        ksdist.estimate_family({"a": base + "UGA", "b": base + "TGA"}, 2)[0]["codons"]
        == 5
    )
    assert (
        ksdist.estimate_family({"a": "ATG", "b": "ATG"})[0]["status"]
        == "no_synonymous_sites"
    )
    assert (
        ksdist.estimate_family({"a": "TTT", "b": "TTC"})[0]["status"]
        == "no_nonsynonymous_sites"
    )


@pytest.mark.parametrize(
    ("alignment", "options"),
    [
        ({"a": "ATG"}, {}),
        ({"a": "ATG", "b": "AA"}, {}),
        ({"a": "A-G", "b": "AGG"}, {}),
        ({"a": "AAA", "b": "T!G"}, {}),
        ({"a": "AA", "b": "TT"}, {}),
        ({"a": "ACT", "b": "TTG"}, {"genetic_code": 27}),
        ({"a": "ACT", "b": "TTG"}, {"max_pairwise": 0}),
        ({"a b": "ACT", "b": "TTG"}, {}),
    ],
)
def test_invalid(alignment, options):
    with pytest.raises(ValueError):
        ksdist.estimate_family(alignment, **options)


def test_cli_gzip_and_duplicate_rollback(tmp_path):
    source = tmp_path / "a.fa.gz"
    dest = tmp_path / "result.tsv"
    args = ["ksd", "-i", str(source), "-o", str(dest)]
    with gzip.open(source, "wt") as stream:
        stream.write(">a description\nGCTGGG\nTTT\n>b\nGCTGGGTTT\n")
    main(args)
    saved = dest.read_text()
    (row,) = csv.DictReader(saved.splitlines(), delimiter="\t")
    assert row["Paralog1"] == "a" and row["status"] == "identical"
    with gzip.open(source, "at") as stream:
        stream.write(">a duplicate\nGGG\n")
    with pytest.raises((SystemExit, ValueError)):
        main(args)
    assert dest.read_text() == saved
