import numpy as np
import pandas as pd
import pytest


@pytest.fixture
def prep(load_script):
    return load_script("01_prepare_data")


def test_integer_counts_inverts_log(prep):
    raw = pd.DataFrame({"s1": [0, 5, 100], "s2": [1, 0, 7]}, index=list("abc"))
    logged = np.log2(raw + 1)
    out = prep.to_integer_counts(logged)
    assert out.equals(raw.astype(np.int64))


def test_parse_barcodes(prep):
    m = prep.parse_barcodes(["TCGA-BH-A0BD-01A", "TCGA-BH-A0BD-11B"])
    assert m["patient"].tolist() == ["TCGA-BH-A0BD"] * 2
    assert m["type_code"].tolist() == ["01", "11"]
    assert m["vial"].tolist() == ["A", "B"]
    assert m["sample_id"].iloc[0] == "TCGA-BH-A0BD-01"


def test_size_factors_recover_depth(prep):
    rng = np.random.default_rng(0)
    base = rng.integers(10, 1000, size=200)
    depth = np.array([0.5, 1.0, 2.0])
    counts = pd.DataFrame(np.outer(base, depth), columns=["a", "b", "c"])
    sf = prep.size_factors(counts)
    np.testing.assert_allclose(sf / sf.iloc[1], depth)


def test_select_and_annotate(prep):
    meta = prep.parse_barcodes(
        ["TCGA-AA-0001-01A", "TCGA-AA-0001-01B", "TCGA-AA-0001-11A",
         "TCGA-AA-0002-01A", "TCGA-AA-0003-06A", "TCGA-AA-0004-01A"]
    )
    clinical = pd.DataFrame(
        {"gender": ["FEMALE", "FEMALE", "FEMALE", "FEMALE", "MALE"],
         "PAM50Call_RNAseq": ["LumA", "Normal", "Basal", np.nan, "LumB"]},
        index=["TCGA-AA-0001-01", "TCGA-AA-0001-11", "TCGA-AA-0002-01",
               "TCGA-AA-0003-06", "TCGA-AA-0004-01"],
    )
    sel = prep.annotate_samples(prep.select_samples(meta, clinical), clinical)
    assert sorted(sel.index) == ["TCGA-AA-0001-01A", "TCGA-AA-0001-11A", "TCGA-AA-0002-01A"]
    assert sel.loc["TCGA-AA-0001-11A", "pam50"] == "NormalTissue"
    assert sel.loc["TCGA-AA-0002-01A", "pam50"] == "Basal"
    assert sel["paired"].tolist() == [True, True, False]
