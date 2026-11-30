import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from clonotype_diversity import call_clonotypes, diversity  # noqa: E402


def test_even_repertoire_has_zero_clonality():
    d = diversity([5, 5, 5, 5])
    assert d["richness"] == 4
    assert d["clonality"] == 0.0
    assert np.isclose(d["shannon"], np.log(4), atol=1e-3)
    assert d["inverse_simpson"] == 4.0


def test_single_clone_dominates():
    d = diversity([97, 1, 1, 1])
    assert d["clonality"] > 0.8
    assert d["top10_fraction"] == 1.0


def test_alleles_merge_into_one_clonotype():
    df = pd.DataFrame({
        "sample_id": ["s1", "s1", "s1"],
        "v_call": ["TRBV5-1", "TRBV5-1", "TRBV7-2"],
        "j_call": ["TRBJ2-7", "TRBJ2-7", "TRBJ1-1"],
        "junction_aa": ["CASSLGQGYEQYF", "CASSLGQGYEQYF", "CASSPDRGNTEAFF"],
        "count": [3, 2, 1],
    })
    clones = call_clonotypes(df)
    assert len(clones) == 2
    assert clones.iloc[0]["count"] == 5
