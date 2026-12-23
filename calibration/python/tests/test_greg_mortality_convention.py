"""The two files named greg_mortality_coefficients.csv use opposite conventions for eta.
GregMortality must refuse a file read under the wrong one (2026-12-23)."""
import os
import sys

import numpy as np
import pandas as pd
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from greg_mortality import GregMortality  # noqa: E402

ENGINE_CSV = os.path.join(HERE, "..", "..", "..", "config", "greg_mortality_coefficients.csv")


def test_engine_file_is_refused_under_the_hazard_convention():
    with pytest.raises(ValueError, match="survival"):
        GregMortality(ENGINE_CSV)


def test_engine_file_matches_gompsurv_under_the_survival_convention():
    g = GregMortality(ENGINE_CSV, convention="survival")
    d = pd.read_csv(ENGINE_CSV)
    r = d.iloc[0]
    cr, cch, years = 0.4, 0.6, 10.0
    eta = r.b0 + r.b1 * (cr + 0.01) ** r.b2 + r.b3 * cch ** r.b4
    expect = (1.0 - np.exp(-np.exp(eta))) ** years
    assert g.period_survival(int(r.SPCD), cr, cch, years) == pytest.approx(expect, rel=1e-12)
    ref = [g.period_survival(s, 0.5, 0.3, 1.0) for s in g.coef]
    assert 0.9 < float(np.median(ref)) < 1.0


def test_hazard_file_keeps_the_original_behaviour(tmp_path):
    p = tmp_path / "hazard.csv"
    pd.DataFrame(dict(SPCD=[12], n=[100], b0=[-4.5], b1=[0.2], b2=[-0.5], b3=[0.3], b4=[1.0])).to_csv(p, index=False)
    g = GregMortality(str(p))
    H = np.exp(-4.5 + 0.2 * 0.51 ** -0.5 + 0.3 * 0.3)
    assert g.period_survival(12, 0.5, 0.3, 5.0) == pytest.approx(np.exp(-5.0 * H), rel=1e-12)
    with pytest.raises(ValueError, match="hazard"):
        GregMortality(str(p), convention="survival")


def test_unknown_convention_is_rejected():
    with pytest.raises(ValueError):
        GregMortality(ENGINE_CSV, convention="period")
