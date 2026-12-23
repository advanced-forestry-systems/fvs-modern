#!/usr/bin/env python3
"""Greg Johnson's CONUS mortality (gompit on crown ratio + crown closure at tree
tip), applied at projection time. This is the engine-facing core that the
perseus projection path calls to override the variant's native survival.

Model (per species), annual hazard with an exposure offset for the cycle length:
    H_annual    = exp(b0 + b1*(cr+0.01)^b2 + b3*cch^b4)
    P_survive(T)= exp(-H_annual * T)          # T = cycle length in years

Coefficients come from the re-fit (greg_mortality_coefficients.csv, columns
SPCD,b0..b4). Species without a fitted row fall back to survival=None so the
caller keeps the variant's native mortality for that tree.

TWO CONVENTIONS SHARE THAT FILE NAME, with opposite meaning of eta:
  "hazard"    calibration/R/35_fit_greg_mortality_cch.R re-fit: eta is a log annual
              hazard, annual survival = exp(-exp(eta)). The default here.
  "survival"  config/greg_mortality_coefficients.csv, the file the Fortran engine
              reads (GOMPSURV in src-converted/base/gompmort.f90): eta is a
              survival index, annual survival = 1 - exp(-exp(eta)), compounded
              over the cycle.
Read under the wrong convention, a healthy tree gets an annual survival near 0.01
instead of 0.99 (checked 2026-12-23 on the 92 species in the config file). The
loader therefore evaluates a reference tree and refuses a file whose implied
annual survival is below REF_MIN_ANNUAL_SURVIVAL.

Integration point (perseus_100yr_projection.py): after each cycle's treelist is
produced, compute cr and cch per tree, call period_survival(), and scale TPA by
the survival probability instead of using FVS's own mortality. cch must be the
crown closure at the subject tree's tip; if it is not available from the FVS
output it has to be recomputed from the cycle treelist (crown-width profile) --
that recomputation is the remaining piece before the projection-level
old-vs-new comparison can run.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

CONVENTIONS = ("hazard", "survival")
# Reference tree for the convention check: crown ratio 0.5, crown closure at tip 0.3.
REF_CR, REF_CCH = 0.5, 0.3
# No fitted species set should give a vigorous tree less than an even chance of
# surviving one year; a median below this means the file is on the other convention.
REF_MIN_ANNUAL_SURVIVAL = 0.5


class GregMortality:
    def __init__(self, coeff_csv: str, convention: str = "hazard"):
        if convention not in CONVENTIONS:
            raise ValueError(f"convention must be one of {CONVENTIONS}, got {convention!r}")
        self.convention = convention
        df = pd.read_csv(coeff_csv)
        self.coef = {int(r.SPCD): (r.b0, r.b1, r.b2, r.b3, r.b4)
                     for r in df.itertuples(index=False)}
        ref = [self.period_survival(s, REF_CR, REF_CCH, 1.0) for s in self.coef]
        if ref and float(np.median(ref)) < REF_MIN_ANNUAL_SURVIVAL:
            other = CONVENTIONS[1 - CONVENTIONS.index(convention)]
            raise ValueError(
                f"{coeff_csv}: median annual survival of a reference tree (cr {REF_CR}, "
                f"cch {REF_CCH}) is {float(np.median(ref)):.4f} under the {convention!r} "
                f"convention. The file is probably on the {other!r} convention; "
                f"pass convention={other!r}."
            )

    def has(self, spcd: int) -> bool:
        return int(spcd) in self.coef

    def annual_hazard(self, spcd, cr, cch):
        """exp(eta) for one tree. Returns None if species unfit.

        Under the "hazard" convention this is the annual mortality hazard. Under the
        "survival" convention it is the engine's survival index, not a hazard.
        """
        c = self.coef.get(int(spcd))
        if c is None:
            return None
        b0, b1, b2, b3, b4 = c
        cr = min(max(float(cr), 1e-4), 1.0)
        cch = max(float(cch), 0.0)
        eta = b0 + b1 * (cr + 0.01) ** b2 + b3 * (cch ** b4 if cch > 0 else 0.0)
        eta = min(max(eta, -30.0), 30.0)
        return float(np.exp(eta))

    def period_survival(self, spcd, cr, cch, years):
        """P(survive `years`). None if species unfit (caller keeps native rate)."""
        H = self.annual_hazard(spcd, cr, cch)
        if H is None:
            return None
        if self.convention == "survival":
            # GOMPSURV: annual survival 1 - exp(-exp(eta)), compounded over the cycle
            return float((1.0 - np.exp(-H)) ** float(years))
        return float(np.exp(-H * float(years)))

    def apply_to_treelist(self, tl: pd.DataFrame, years: float,
                          spcd_col="SpeciesFIA", cr_col="CrRatio",
                          cch_col="CCH", tpa_col="TPA") -> pd.DataFrame:
        """Scale TPA by period survival per tree. Rows whose species is unfit are
        left unchanged (native mortality assumed already applied upstream)."""
        out = tl.copy()
        surv = []
        for _, r in out.iterrows():
            s = self.period_survival(r[spcd_col], r.get(cr_col, 0.5),
                                     r.get(cch_col, 0.0), years)
            surv.append(1.0 if s is None else s)
        out[tpa_col] = out[tpa_col] * np.array(surv)
        return out
