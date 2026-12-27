# Degenerate stand guards, 24 December 2026

Unit drivers for the fixes to the mortality search (`varmrt`), the height to diameter
inverse (`htdbh`) and `r9clark`. "Before" is `main` at 985f5fa. gfortran 10.2.1,
`-cpp -DCMPgcc -std=legacy -w -fallow-argument-mismatch`, no floating point traps.

**Table 1.** Results before and after the fixes.

| Driver | Inputs | Before | After |
|:---:|:---:|:---:|:---:|
| `drv_varmrt.f90` | 20,000 random tree lists for each of ACD, NE, CS, SN, CR | 168, 168, 172, 179, 184 did not return within 0.7 s | all return; every case that returned before is bit identical |
| `drv_htdbh.f90` | every species but the last, height 5 to 300 ft by 0.1, in NE, ACD, ADK, SN, CS, LS | NaN diameter for 6, 6, 6, 47, 2, 6 species | no NaN; all other values bit identical |
| `drv_clark.f90` | 4 species, 60 to 300 ft by 5, sawtimber and pulpwood | all volumes zero for sawtimber from 190 to 200 ft up | cubic volume kept, board feet zero; volumes that were nonzero are unchanged |

All `varmrt` cases that did not return asked for nearly the whole stand (at least 98
percent of the trees). None of the 10,000 ordinary kill targets per variant did.

The regression keyfiles `net01` (NE and ACD executables), `cst01`, `cst01_method5`,
`lst01` and `snt01` give identical `.sum` files before and after, apart from the
header line. The BC and ON changes were checked by compilation only
(the ON mortality search was later run on its own, see below).

The mortality search was then rerun with `-ffpe-trap=invalid,zero,overflow` for all 16
US and Acadian or Adirondack variants that have it (ACD, ADK, AK, BM, CA, CR, CS, EC, LS,
NC, NE, SN, SO, TT, UT, WS): 20,000 lists each, no trap, no hang, and no shortfall above
0.01 percent of the target.

That rerun left out the underflow trap, which the USDA makefile also sets. With
`-ffpe-trap=invalid,zero,overflow,underflow` the same code stopped on 725 to 760 of
4,000 lists in ACD, ADK, NE, CS and LS, all in `(1.0-EFFTR(I))**NPASS`. Bahaaeddin
Alaila (University of Georgia) reported this underflow and one in the Ontario survival
rate, and both fixes follow his in FVSjl. The power is now skipped where it is below
1E-10 and cannot change the REAL*4 result, and the Ontario exponent is held to 80 in
place of 88. On 27 December 2026 all 17 routines, Ontario included, ran 20,000 lists each
(gfortran 13.3.0, tree diameters set): no trap, hang or shortfall with all four traps on,
and every kill was bit identical to the previous code without traps. The five keyfiles
above and `net01` on ACD again gave the same `.sum` files as `main`.

Three points differ from the FVSjl patches. When `TEMSUM = 0` and `NPASS = 0` trees can
still be left to kill, so the search steps up instead of leaving. With upstream
`cs/varmrt.f` plus the FVSjl patches and an unconditional `TEMSUM = 0` exit, 138 of
20,000 lists fell short of the target, by up to 15 percent (NE: 151). The upward search
stops when another pass does not raise `TEMSUM`; the same patched CS and NE code did not
return on 3 lists each. The routine returns when `PASS1 = 0`, which would otherwise
divide by zero.

Compile a driver with the variant's includes, for example:

    S=src-converted; F="-cpp -DCMPgcc -std=legacy -w -fallow-argument-mismatch"
    gfortran $F -I$S/acd/common -I$S/common -I$S/acd drv_varmrt.f90 $S/acd/varmrt.f90 -o vm
    ./vm 1 20000

`drv_varmrt.f90` now sets tree diameters and prints a hash of every kill. AK, BM, NC, SO, TT
and UT name the routine `SEAMRT`, `BMTMRT`, `NWCMRT`, `SCOMRT`, `TTMRT` and `UTMRT`, and ON
takes the quadratic mean diameter as a fourth argument.

Copy the `.f90` source next to the driver first if `INCLUDE` picks up another variant's
headers. `drv_clark.f90` links against the compiled `volume/NVEL` sources.
