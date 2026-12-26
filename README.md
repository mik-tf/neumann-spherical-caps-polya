# Sharp Neumann Pólya Radii, Equatorial Trapping, and Dimensional Phase Transitions on Geodesic Spherical Caps

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-26. (DOI: [10.5281/zenodo.25645528](https://doi.org/10.5281/zenodo.25645528))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25645528.svg)](https://doi.org/10.5281/zenodo.25645528)

We determine the sharp Neumann Pólya radius on geodesic caps `B_T` of `S^3`, establish a universal high-energy equatorial-trapping failure threshold `T_asymp(d)` for all dimensions `d >= 2`, uncover a dimensional phase transition at `d = 4` and `d >= 5`, and prove sharp first Neumann Riesz-mean comparisons on `S^3`.

## Main results

- **Sharp `S^3` Neumann Pólya radius (Theorem 1):** `N_N(B_T; lambda) >= (2T - sin 2T)/(6 pi) lambda^(3/2)` holds for all `lambda >= 0` if and only if `T <= T_N*(3) = 1.870431623056319...` rad (`107.167837868932...` deg), the unique radius where `mu_1(B_T)` meets `W_3(T; mu_1(B_T)) = 1`.
- **Universal equatorial-trapping breakdown (Theorem 2):** In every dimension `d >= 2`, equatorial trapped modes force failure of Neumann Pólya infinitely often as `lambda -> infinity` whenever `T > T_asymp(d) := pi - arcsin((2/3)^(1/(d-1)))`.
- **Dimensional phase transition (Corollary 1):** `d = 3` is the unique dimension with `T_N*(d) > pi/2` governed by `mu_1`; at `d = 4`, equatorial trapping overtakes `mu_1` (`T_N*(4) <= 119.123 deg < T_1*(4) ~ 125.137 deg`); for all `d >= 5`, `mu_1(B_T)` never violates Pólya's bound on any super-hemispherical cap.
- **Neumann Riesz-mean comparison on `S^3` (Theorem 3):** `R_1^(N)(B_T; lambda) >= (2T - sin 2T)/(15 pi) lambda^(5/2)` holds for all `lambda >= 0` when `T <= T_N*(3)` and survives asymptotically with a positive boundary surplus even past `T_asymp(3)`.

## Contents

- `neumann-spherical-caps-polya.pdf` and `paper.md`: the research paper.
- `intro/`: a plain-language companion introduction (`intro.md`, `intro.pdf`).
- `figures/`: the three manuscript figures (`fig1_s3_phase_diagram.png`, `fig2_dimensional_transition.png`, `fig3_phase_and_riesz.png`).
- `code/`: zero-libm C99 directed-rounding SSE2 interval certifier (`cert_s3_neumann.c`), `build_certs.sh`, `verify_mpmath.py`, `run_verify_mpmath.py`, `generate_figures.py`, archived transcripts (`build_certs.txt`, `cert_constants.txt`, `cert_s3_neumann_failure.txt`, `cert_s3_neumann_sub.txt`, `cert_s3_neumann_sup_mid.txt`, `cert_s3_neumann_sup_low.txt`, `verify_mpmath.txt`), and `SHA256SUMS`.
- `results/`: residual-risk audit and boundary-hypothesis scan receipt (`residual_risk_audit_2026-12-25.txt`).
- `PROVENANCE.md`: timeline and authorship record.

## Verification

On x86-64 Linux with `gcc`, `objdump`, `ldd`, and Python 3 (with `mpmath`):

```bash
bash code/build_certs.sh build/certs
python3 -I code/run_verify_mpmath.py
```

`code/build_certs.sh` compiles `code/cert_s3_neumann.c` at `-O0` and `-O2` with `-std=c99 -Wall -Wextra -mfpmath=sse -msse2 -mno-fma -fno-fast-math -ffp-contract=off -frounding-math -fno-builtin`, audits both binaries for zero FMA, zero `libm`, zero `sqrtsd`, and zero x87 instructions, confirms byte-identical `-O0` and `-O2` outputs, and verifies an exact SHA-256 match against the archived transcripts in `code/`. `code/run_verify_mpmath.py` runs independent 50-digit `mpmath` checks across all 11 scalar constant enclosures and spectral spot-checks (`0` violations).

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
