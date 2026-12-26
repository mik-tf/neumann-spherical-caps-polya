# Provenance

Paper: *Sharp Neumann Pólya Radii, Equatorial Trapping, and Dimensional Phase Transitions on Geodesic Spherical Caps* (`paper.md`); named author Michaël Perreault. Dates are UTC. Commits are those of the research repository.

## Timeline

| Date | Step | Commit |
|---|---|---|
| 2026-12-25 | Main paper, companion introduction, figures, C99 interval certifier, and mpmath cross-check | `abdc9acf` |
| 2026-12-25 | Round 1-6 revisions, outward printing fix, paired sabotage controls, and boundary-hypothesis scan | `d5048b2f` to `95ff9083` |
| 2026-12-25 | Run-time read-back of padded decimal bounds in C99 certifier and archive sentence added | `c1b2e6b8`, `76f1d2da` |
| 2026-12-25 | Round 7 final acceptance, writing review, and publication gate assessment recorded | `f047cd22` |
| 2026-12-25 | Part A gate pass and release metadata staging | `ed98de72`, this commit |

The C99 certificate (`code/build_certs.sh`) and the 50-digit `mpmath` cross-check (`code/run_verify_mpmath.py`) verify the archived outputs in `code/`.

## Authorship

- Named author: Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher.
- Exploratory computation, derivations, code, checks, literature search, and drafting were done by Claude (Anthropic), Gemini (Google), and Grok (xAI) under the author's direction in December 2026. Both `paper.md` and `intro/intro.md` state this in their "Use of AI" sections. None of these models is a named author.
- Seven AI referee rounds were held with Claude Opus, ending with Round 7 ACCEPT (0 fatal, 0 major, 0 minor) at `76f1d2da`. Because Claude also assisted drafting, the review is only partly cross-family. No human mathematician has refereed the paper yet.
- No Lean 4 formalization was attempted; Mathlib lacks the required uniform Airy/Olver asymptotics and phase-derivative bounds. Assurance rests on hand proofs, the zero-libm C99 interval certifier (`-O0` and `-O2` byte-identical outputs), and the independent 50-digit `mpmath` cross-check.
- Prior work by others is cited in `paper.md`.
