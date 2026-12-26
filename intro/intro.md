---
title: "How far past the equator does Pólya's law hold? An introduction to sharp Neumann Pólya thresholds on spherical caps"
description: "A plain-language introduction to why free-edge spherical drums on the three-sphere obey Pólya's eigenvalue inequality strictly past a hemisphere (up to 107.17 degrees), why trapped equatorial waves break the inequality in every dimension, and why dimension three stands alone."
author: "Michaël Perreault"
date: "2026-12-26"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Past the equator: Neumann Pólya on spherical caps"
header-includes:
  - \floatplacement{figure}{H}
---

**Abstract.** A spherical cap with a free edge keeps obeying Pólya's eigenvalue inequality even when it is larger than a hemisphere. On the three-sphere this lasts up to an exact angle of about 107.17 degrees. This text explains, without requiring formulas, where that angle comes from, why waves trapped near the equator eventually break the inequality in every dimension, and why dimension three is the only one where the lowest tone decides the limit beyond the hemisphere. It accompanies the research paper *Sharp Neumann Pólya Radii, Equatorial Trapping, and Dimensional Phase Transitions on Geodesic Spherical Caps*.

**Keywords.** Pólya's conjecture; Neumann eigenvalues; spherical caps; equatorial trapping; dimensional phase transition.

*Version 1.0.1, 2026-12-26. DOI: [10.5281/zenodo.25645528](https://doi.org/10.5281/zenodo.25645528). This text is licensed under CC BY 4.0.*

# Counting tones on a curved drum {#sec.question}

Imagine a drum shaped like a cap sliced off a round sphere: a small polar dome, a full hemisphere, or a large cap reaching past the equator and wrapping most of the way around the sphere. When you strike the drum, it vibrates at a discrete ladder of natural frequencies (its eigenvalues). Two boundary rules are classic. Under the *Dirichlet* rule, the rim of the cap is clamped flat. Under the *Neumann* rule, the rim is left completely free to move up and down.

Hermann Weyl showed more than a century ago that the number of tones up to a high frequency grows in proportion to the volume of the drum. George Pólya conjectured in 1954 that for flat Euclidean drums this volume formula does not merely approximate the count at high frequency: it separates the two boundary rules at every frequency, staying above the clamped count and below the free-edge count.

On a curved sphere, however, positive curvature bends geodesics back toward each other and closes them into great circles. That changes the story dramatically. An earlier paper [Per26] found the exact cutoff angles where Pólya's inequality stops holding for spherical caps on the ordinary two-sphere (both clamped and free-edge stop right at the hemisphere, 90 degrees) and for clamped caps on the three-sphere (which already fail before the hemisphere, at about 83.19 degrees). What happens for free-edge caps on the three-sphere and in higher dimensions was left open.

# Why the three-sphere crosses the equator {#sec.s3}

A free-edge hemisphere on the three-sphere turns out to have spare room. Every single free-edge tone on the three-dimensional hemisphere sits strictly below where Weyl's volume formula would place it; even the very first non-constant tone sits well under the threshold. Because of that slack, you can enlarge the cap past the 90-degree equator and still satisfy Pólya's inequality at every frequency, from zero all the way to infinity.

How far past the equator can you go? Our main result determines the exact sharp cutoff angle on the three-sphere:

- Pólya's free-edge inequality holds for all frequencies if and only if the cap's angular radius is at most about **107.1678 degrees** (1.870431623056319 radians).
- That angle is pinned down by a single concrete event: it is the exact radius where the very first non-constant free-edge tone catches up to Weyl's threshold.
- For every radius strictly larger than 107.1678 degrees, Pólya's inequality fails, and for every radius up to and including 107.1678 degrees, it holds at every frequency without exception.

This makes the free-edge three-sphere cap the first known spherical cap whose sharp Pólya radius strictly exceeds a hemisphere.

![Spectral phase diagram of geodesic caps on the three-sphere and high-energy equatorial trapping.](../figures/fig1_s3_phase_diagram.png){width=100%}

<!-- audio-description
Figure 1 has two panels. Panel (a) shows the spectral phase diagram of geodesic caps on the three-sphere from 0 to 180 degrees. Below 90 degrees, both clamped and free-edge caps are shown, with the clamped cutoff at 83.19 degrees. Past the hemisphere at 90 degrees, free-edge Pólya continues to hold up to the sharp cutoff at 107.17 degrees, where the first non-constant eigenvalue crosses Weyl's curve. Beyond 107.17 degrees, the inequality fails at the first eigenvalue, and past the equatorial-trapping threshold at 125.26 degrees it also fails infinitely often at arbitrarily high frequencies. Panel (b) compares the exact eigenvalue counting error against Weyl's term at high frequency, showing the deep periodic downward spikes caused by equatorial trapped modes.
-->

Figure 1 maps out the full portrait on the three-sphere. Below 90 degrees, clamping the rim fails early at 83.19 degrees, while leaving the rim free succeeds all the way past the equator to 107.17 degrees. Beyond 125.26 degrees, a second phenomenon kicks in: high-frequency waves begin violating the inequality over and over again forever.

# Waves trapped along the equator {#sec.trapping}

Why do large free-edge caps eventually fail at high frequency? Once a cap reaches past 90 degrees, it encloses the entire equator. Great circles that travel close to the equator never touch the boundary rim of the cap at all. A wave moving along such an equatorial belt barely feels that a small polar cap has been removed from the far side of the sphere: it behaves almost identically to a wave on the complete, uncut sphere.

On a complete sphere, frequencies pile up into huge degenerate clusters at special integer levels. Just below each cluster, the count of tones lags behind the smooth average before jumping all at once. On a cap with a free boundary, waves that hit the rim gain a positive bonus from the boundary, while waves trapped near the equator suffer the full-sphere downward lag.

We prove a universal formula valid in **every** dimension from two upward: whenever the cap passes an explicit critical angle depending only on the dimension, the downward lag of equatorial trapped waves beats the positive boundary bonus infinitely often at high frequency. As the dimension grows, this equatorial-trapping cutoff shrinks steadily back toward 90 degrees. In high dimensions, almost all of the sphere's area concentrates in a razor-thin belt around the equator, so extending even a few degrees past a hemisphere traps enough waves to break Pólya's inequality at high frequency.

# Why dimension three stands alone {#sec.transition}

Putting the lowest tone and the equatorial trapped waves side by side uncovers a clean dimensional phase transition across all spheres, illustrated in Figure 2:

- **In dimension two:** the lowest tone already breaks Pólya right at the hemisphere (90 degrees), long before equatorial trapping activates at 138.19 degrees.
- **In dimension three:** the lowest tone breaks Pólya at 107.17 degrees, strictly past the hemisphere yet still well before equatorial trapping activates at 125.26 degrees.
- **In dimension four:** the roles reverse. Equatorial trapping activates at 119.12 degrees, while an explicit test wave certifies that the lowest tone is still safely below Weyl's bound there (only crossing near 125.14 degrees). High-frequency waves overtake the lowest tone.
- **In dimension five and every higher dimension:** a one-line integral identity proves that the lowest tone stays strictly below Weyl's bound on every super-hemispherical cap, all the way up to the full sphere. Yet equatorial trapping still breaks Pólya at high frequency on every cap past the shrinking cutoff.

Dimension three is therefore the unique dimension in which a spherical cap's sharp free-edge Pólya radius strictly exceeds a hemisphere while still being decided by its fundamental tone.

![Universal dimensional phase transition across spheres of dimension 2 through 12.](../figures/fig2_dimensional_transition.png){width=100%}

<!-- audio-description
Figure 2 has two panels. Panel (a) plots the critical cap angles in degrees against sphere dimension from 2 to 12. The equatorial-trapping upper bound drops smoothly from 138.19 degrees in dimension 2 through 125.26 degrees in dimension 3 and 119.12 degrees in dimension 4, approaching 90 degrees as dimension increases. The first-eigenvalue threshold starts at 90 degrees in dimension 2, rises to 107.17 degrees in dimension 3, and rises past the equatorial-trapping curve to 125.14 degrees in dimension 4 before disappearing entirely in dimensions 5 and higher. Panel (b) plots the first-eigenvalue Weyl ratio, showing it staying strictly below 1 for all dimensions 5 and higher.
-->

Figure 2 displays this crossover across dimensions two through twelve: the equatorial-trapping curve narrows steadily toward 90 degrees and overtakes the lowest-tone threshold at dimension four, while from dimension five onward the lowest tone stays strictly below Weyl's bound on every super-hemispherical cap.

# Averaging smooths out the equatorial spikes {#sec.riesz}

Even when a cap on the three-sphere is so large (past 125.26 degrees) that the raw count of tones dips below Weyl's curve infinitely often, those downward dips are sharp sawtooth oscillations around the full-sphere clusters. If you average the counting function by integrating it up to a frequency cutoff (forming the first Riesz mean, a standard measure of total vibrational energy), the positive and negative halves of every equatorial sawtooth cancel out. We prove that for all sufficiently large frequencies, the averaged inequality survives with a strictly positive boundary surplus even in caps where the pointwise count fails infinitely often.

# How the proof is checked {#sec.proof}

The large-frequency regimes on the three-sphere are proved purely by hand using exact identities, convexity of wave amplitudes, and a two-parity counting method that avoids exponential sums completely; the high-frequency equatorial-trapping theorem in every dimension uses standard exponential-sum estimates (van der Corput's method), and the dimensional phase transition for dimensions five and higher follows from an elementary integral identity. On the three-sphere, the finite range of small and medium frequencies is verified by a standalone C99 computer program that uses directed hardware rounding intervals, zero external math libraries, zero fused multiply-add instructions, and produces byte-identical certificate files at different compiler optimization levels. An independent 50-digit arbitrary-precision script verifies every scalar constant enclosure and spot-checks the analytic identities, inequalities, and exact eigenvalue counts with zero discrepancies.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

*Sharp Neumann Pólya Radii, Equatorial Trapping, and Dimensional Phase Transitions on Geodesic Spherical Caps*, Michaël Perreault. Preprint, version 1.0, 2026-12-25 (this repository, `paper.md` / `neumann-spherical-caps-polya.pdf`); it continues the earlier work [Per26].

# References {#sec.refs .unnumbered}

- **[Per26]** M. Perreault, *The Sharp Pólya Radius for Geodesic Caps: Dirichlet and Neumann on the Two-Sphere, Dirichlet on the Three-Sphere*, v1.0.1, Zenodo (2026), doi:10.5281/zenodo.25571365.
