---
title: "Sharp Neumann Pólya Radii, Equatorial Trapping, and Dimensional Phase Transitions on Geodesic Spherical Caps"
description: "Sharp Neumann Pólya threshold radius on S^3 geodesic caps exceeding the hemisphere, universal high-energy equatorial-trapping breakdown in all dimensions d >= 2, dimensional phase transition at d = 4, and sharp Riesz-mean comparisons."
author: "Michaël Perreault"
date: "2026-12-26"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Sharp Neumann Pólya radii on spherical caps"
header-includes:
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Let $B_T \subset S^d$ be the open geodesic cap of radius $T \in (0, \pi)$ on the unit $d$-sphere, and let $N_N(B_T; \lambda)$ count its Neumann eigenvalues (including $\mu_0 = 0$) against the Weyl term $W_d(T; \lambda) = \omega_d \mathrm{Vol}(B_T)(2\pi)^{-d} \lambda^{d/2}$. On $S^3$, where $W_3(T; \lambda) = (2T - \sin 2T)\lambda^{3/2}/(6\pi)$, we prove that $N_N(B_T; \lambda) \ge W_3(T; \lambda)$ holds for all $\lambda \ge 0$ if and only if $T \le T_N^*(3) = 1.870431623056319\ldots$ rad ($107.167837868932\ldots^\circ$), the unique radius where $\mu_1(B_T)$ meets $W_3(T; \mu_1(B_T)) = 1$. Unlike $S^2$ (threshold $\pi/2$) and $S^3$ Dirichlet ($83.192^\circ < \pi/2$), $T_N^*(3)$ strictly exceeds a hemisphere. The proof combines an exact closed-form modulus polynomial $M_\ell(r)$ on $S^3$, a universal Ermakov-Pinney phase-derivative sandwich, a two-parity clean-split layer-cake lattice count, and a zero-libm C99 directed-rounding interval verification on bounded spectral regions. In every dimension $d \ge 2$, we prove purely analytically that equatorial trapped modes force $\liminf (N_N(B_T; \lambda) - W_d(T; \lambda))\lambda^{-(d-1)/2} \le (3\sin^{d-1} T - 2)/(2(d-1)!)$ as $\lambda \to \infty$, yielding $T_N^*(d) \le T_{\mathrm{asymp}}(d) := \pi - \arcsin((2/3)^{1/(d-1)}) \to (\pi/2)^+$ as $d \to \infty$. Pairing this with an explicit $S^4$ trial function and the identity $\mu_1(B_T) < d$ ($T > \pi/2$) reveals a sharp dimensional phase transition: $d = 3$ is the unique dimension with $T_N^*(d) > \pi/2$ governed by $\mu_1$; at $d = 4$, equatorial trapping overtakes $\mu_1$ ($T_N^*(4) \le 119.123^\circ < T_1^*(4) \approx 125.137^\circ$); and for all $d \ge 5$, $\mu_1(B_T)$ never violates Pólya's bound on any super-hemispherical cap. Finally, we prove that the first Neumann Riesz mean obeys $R_1^{(N)}(B_T; \lambda) \ge (2/5) W_3(T; \lambda)\lambda$ for all $\lambda \ge 0$ when $T \le T_N^*(3)$, and for all sufficiently large $\lambda$ survives with a positive boundary surplus even past $T_{\mathrm{asymp}}(3)$ where pointwise Pólya fails infinitely often.

**Keywords.** Pólya's conjecture; Neumann eigenvalues; spherical cap; three-sphere; Laplace-Beltrami operator; equatorial trapped modes; Weyl's law; Riesz means; interval arithmetic.

**MSC 2020.** 35P15, 35P20, 58J50, 33C45, 11P21.

*Version 1.0.1, 2026-12-26. DOI: [10.5281/zenodo.25645528](https://doi.org/10.5281/zenodo.25645528). CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

For a bounded Lipschitz domain $\Omega$ in a Riemannian $d$-manifold, let $0 < \lambda_1 \le \lambda_2 \le \cdots$ and $0 = \mu_0 < \mu_1 \le \mu_2 \le \cdots$ denote the Dirichlet and Neumann eigenvalues of the Laplace-Beltrami operator $-\Delta$, counted with multiplicity, and let
$$N_D(\Omega; \lambda) := \#\{k \ge 1 : \lambda_k \le \lambda\}, \qquad N_N(\Omega; \lambda) := \#\{k \ge 0 : \mu_k \le \lambda\}.$$
Pólya conjectured for Euclidean domains that the leading Weyl term
$$W_d(\Omega; \lambda) := \frac{\omega_d \mathrm{Vol}(\Omega)}{(2\pi)^d}\,\lambda^{d/2}, \qquad \omega_d := \frac{\pi^{d/2}}{\Gamma(d/2 + 1)},$$
always separates the two counting functions:
$$N_D(\Omega; \lambda) \le W_d(\Omega; \lambda) \le N_N(\Omega; \lambda), \qquad \lambda \ge 0.$$
By right-continuity of $N_N$ and strict monotonicity of $W_d$, the Neumann Pólya inequality $N_N(\Omega; \lambda) \ge W_d(\Omega; \lambda)$ for all $\lambda \ge 0$ is equivalent to $W_d(\Omega; \mu_k) \le k$ for every $k \ge 1$ (since 0-indexing $0 = \mu_0 < \mu_1 \le \cdots$ gives $N_N(\Omega; \mu_k^-) = k$ whenever $\mu_{k-1} < \mu_k$, and if $N_N(\Omega; \lambda) = m$ then $\mu_{m-1} \le \lambda < \mu_m$). On the round unit sphere $S^d$, positive curvature alters the low spectrum and creates closed great circles, so neither inequality can hold for all domains. For geodesic caps $B_T = \{x \in S^d : \mathrm{dist}_{S^d}(x, p) < T\}$ of geodesic radius $T \in (0, \pi)$, the natural sharp problem is to determine the exact critical radii up to which the Dirichlet and Neumann Pólya inequalities hold for every $\lambda \ge 0$.

For $S^2$ (both Dirichlet and Neumann) and for $S^3$ Dirichlet, the sharp Pólya radii were determined in [Per26]: on $S^2$, both Dirichlet and Neumann Pólya hold if and only if $T \le \pi/2$; on $S^3$, Dirichlet Pólya holds if and only if $T \le T_D^*(3) = 1.4519803178\ldots$ rad ($83.19234415^\circ < 90^\circ$). The Neumann problem on $S^3$ and in higher dimensions $S^d$ ($d \ge 3$) was explicitly left open in [Per26].

On $S^3$, the volume of $B_T$ is $\mathrm{Vol}(B_T) = \pi(2T - \sin 2T)$, giving
$$W_3(T; \lambda) = \frac{2T - \sin 2T}{6\pi}\,\lambda^{3/2}.$$
At the hemisphere $T = \pi/2$, the Neumann eigenvalues are $k(k+2)$ ($k \ge 0$) with multiplicity $\binom{k+2}{2}$, so $N_N(B_{\pi/2}; k(k+2)^-) = \frac{k(k+1)(k+2)}{6} > \frac{1}{6}(k(k+2))^{3/2} = W_3(\pi/2; k(k+2))$ strictly for every $k \ge 1$ [FMS25]. In particular, at the first positive eigenvalue $\mu_1(B_{\pi/2}) = 3$, one has $W_3(\pi/2; 3) = \sqrt{3}/2 \approx 0.8660 < 1$. This positive hemispherical slack opens a qualitatively new geometric regime: Neumann Pólya on $S^3$ survives strictly past the hemisphere, into caps $B_T$ that contain the entire equator and support positive-measure families of trapped equatorial great circles.

## Main results {#sec.results}

Our first theorem settles the sharp Neumann Pólya radius on the three-sphere.

```{=latex}
\begin{theorem}[Sharp Neumann Pólya radius on $S^3$]\label{thm:s3}
```
Let $B_T \subset S^3$ be the geodesic cap of radius $T \in (0, \pi)$, and let $\mu_1(B_T)$ be its first positive Neumann eigenvalue. There is a unique radius $T_N^*(3) \in (\pi/2, \pi)$ solving $W_3(T; \mu_1(B_T)) = 1$, namely the unique root in $(\pi/2, \pi)$ of
$$\big(2\cos^2 T + (1 - \nu^2)\sin^2 T\big)\sin(\nu T) - 2\nu \sin T \cos T \cos(\nu T) = 0, \qquad \nu = \sqrt{1 + \left(\frac{6\pi}{2T - \sin 2T}\right)^{2/3}}.$$
Pólya's Neumann inequality
$$N_N(B_T; \lambda) \ge \frac{2T - \sin 2T}{6\pi}\,\lambda^{3/2} \qquad \text{for all }\lambda \ge 0$$
holds if and only if $T \le T_N^*(3)$. Moreover,
$$T_N^*(3) \in [1.870431623056302,\; 1.870431623056339]\ \text{rad} \qquad (107.1678378689\ldots^\circ),$$
with $\mu_1(B_{T_N^*(3)}) \in [2.676445867876570,\; 2.676445867876621]$.
```{=latex}
\end{theorem}
```

<!-- statement
id: T1
label: PROVED
certificate: code/build_certs.txt
-->

To understand why $T_N^*(3)$ can exceed $\pi/2$ and what happens across all dimensions $d \ge 2$, we next analyze the high-energy behavior of super-hemispherical caps $B_T \subset S^d$ ($T \in (\pi/2, \pi)$). Although the two-term Weyl boundary contribution $+\frac{\omega_{d-1}\mathrm{Vol}(\partial B_T)}{4(2\pi)^{d-1}}\lambda^{(d-1)/2} = +\frac{\sin^{d-1} T}{2(d-1)!}\lambda^{(d-1)/2}$ is strictly positive for every $T \in (0, \pi)$, super-hemispherical caps carry a positive-measure set of equatorial closed geodesics that never meet $\partial B_T$. These trapped modes cluster exponentially tightly below every full-sphere eigenvalue $\lambda_K = K(K + d - 1)$, generating a synchronized jump of size $\frac{2}{(d-1)!}(1 - \sin^{d-1} T) K^{d-1}$ that directly opposes the positive boundary gain.

```{=latex}
\begin{theorem}[Universal equatorial-trapping breakdown on $S^d$]\label{thm:equatorial}
```
For every integer $d \ge 2$ and every geodesic radius $T \in (\pi/2, \pi)$,
$$\liminf_{\lambda \to \infty} \frac{N_N(B_T; \lambda) - W_d(T; \lambda)}{\lambda^{(d-1)/2}} \le \frac{3\sin^{d-1} T - 2}{2(d-1)!}.$$
Define the asymptotic equatorial-trapping threshold
$$T_{\mathrm{asymp}}(d) := \pi - \arcsin\!\left(\left(\frac{2}{3}\right)^{\frac{1}{d-1}}\right) \in \left(\frac{\pi}{2}, \pi\right).$$
Then for every $T \in (T_{\mathrm{asymp}}(d), \pi)$, the Neumann Pólya inequality $N_N(B_T; \lambda) \ge W_d(T; \lambda)$ fails strictly at infinitely many arbitrarily large eigenvalues $\lambda = \mu_j(B_T) \to \infty$ (for the inclusive right-continuous count after the jump, as well as in the left-limit form $W_d(T; \mu_k(B_T)) > k$). Consequently, the sharp Neumann Pólya radius $T_N^*(d) := \sup\{R \in (0, \pi) : N_N(B_T; \lambda) \ge W_d(T; \lambda)\ \forall T \le R,\ \forall \lambda \ge 0\}$ obeys
$$T_N^*(d) \le T_{\mathrm{asymp}}(d) = \frac{\pi}{2} + \sqrt{\frac{2\ln(3/2)}{d - 1}} + O(d^{-3/2}) \longrightarrow \frac{\pi}{2}^+ \qquad (d \to \infty).$$
```{=latex}
\end{theorem}
```

<!-- statement
id: T2
label: PROVED
-->

Comparing Theorem \ref{thm:equatorial} with the first-eigenvalue threshold $T_1^*(d)$ (the smallest radius where $W_d(T; \mu_1(B_T)) = 1$, when it exists) reveals a striking dimensional phase transition.

```{=latex}
\begin{corollary}[Dimensional phase transition across $S^d$]\label{cor:dim}
```
Let $T_1^*(d) := \inf\{T \in (0, \pi) : W_d(T; \mu_1(B_T)) \ge 1\}$ (with $\inf \emptyset = +\infty$).

1. For every $d \ge 2$ and every $T \in (\pi/2, \pi)$, $\mu_1(B_T) < d$.
2. For $d = 2$: $T_N^*(2) = T_1^*(2) = \pi/2 < T_{\mathrm{asymp}}(2) = \pi - \arcsin(2/3) \approx 138.190^\circ$ [Per26].
3. For $d = 3$: $T_N^*(3) = T_1^*(3) \approx 107.168^\circ \in (\pi/2, T_{\mathrm{asymp}}(3))$, where $T_{\mathrm{asymp}}(3) = \arccos(-1/\sqrt{3}) \approx 125.264^\circ$. Thus $d = 3$ is the unique dimension in which $T_N^*(d) > \pi/2$ is determined by $\mu_1$.
4. For $d = 4$: $W_4(T_{\mathrm{asymp}}(4); \mu_1(B_{T_{\mathrm{asymp}}(4)})) \le 0.93695 < 1$, so $T_N^*(4) \le T_{\mathrm{asymp}}(4) \approx 119.123^\circ < T_1^*(4) \approx 125.137^\circ$. Hence $d = 4$ is the first dimension where high-energy equatorial modes overtake $\mu_1$.
5. For every $d \ge 5$: $W_d(T; \mu_1(B_T)) < 2 d^{d/2}/d! < 1$ for all $T \in (\pi/2, \pi)$; in particular, $\mu_1$ never violates Pólya's inequality on any super-hemispherical cap, yet Neumann Pólya fails at infinity for all $T > T_{\mathrm{asymp}}(d)$.
```{=latex}
\end{corollary}
```

<!-- statement
id: T3
label: PROVED
certificate: code/build_certs.txt
-->

Finally, we compare pointwise Pólya counting against the first Neumann Riesz mean $R_1^{(N)}(B_T; \lambda) := \sum_{\mu_k \le \lambda} (\lambda - \mu_k) = \int_0^\lambda N_N(B_T; t)\,dt$, whose classical Weyl term on $S^3$ is $L_{1,3}^{\mathrm{cl}} \mathrm{Vol}(B_T) \lambda^{5/2} = \frac{2}{5} W_3(T; \lambda)\lambda = \frac{2T - \sin 2T}{15\pi}\lambda^{5/2}$.

```{=latex}
\begin{theorem}[Neumann Riesz-mean comparison on $S^3$]\label{thm:riesz}
```
For the first Neumann Riesz mean $R_1^{(N)}(B_T; \lambda)$ on $B_T \subset S^3$:

1. For every $T \in (0, T_N^*(3)]$ and every $\lambda \ge 0$,
   $$R_1^{(N)}(B_T; \lambda) \ge \frac{2T - \sin 2T}{15\pi}\,\lambda^{5/2}.$$
2. For every $T \in (0, \pi/2]$, the explicit two-term lower bound
   $$R_1^{(N)}(B_T; \lambda) \ge \frac{2T - \sin 2T}{15\pi}\,\lambda^{5/2} + \frac{\cos T(1 - \cos T)}{8}\,\lambda^2 - O_T(\lambda^{5/3})$$
   holds as $\lambda \to \infty$.
3. Even for $T \in (T_{\mathrm{asymp}}(3), \pi)$, where $N_N(B_T; \lambda) < W_3(T; \lambda)$ holds infinitely often, the integrated Riesz mean satisfies
   $$\liminf_{\lambda \to \infty} \frac{R_1^{(N)}(B_T; \lambda) - \frac{2T - \sin 2T}{15\pi}\,\lambda^{5/2}}{\lambda^2} \ge \frac{\sin^2 T}{8} > 0,$$
   because the $O(\lambda)$ equatorial sawtooth oscillations have mean zero over each full-sphere spectral shell and integrate only to $O(\lambda^{3/2})$.
```{=latex}
\end{theorem}
```

<!-- statement
id: T4
label: PROVED
-->

Figure 1 summarizes the spectral phase portrait on $S^3$ established by Theorems \ref{thm:s3} and \ref{thm:equatorial}, pairing the global curve $W_3(T; \mu_1(B_T))$ across all four geometric regimes with the high-energy resonant counting excess at five representative cap radii.

![Spectral phase diagram of geodesic caps on $S^3$ and high-energy equatorial trapping.](figures/fig1_s3_phase_diagram.png){width=100%}

<!-- audio-description
Two-panel figure for geodesic caps on the three-sphere. Panel (a) plots the Weyl ratio W_3(T; mu_1(B_T)) against the geodesic cap radius T from 0 to 180 degrees. Four vertical shaded bands separate the regimes: Dirichlet and Neumann Polya up to 83.19 degrees, Neumann Polya only from 83.19 to 107.17 degrees, low-energy failure only from 107.17 to 125.26 degrees, and high-energy equatorial failure above 125.26 degrees. The solid blue curve rises monotonically from about 0.64, passes through the hemisphere point (90 degrees, sqrt(3)/2 approximately 0.866), crosses the horizontal threshold line at 1.0 at T_N^*(3) approximately 107.17 degrees, and levels off near 1.73 as T approaches 180 degrees. Panel (b) plots the normalized counting excess (N_N(B_T; lambda) - W_3(T; lambda))/lambda at resonant shells against the spectral parameter nu from 5 to 55 for five cap radii: 60 degrees (green) and 107.17 degrees (blue) stay positive, between about 0.08 and 0.35; the hemisphere at 90 degrees (dashed gray) hugs just above zero; 120 degrees (dash-dotted orange) dips briefly below zero at low nu before remaining positive near 0.10; and 135 degrees (red), above T_asymp(3), stays negative, mostly above the dotted -1/8 line.
-->

As Figure 1 shows, the super-hemispherical window $(\pi/2, T_N^*(3)]$ sits strictly between the hemisphere and the equatorial-trapping threshold $T_{\mathrm{asymp}}(3) \approx 125.26^\circ$, while caps past $T_{\mathrm{asymp}}(3)$ suffer persistent negative resonant spikes approaching $(3\sin^2 T - 2)/4$. We next place these results in the context of earlier work on Euclidean, hyperbolic, and spherical Pólya inequalities.

## Relation to prior work {#sec.prior}

In Euclidean space, Pólya's Dirichlet conjecture for balls in all dimensions and Neumann conjecture for the planar disk were settled by Filonov, Levitin, Polterovich, and Sher [FLPS23], with higher-dimensional Euclidean Neumann balls recently proved independently by Li [Li26] and by Filonov, Levitin, Polterovich, and Sher [FLPS26]. On hyperbolic balls, Dai and Zhao [DZ26] proved strict shifted Dirichlet Pólya inequalities in all dimensions. On spheres and hemispheres, Freitas, Mao, and Salavessa [FMS25] established that Neumann Pólya holds on the hemisphere $S^d_+$ in every dimension $d \ge 2$, while Dirichlet Pólya holds on $S^2_+$ and fails on $S^d_+$ for $d \ge 3$ (see also Bérard and Besson [BB80] for $S^2_+$ and Coleman [Col22] for full spheres). For spherical caps, Baginski [Bag90], Ashbaugh and Benguria [AB95], Langford and Laugesen [LL23], and Bucur, Laugesen, Martinet, and Nahon [BLMN25] studied individual eigenvalue bounds and Szegő-Weinberger maximality (including failure of cap maximality for large areas); Buoso, Luzzini, Provenzano, and Stubbe [BLPS23] and Ilyin and Laptev [IL19] studied semiclassical expansions and Riesz means on spherical domains. In [Per26], the sharp Pólya radii were determined for $S^2$ (Dirichlet and Neumann, both $\pi/2$) and $S^3$ (Dirichlet, $T_D^*(3) \approx 83.192^\circ$).

**What is new.** A search of arXiv, OpenAlex, Crossref, and Zenodo (December 2026) found no earlier statement of the sharp Neumann Pólya radius $T_N^*(3) \approx 107.168^\circ$ on $S^3$ (the first spherical-cap Pólya radius exceeding a hemisphere), the exact modulus-polynomial phase-derivative sandwich on $S^3$, the two-parity clean-split layer-cake counting method for super-hemispherical caps, the universal equatorial-trapping threshold $T_{\mathrm{asymp}}(d) = \pi - \arcsin((2/3)^{1/(d-1)})$ for all $d \ge 2$, or the dimensional phase transition at $d = 4$ and $d \ge 5$.

# Exact Modulus Polynomial and Phase-Derivative Sandwich on $S^3$ {#sec.phase}

In geodesic polar coordinates $(r, \omega) \in (0, T) \times S^{d-1}$ on $B_T \subset S^d$, separating variables with spherical harmonics $Y_\ell(\omega)$ on $S^{d-1}$ of degree $\ell \ge 0$ (multiplicity $m_d(\ell) = \frac{2\ell + d - 2}{d - 2}\binom{\ell + d - 3}{d - 3}$ for $d \ge 3$; $m_3(\ell) = 2\ell + 1$, $m_4(\ell) = (\ell+1)^2$) reduces $-\Delta_{S^d} u = \lambda u$ to the radial Sturm-Liouville problem
$$-\big(\sin^{d-1} r \, R'(r)\big)' + \frac{\ell(\ell + d - 2)}{\sin^2 r} \sin^{d-1} r \, R(r) = \lambda \sin^{d-1} r \, R(r), \qquad r \in (0, T),$$
with regularity $R(r) \sim c r^\ell$ as $r \to 0^+$ and Neumann boundary condition $R'(T) = 0$.

On $S^3$ ($d = 3$), setting $v(r) := \sin r \, R(r)$ and $\nu := \sqrt{\lambda + 1} \ge 1$ (so $\lambda = \nu^2 - 1$) eliminates the first derivative cleanly:
$$v''(r) + \left(\nu^2 - \frac{\ell(\ell+1)}{\sin^2 r}\right) v(r) = 0, \qquad v'(T) - \cot T \, v(T) = 0. \tag{2.1}$$
Integrating $(2.1)$ against $R(r) \sin^2 r$ on $(0, T)$ yields $\lambda \int_0^T R^2 \sin^2 r\,dr = \int_0^T ((R')^2 \sin^2 r + \ell(\ell+1) R^2)\,dr > \ell(\ell+1) \int_0^T R^2 \sin^2 r\,dr$ for every $\ell \ge 1$, so every Neumann eigenvalue in sector $\ell \ge 1$ obeys $\lambda > \ell(\ell+1)$, i.e. $\nu > \sqrt{\ell(\ell+1) + 1} > \ell$.

## Ladder operators and exact closed-form modulus polynomial {#sec.modulus}

Define the Darboux ladder operators $A_\ell := \frac{d}{dr} - (\ell + 1)\cot r$ and $A_\ell^* := -\frac{d}{dr} - (\ell + 1)\cot r$. Direct calculation gives $A_\ell^* A_\ell = -\frac{d^2}{dr^2} + \frac{\ell(\ell+1)}{\sin^2 r} - (\ell+1)^2$ and $A_\ell A_\ell^* = -\frac{d^2}{dr^2} + \frac{(\ell+1)(\ell+2)}{\sin^2 r} - (\ell+1)^2$. Starting from the complex solution $z_0(r) := e^{i\nu r}$ of $(2.1)$ at $\ell = 0$, define recursively $z_{\ell+1}(r) := A_\ell z_\ell(r)$ for $\ell \ge 0$. Then $z_\ell(r) = u_\ell(r) + i v_\ell(r)$ solves $(2.1)$, where $v_\ell(r) = \mathrm{Im}\, z_\ell(r)$ is the unique regular solution at $r = 0$ (up to normalization), and $z_\ell$ obeys the three-term recurrence
$$z_{\ell+1}(r) + (2\ell + 1)\cot r \, z_\ell(r) + (\nu^2 - \ell^2) z_{\ell-1}(r) = 0 \qquad (\ell \ge 1), \tag{2.2}$$
with $z_0(r) = e^{i\nu r}$ and $z_1(r) = (i\nu - \cot r) e^{i\nu r}$. Because $v_\ell'(r) = v_{\ell+1}(r) + (\ell+1)\cot r \, v_\ell(r)$, the Neumann boundary condition $v_\ell'(T) - \cot T \, v_\ell(T) = 0$ is equivalent to
$$v_{\ell+1}(T) + \ell \cot T \, v_\ell(T) = 0. \tag{2.3}$$
In particular, at $\ell = 0$, $v_1(T) = 0$ reduces to $\nu \cos(\nu T) - \cot T \sin(\nu T) = 0$, i.e. $\tan(\nu T) = \nu \tan T$; at $\ell = 1$, $v_2(T) + \cot T \, v_1(T) = 0$ simplifies to
$$F_1(\nu, T) := \big(2\cos^2 T + (1 - \nu^2)\sin^2 T\big)\sin(\nu T) - 2\nu \sin T \cos T \cos(\nu T) = 0. \tag{2.4}$$

Now set $M_\ell(r) := |z_\ell(r)|^2 = u_\ell(r)^2 + v_\ell(r)^2$ and $N_\ell(r) := |z_\ell'(r) - \cot r \, z_\ell(r)|^2$. The Wronskian satisfies $W(u_0, v_0) = \nu$ and $W(u_\ell, v_\ell) = C_{\nu,\ell} := \nu \prod_{j=1}^\ell (\nu^2 - j^2) > 0$ for every $\nu > \ell$.

```{=latex}
\begin{lemma}[Exact modulus polynomial and convexity]\label{lem:modulus}
```
For every integer $\ell \ge 0$ and every $\nu > \ell$, the squared modulus $M_\ell(r)$ has the exact closed-form expansion
$$M_\ell(r) = \sum_{k=0}^\ell \frac{(2k)!(\ell+k)!}{2^{2k}(k!)^2(\ell-k)!} \left[\prod_{j=k+1}^\ell (\nu^2 - j^2)\right] \frac{1}{\sin^{2k} r} =: \sum_{k=0}^\ell a_{\ell, k}(\nu) \sin^{-2k} r, \tag{2.5}$$
with every coefficient $a_{\ell, k}(\nu) > 0$. Consequently, the amplitude $\rho_\ell(r) := \sqrt{M_\ell(r)}$ is smooth, symmetric about $r = \pi/2$ ($\rho_\ell(\pi - r) = \rho_\ell(r)$), and convex on $(0, \pi)$: $\rho_\ell''(r) \ge 0$ for all $r \in (0, \pi)$.
```{=latex}
\end{lemma}
```

<!-- statement
id: L1
label: PROVED
-->

*Proof of Lemma \ref{lem:modulus}.* Since $z_\ell$ solves $z'' + Q_\ell(r) z = 0$ with $Q_\ell(r) = \nu^2 - \ell(\ell+1)\sin^{-2} r$, the squared modulus $M = |z|^2$ satisfies Appell's third-order linear differential equation
$$M''' + 4 Q_\ell(r) M' + 2 Q_\ell'(r) M = 0.$$
Write $u = \sin^{-2} r$. Setting $M(r) = \sum_{k=0}^\ell a_k u^k$ and using $\frac{d}{dr}(u^k) = -2k\cot r \, u^k$ together with $\frac{d^2}{dr^2}(u^k) = 2k(2k+1) u^{k+1} - 4k^2 u^k$ gives
$$(u^k)''' = -4k\cot r \big[(2k+1)(k+1) u^{k+1} - 2k^2 u^k\big].$$
Substituting $M = \sum_{k=0}^\ell a_k u^k$ into Appell's equation and extracting the coefficient of $-4\cot r \, u^k$ yields the two-term recurrence
$$2k(\nu^2 - k^2) a_k = (2k - 1)(\ell + k)(\ell - k + 1) a_{k-1} \qquad (1 \le k \le \ell).$$
Since $z_\ell(r) = P_\ell(\cot r; \nu) e^{i\nu r}$ with $P_\ell$ of degree $\ell$ in $\cot r$ and $M_\ell(r)$ is a polynomial of degree $\ell$ in $u = 1 + \cot^2 r$ whose constant term at $\ell = 0$ is $1$ and whose leading term as $r \to 0^+$ is $((2\ell-1)!!)^2 u^\ell$ (by induction on $(2.2)$), the unique polynomial solution of Appell's equation matching the leading coefficient $((2\ell-1)!!)^2 = \frac{(2\ell)!(2\ell)!}{2^{2\ell}(\ell!)^2}$ is $(2.5)$.

For $\nu > \ell$, every factor $\nu^2 - j^2$ ($1 \le j \le \ell$) is strictly positive, so $a_{\ell, k}(\nu) > 0$. Setting $g_k(r) := \sqrt{a_{\ell, k}(\nu)}\,\sin^{-k} r > 0$, direct differentiation gives $g_0''(r) = 0$ and, for $k \ge 1$,
$$g_k''(r) = \sqrt{a_{\ell, k}(\nu)}\,\big(k(k+1)\sin^{-k-2} r \cos^2 r + k\sin^{-k} r\big) > 0 \qquad \forall r \in (0, \pi).$$
By Cauchy-Schwarz, for $\rho_\ell = (\sum_{k=0}^\ell g_k^2)^{1/2}$,
$$\rho_\ell'' = \frac{(\sum g_k^2)(\sum (g_k')^2 + \sum g_k g_k'') - (\sum g_k g_k')^2}{(\sum g_k^2)^{3/2}} \ge \frac{\sum g_k g_k''}{\rho_\ell} \ge 0$$
everywhere on $(0, \pi)$. Symmetry $\rho_\ell(\pi - r) = \rho_\ell(r)$ is immediate from $\sin(\pi - r) = \sin r$. $\square$

## The universal phase-derivative sandwich {#sec.sandwich}

Write $z_\ell(r) = \rho_\ell(r) e^{i\vartheta_\ell(r)}$ with continuous phase $\vartheta_\ell(r)$ normalized by $\vartheta_\ell(0^+) = 0$ (so $v_\ell(r) = \rho_\ell(r)\sin\vartheta_\ell(r)$ vanishes at $r = 0$, and $\vartheta_\ell'(r) = C_{\nu,\ell}/M_\ell(r) > 0$). By symmetry of $M_\ell$ about $r = \pi/2$ and the full-sphere count $\vartheta_\ell(\pi^-) = \pi(\nu - \ell)$, we have the exact identity
$$\vartheta_\ell\!\left(\frac{\pi}{2}\right) = \frac{\pi}{2}(\nu - \ell), \qquad \vartheta_\ell(T) + \vartheta_\ell(\pi - T) = \pi(\nu - \ell) \qquad \forall T \in (0, \pi). \tag{2.6}$$
Differentiating $z_\ell(r) = \rho_\ell(r) e^{i\vartheta_\ell(r)}$ gives
$$z_\ell'(r) - \cot r \, z_\ell(r) = \big((\rho_\ell' - \cot r\,\rho_\ell) + i \rho_\ell \vartheta_\ell'\big) e^{i\vartheta_\ell(r)},$$
so defining the Neumann phase shift $\delta_\ell(r; \nu) \in (-\pi/2, \pi/2)$ by
$$\tan \delta_\ell(r; \nu) := \frac{\rho_\ell'(r)/\rho_\ell(r) - \cot r}{\vartheta_\ell'(r)} = \frac{M_\ell'(r) - 2\cot r \, M_\ell(r)}{2 C_{\nu,\ell}} \tag{2.7}$$
and the Neumann phase $\psi_\ell(r) := \vartheta_\ell(r) - \delta_\ell(r; \nu)$, we have $v_\ell'(r) - \cot r \, v_\ell(r) = \sqrt{N_\ell(r)} \cos \psi_\ell(r)$ with
$$N_\ell(r) = \big(\rho_\ell'(r) - \cot r \, \rho_\ell(r)\big)^2 + \frac{C_{\nu,\ell}^2}{M_\ell(r)}. \tag{2.8}$$
At $r = \pi/2$, $M_\ell'(\pi/2) = 0$ and $\cot(\pi/2) = 0$, so $\delta_\ell(\pi/2; \nu) = 0$ and $\psi_\ell(\pi/2) = \vartheta_\ell(\pi/2) = \frac{\pi}{2}(\nu - \ell)$. Furthermore, differentiating $\tilde{z}_\ell = z_\ell' - \cot r \, z_\ell$ using $(2.1)$ gives $\tilde{z}_\ell' = -\cot r \, \tilde{z}_\ell - (\lambda - \ell(\ell+1)\sin^{-2} r) z_\ell$, whence the exact derivative of $\psi_\ell$ is
$$\psi_\ell'(r) = \frac{\big(\lambda - \ell(\ell+1)\sin^{-2} r\big) C_{\nu,\ell}}{N_\ell(r)}. \tag{2.9}$$

```{=latex}
\begin{lemma}[Universal phase-derivative sandwich on $S^3$]\label{lem:sandwich}
```
For every $\ell \ge 0$, every $\nu > \ell$ (with $\lambda = \nu^2 - 1$), and every $r \in (0, \pi)$,
$$\vartheta_\ell'(r) \ge \sqrt{\left(\nu^2 - \frac{\ell(\ell+1)}{\sin^2 r}\right)_+} \tag{2.10}$$
and, whenever $\lambda > \ell(\ell+1)/\sin^2 r$,
$$\psi_\ell'(r) \le \frac{\lambda - \ell(\ell+1)/\sin^2 r}{\sqrt{\nu^2 - \ell(\ell+1)/\sin^2 r}} < \sqrt{\lambda - \frac{\ell(\ell+1)}{\sin^2 r}}, \tag{2.11}$$
while $\psi_\ell'(r) \le 0$ whenever $\lambda \le \ell(\ell+1)/\sin^2 r$. Moreover, for $T \in (\pi/2, \pi)$, the boundary phase shift satisfies $0 < \delta_\ell(T; \nu) < \pi/2$ for every $1 \le \ell < \nu$, and whenever $\ell + 1 < \nu \sin T$,
$$\tan \delta_\ell(T; \nu) < \frac{|\cos T| \, \nu^2 \sin^2 T}{\big(\nu^2 \sin^2 T - (\ell + 1)^2\big)^{3/2}}. \tag{2.12}$$
```{=latex}
\end{lemma}
```

<!-- statement
id: L2
label: PROVED
-->

*Proof of Lemma \ref{lem:sandwich}.* Substituting $z_\ell = \rho_\ell e^{i\vartheta_\ell}$ into $(2.1)$ yields the Ermakov-Pinney identity $\vartheta_\ell'(r)^2 = \nu^2 - \ell(\ell+1)\sin^{-2} r + \rho_\ell''(r)/\rho_\ell(r)$. By Lemma \ref{lem:modulus}, $\rho_\ell''(r) \ge 0$, giving $(2.10)$ immediately. Next, $(2.8)$ implies $N_\ell(r) \ge C_{\nu,\ell}^2 / M_\ell(r) = C_{\nu,\ell} \vartheta_\ell'(r)$. Substituting this and $(2.10)$ into $(2.9)$ yields $(2.11)$ directly when $\lambda > \ell(\ell+1)/\sin^2 r$, while $(2.9)$ gives $\psi_\ell'(r) \le 0$ when $\lambda \le \ell(\ell+1)/\sin^2 r$.

For $T \in (\pi/2, \pi)$ and any $1 \le \ell < \nu$, every term $a_{\ell, k}(\nu)\sin^{-2k} r$ in $(2.5)$ has $a_{\ell, k}(\nu) > 0$ and derivative $-2k\cot r\,a_{\ell, k}(\nu)\sin^{-2k} r \ge 0$ at $r = T$ (strictly positive for $k \ge 1$), while $-\cot T = |\cot T| > 0$ and $C_{\nu, \ell} > 0$. By $(2.7)$, $\tan\delta_\ell(T; \nu) > 0$, whence $0 < \delta_\ell(T; \nu) < \pi/2$. Now assume $\ell + 1 < \nu \sin T$ and write $t_k := a_{\ell, k}(\nu) \sin^{-2k} T > 0$. From the recurrence in Lemma \ref{lem:modulus}, for every $1 \le k \le \ell$,
$$\frac{t_k}{t_{k-1}} = \frac{2k - 1}{2k} \cdot \frac{(\ell+k)(\ell-k+1)}{(\nu^2 - k^2)\sin^2 T}.$$
Since $(\ell+k)(\ell-k+1) = (\ell+1)^2 - k^2 - (\ell+1-k) < (\ell+1)^2 - k^2$ and $(A - k^2)/(B - k^2) < A/B$ for $0 < k^2 < A < B$, we obtain $t_k / t_{k-1} < \gamma := (\ell+1)^2/(\nu^2 \sin^2 T) < 1$ for every $1 \le k \le \ell$. Consequently the weights $p_k := t_k / \sum_{j=0}^\ell t_j$ are stochastically dominated by the geometric distribution $(1 - \gamma)\gamma^k$, so
$$\frac{\rho_\ell'(T)}{\rho_\ell(T)} = \frac{M_\ell'(T)}{2 M_\ell(T)} = |\cot T| \sum_{k=1}^\ell k p_k < |\cot T|\,\frac{\gamma}{1 - \gamma}.$$
Adding $|\cot T|$ gives $\rho_\ell'(T)/\rho_\ell(T) + |\cot T| < |\cot T|/(1 - \gamma) = |\cot T|\nu^2 \sin^2 T / (\nu^2 \sin^2 T - (\ell+1)^2)$. Dividing by $\vartheta_\ell'(T) \ge \sqrt{\nu^2 - \ell(\ell+1)\sin^{-2} T} > \sqrt{\nu^2 \sin^2 T - (\ell+1)^2}/\sin T$ yields $(2.12)$. $\square$

## Semiclassical phase integral and pointwise counting lower bounds {#sec.pointwise}

For $\alpha > 0$, $a \ge 0$, and $T \in (0, \pi)$, define the phase integral
$$\Phi(\alpha, a; T) := \frac{1}{\pi} \int_{\substack{r \in (0, T) \\ \sin r > a/\alpha}} \sqrt{\alpha^2 - \frac{a^2}{\sin^2 r}}\,dr. \tag{2.13}$$
Differentiating with respect to $a$ and substituting $t = \cot r$ yields the closed-form derivative
$$\frac{\partial \Phi}{\partial a}(\alpha, a; T) = -\frac{1}{2} + \frac{1}{\pi}\arcsin\!\left(\frac{a \cot T}{\sqrt{\alpha^2 - a^2}}\right) \qquad (0 < a < \alpha \sin T), \tag{2.14}$$
and $\frac{\partial \Phi}{\partial a} = -1$ for $a \in (\alpha \sin T, \alpha)$ when $T > \pi/2$. Differentiating once more gives
$$\frac{\partial^2 \Phi}{\partial a^2}(\alpha, a; T) = \frac{\alpha^2 \cos T}{\pi(\alpha^2 - a^2)\sqrt{\alpha^2 \sin^2 T - a^2}} \qquad (0 < a < \alpha \sin T). \tag{2.15}$$
Thus $a \mapsto \Phi(\alpha, a; T)$ is strictly convex on $[0, \alpha \sin T]$ for $T < \pi/2$, linear $\frac{\alpha - a}{2}$ for $T = \pi/2$, and globally $C^1$ and concave on $[0, \alpha]$ for $T > \pi/2$. Integrating $(2.14)$ gives the elementary closed form
$$\Phi(\alpha, a; T) = \frac{\alpha}{\pi}\arccos\!\left(\frac{\cos T}{\sqrt{1 - a^2/\alpha^2}}\right) - \frac{a}{\pi}\arccos\!\left(\frac{a \cot T}{\sqrt{\alpha^2 - a^2}}\right) \qquad (0 < a < \alpha \sin T), \tag{2.16}$$
with $\Phi(\alpha, 0; T) = \alpha T/\pi$, $\Phi(\alpha, a; T) = \alpha - a$ for $T > \pi/2$ and $a \in [\alpha\sin T, \alpha]$, and $\Phi = 0$ otherwise. By Fubini's theorem,
$$\int_0^\alpha 2a\,\Phi(\alpha, a; T)\,da = \frac{2T - \sin 2T}{6\pi}\,\alpha^3, \qquad \int_0^\alpha \Phi(\alpha, a; T)\,da = \frac{1 - \cos T}{4}\,\alpha^2. \tag{2.17}$$

```{=latex}
\begin{corollary}[Pointwise Neumann counting bounds on $S^3$]\label{cor:pointwise}
```
Let $n_N(\ell, T, \lambda)$ be the number of Neumann eigenvalues $\le \lambda = \nu^2 - 1$ of $B_T \subset S^3$ in angular momentum sector $\ell \ge 0$, and write $b_\ell := \sqrt{\ell(\ell+1)}$.

1. **Sub-hemispherical caps ($T \in (0, \pi/2]$):** For $\ell = 0$, $n_N(0, T, \lambda) \ge \max\big(1, \lfloor \frac{\nu T}{\pi} + \frac{1}{2} \rfloor\big)$. For every $\ell \ge 1$ with $\ell(\ell+1) \le \lambda$,
   $$n_N(\ell, T, \lambda) \ge \left\lfloor \Phi(\sqrt{\lambda}, b_\ell; T) + \frac{1}{2} + \frac{b_\ell - \ell}{2} + \frac{\nu - \sqrt{\lambda}}{2} \right\rfloor_+. \tag{2.18}$$
2. **Hemisphere dominance ($T \in (\pi/2, \pi)$):** For every $\ell \ge 0$ and every $\lambda \ge 0$,
   $$n_N(\ell, T, \lambda) \ge n_N\!\left(\ell, \frac{\pi}{2}, \lambda\right) = \left\lfloor \frac{\nu - \ell + 1}{2} \right\rfloor_+. \tag{2.19}$$
3. **Super-hemispherical trapped modes ($T \in (\pi/2, \pi)$):** Whenever $\ell \ge 1$ and $b_\ell \ge \sqrt{\lambda}\sin T$,
   $$n_N(\ell, T, \lambda) \ge \lfloor \nu - \ell \rfloor_+. \tag{2.20}$$
4. **Super-hemispherical untrapped modes ($T \in (\pi/2, \pi)$):** For $\ell = 0$, $n_N(0, T, \lambda) \ge \max(1, \lfloor \nu T/\pi \rfloor)$. For every $1 \le \ell < \nu$, $n_N(\ell, T, \lambda) \ge \lfloor \Phi(\nu, b_\ell; T) + \frac{b_\ell - \ell}{2} \rfloor_+$, and whenever $\ell + 1 < \nu \sin T$,
   $$n_N(\ell, T, \lambda) \ge \left\lfloor \Phi(\nu, b_\ell; T) + \frac{1}{2} + \frac{b_\ell - \ell}{2} - \frac{1}{\pi}\arctan\!\left(\frac{|\cos T|\,\nu^2 \sin^2 T}{(\nu^2 \sin^2 T - (\ell+1)^2)^{3/2}}\right) \right\rfloor_+. \tag{2.21}$$
```{=latex}
\end{corollary}
```

<!-- statement
id: C1
label: PROVED
-->

*Proof of Corollary \ref{cor:pointwise}.* For $\ell = 0$, the equation $\tan(\nu T) = \nu \tan T$ has $\nu = 1$ ($\lambda = 0$) as a solution, and its $k$-th positive root $\nu_{0, k}^N$ ($k \ge 1$) lies in $(k\pi/T, (k + \frac{1}{2})\pi/T)$ for $T \le \pi/2$ and in $((k + \frac{1}{2})\pi/T, (k+1)\pi/T)$ for $T > \pi/2$, yielding the $\ell = 0$ bounds.

For $\ell \ge 1$, the $k$-th Neumann eigenvalue $\nu_{\ell, k}^N$ occurs precisely when $\psi_\ell(T) = (k - \frac{1}{2})\pi$, so $n_N(\ell, T, \lambda) \ge \lfloor \psi_\ell(T)/\pi + \frac{1}{2} \rfloor_+$.
In (1), since $\ell(\ell+1) \le \lambda$ means $b_\ell \le \sqrt{\lambda}$ (and hence $\nu > \sqrt{\lambda} \ge b_\ell > \ell$), integrating $(2.11)$ from $T$ to $\pi/2$ gives
$$\frac{\psi_\ell(\pi/2) - \psi_\ell(T)}{\pi} \le \Phi(\sqrt{\lambda}, b_\ell; \pi/2) - \Phi(\sqrt{\lambda}, b_\ell; T) = \frac{\sqrt{\lambda} - b_\ell}{2} - \Phi(\sqrt{\lambda}, b_\ell; T).$$
Since $\psi_\ell(\pi/2)/\pi = (\nu - \ell)/2$, rearranging yields $\psi_\ell(T)/\pi \ge \Phi(\sqrt{\lambda}, b_\ell; T) + \frac{b_\ell - \ell}{2} + \frac{\nu - \sqrt{\lambda}}{2}$, proving $(2.18)$.

In (3), let $k \ge 1$ satisfy $\ell + k \le \nu$ and set $K := \ell + k - 1$ (so $\lambda_K = K(K+2) = (\ell+k)^2 - 1 \le \lambda$). Then $b_\ell \ge \sqrt{\lambda}\sin T \ge \sqrt{\lambda_K}\sin T$, so on $(T, \pi)$ the potential exceeds $\lambda_K$: $\ell(\ell+1)\sin^{-2} r > \lambda_K$. The full-sphere eigenfunction $R_\ell(r; \lambda_K)$ (which has $K - \ell = k - 1$ zeros in $(0, \pi)$ and vanishes at $r = \pi$) can have no zero in $[T, \pi)$ by integration by parts against $R_\ell$, so all $k - 1$ zeros lie in $(0, T)$ (giving $n_D(\ell, T, \lambda_K) = k - 1$). Integrating $-(R_\ell' \sin^2 r)' = (\lambda_K - \ell(\ell+1)\sin^{-2} r) R_\ell \sin^2 r$ over $(T, \pi)$ shows $-R_\ell'(T)\sin^2 T$ has the same sign as $R_\ell(T)$, hence $R_\ell'(T)/R_\ell(T) < 0$. By Sturm interlacing between Dirichlet and Neumann eigenvalues ($n_N = n_D + \mathbf{1}_{R_\ell'(T)/R_\ell(T) \le 0}$), we obtain $n_N(\ell, T, \lambda_K) = k$, so $\nu_{\ell, k}^N < \ell + k \le \nu$, proving $(2.20)$.

In (2), for $\ell = 0$ Hadamard variation (with radial eigenfunction normalized by $\int_0^T R_0(r)^2 \sin^2 r\,dr = 1$) gives $d\mu_{0,k}^N/dT = -\mu_{0,k}^N \sin^2 T\,R_0(T)^2 < 0$ on $(0, \pi)$, so $n_N(0, T, \lambda) \ge n_N(0, \pi/2, \lambda)$. For $\ell \ge 1$, if $b_\ell \le \sqrt{\lambda}\sin T$, then $\lambda - \ell(\ell+1)\sin^{-2} r \ge 0$ on $[\pi/2, T]$, so $\psi_\ell'(r) \ge 0$ on $[\pi/2, T]$ by $(2.9)$ and hence $\psi_\ell(T) \ge \psi_\ell(\pi/2)$; if $b_\ell > \sqrt{\lambda}\sin T$, then $(2.20)$ gives $n_N(\ell, T, \lambda) \ge \lfloor \nu - \ell \rfloor_+ \ge \lfloor (\nu - \ell + 1)/2 \rfloor_+$ (since $\lfloor x \rfloor \ge \lfloor (x+1)/2 \rfloor$ for all $x \ge 1$ and $n_N(\ell, \pi/2, \lambda) = 0$ when $\nu < \ell + 1$).

In (4), for $\ell < \nu < b_\ell$ we have $\Phi(\nu, b_\ell; T) = 0$ and $0 < \frac{b_\ell - \ell}{2} < \frac{1}{4}$, so the general bound reduces to $\lfloor (b_\ell - \ell)/2 \rfloor_+ = 0$, which is trivial. For $\nu \ge b_\ell$, integrating $(2.10)$ from $\pi/2$ to $T$ (using $\Phi(\nu, b_\ell; \pi/2) = (\nu - b_\ell)/2$) gives $\vartheta_\ell(T)/\pi \ge \Phi(\nu, b_\ell; T) + \frac{b_\ell - \ell}{2}$. Subtracting $\delta_\ell(T; \nu)/\pi < \frac{1}{2}$ gives the general bound for all $1 \le \ell < \nu$, and bounding $\delta_\ell(T; \nu)/\pi$ via $(2.12)$ yields $(2.21)$ when $\ell + 1 < \nu \sin T$ (which automatically implies $\nu > \ell + 1 > b_\ell$). $\square$

# Proof of Theorem 1: Sub-Hemispherical Caps ($T \in (0, \pi/2]$) {#sec.regime1}

Fix $T \in (0, \pi/2]$ and write $r_\lambda := \sqrt{\lambda}$, $X := r_\lambda \sin T$, $s := \sin T$, $c := \cos T \ge 0$. At $T = \pi/2$, $N_N(B_{\pi/2}; \lambda) \ge W_3(\pi/2; \lambda)$ holds directly [FMS25]; we treat $T \in (0, \pi/2]$ uniformly in three complementary ranges of $X$.

## Low-energy range $W_3(T; \lambda) \le 9$ via explicit trial functions {#sec.regime1-low}

For $k \in \{1, 2\}$, test the Rayleigh quotient in angular momentum sector $\ell = k$ with the explicit radial function $u_k(r, \omega) = \sin^k r \, Y_k(\omega)$. Writing $I_m(T) := \int_0^T \sin^m r\,dr$, integrating over $B_T$ gives
$$\mu_k^{\mathrm{rad}}(B_T) \le R[u_k](T) = k(2k+1)\,\frac{I_{2k}(T)}{I_{2k+2}(T)} - k^2, \qquad W_3(T; \lambda) = \frac{2}{3\pi}\,I_2(T)\,\lambda^{3/2}.$$
We prove $W_3(T; R[u_1](T)) < 1$ and $W_3(T; R[u_2](T)) < 4$ for every $T \in (0, \pi/2]$ in two complementary intervals:

- *Small caps $T \in (0, 0.20]$ (purely analytic).* On $(0, 0.20]$, $r(1 - r^2/6) \le \sin r \le r$, and Bernoulli's inequality gives $(1 - r^2/6)^{2k} \ge 1 - \frac{k}{3} r^2$. Integrating over $[0, T]$ yields $I_2(T) \le T^3/3$, $I_4(T) \le T^5/5$,
  $$I_4(T) \ge \frac{T^5}{5}\left(1 - \frac{10}{21} T^2\right) \ge 0.98095\,\frac{T^5}{5}, \qquad I_6(T) \ge \frac{T^7}{7}\left(1 - \frac{7}{9} T^2\right) \ge 0.96888\,\frac{T^7}{7}.$$
  Hence $R[u_1](T) < 3 I_2(T)/I_4(T) \le \frac{5}{0.98095\,T^2}$ and $R[u_2](T) < 10 I_4(T)/I_6(T) \le \frac{14}{0.96888\,T^2}$, which immediately gives
  $$W_3(T; R[u_1](T)) < \frac{2}{9\pi}\left(\frac{5}{0.98095}\right)^{3/2} < 0.814 < 1, \qquad W_3(T; R[u_2](T)) < \frac{2}{9\pi}\left(\frac{14}{0.96888}\right)^{3/2} < 3.886 < 4.$$
- *Moderate and near-hemispherical caps $T \in [0.20, \pi/2]$ (interval-certified).* Using the exact trigonometric formulas $I_2(T) = \frac{2T - \sin 2T}{4}$, $I_4(T) = \frac{12T - 8\sin 2T + \sin 4T}{32}$, and $I_6(T) = \frac{60T - 45\sin 2T + 9\sin 4T - \sin 6T}{192}$, together with strict monotonicity of each $I_{2k}(T)$ on each adaptive subinterval $[t_0, t_1]$ (bounding $R[u_1](T) \le 3 I_2(t_1)/I_4(t_0) - 1$ and $R[u_2](T) \le 10 I_4(t_1)/I_6(t_0) - 4$), `code/cert_s3_neumann_sub.txt` certifies rigorously that $W_3(T; R[u_1](T)) < 1$ and $W_3(T; R[u_2](T)) < 4$ for every $T \in [0.20, \pi/2]$.

Since $\ell = 0$ contributes $1$ eigenvalue at $\lambda = 0$, $\ell = 1$ contributes multiplicity $3$, and $\ell = 2$ contributes multiplicity $5$, any $\lambda$ with $W_3(T; \lambda) \le 9$ obeys:

- if $\lambda < \mu_1(B_T)$, then $W_3(T; \lambda) < W_3(T; \mu_1(B_T)) < 1 \le N_N(B_T; \lambda)$;
- if $\mu_1(B_T) \le \lambda < \mu_2^{\mathrm{rad}}(B_T)$, then $W_3(T; \lambda) < W_3(T; \mu_2^{\mathrm{rad}}(B_T)) < 4 \le N_N(B_T; \lambda)$;
- if $\lambda \ge \mu_2^{\mathrm{rad}}(B_T)$, then $N_N(B_T; \lambda) \ge 1 + 3 + 5 = 9 \ge W_3(T; \lambda)$.

Since $W_3(T; (X/\sin T)^2) = \frac{2T - \sin 2T}{6\pi\sin^3 T} X^3$ is strictly increasing in both $T \in (0, \pi/2]$ and $X$, we have $W_3(T; (X/\sin T)^2) \le W_3(1.30; (4.0/\sin 1.30)^2) < 8.43 < 9$ for $T \in (0, 1.30], X \le 4.0$, and $W_3(T; (X/\sin T)^2) \le W_3(\pi/2; 3.75^2) < 8.79 < 9$ for $T \in (0, \pi/2], X \le 3.75$. Thus the low-energy range covers $(0, 1.30] \times (0, 4.0]$ and $[1.30, \pi/2] \times (0, 3.75]$ completely.

## High-energy analytic proof for all $X \ge 150$ {#sec.regime1-high}

We now prove purely analytically that the phase lower bound $(2.18)$ implies $N_N(B_T; \lambda) \ge W_3(T; \lambda)$ for every $T \in (0, \pi/2]$ and every $X = r_\lambda \sin T \ge 150$.

Set $x_\ell := \ell + \frac{1}{2}$ for $\ell \ge 1$. Using $(2.14)$ and $\frac{1}{\pi}\arcsin u \le \frac{1}{2} u$ on $[0, 1]$, we compare $(2.18)$ with $x_\ell$:
$$\Phi(r_\lambda, b_\ell; T) + \frac{1}{2} + \frac{b_\ell - \ell}{2} = \Phi(r_\lambda, x_\ell; T) + \frac{3}{4} - \int_{b_\ell}^{x_\ell} \frac{1}{\pi}\arcsin\!\left(\frac{x \cot T}{\sqrt{\lambda - x^2}}\right) dx.$$
Since $x_\ell - b_\ell = \frac{1}{4(x_\ell + b_\ell)}$ satisfies $x_\ell(x_\ell - b_\ell) \le \frac{3/2}{4(3/2 + \sqrt{2})} < \frac{1}{7.77}$ for all $\ell \ge 1$, and $\sqrt{\lambda - x_\ell^2} \ge \sqrt{\lambda - X^2} = r_\lambda \cos T$ for $x_\ell \le X$, the subtracted integral is bounded uniformly by
$$(x_\ell - b_\ell)\,\frac{x_\ell \cot T}{2 r_\lambda \cos T} < \frac{1}{15.54\, r_\lambda \sin T} < \frac{1}{15 X}.$$
Define $\beta := \frac{3}{4} - \frac{1}{15 X} + \frac{\nu - r_\lambda}{2} \in (\frac{1}{2}, 1)$. Then $n_N(\ell, T, \lambda) \ge \lfloor \Phi(r_\lambda, x_\ell; T) + \beta \rfloor_+$ for all $\ell \ge 1$ with $x_\ell \le X$. At $\ell = 0$, the exact radial Neumann equation $\tan(\nu T) = \nu \tan T$ gives $\nu T + \arctan(\cot T/\nu) = (k + \frac{1}{2})\pi$ at the $k$-th positive root ($k \ge 1$). Since $\frac{d}{d\nu}[\nu T + \arctan(\cot T/\nu)] = T - \frac{\cot T}{\nu^2 + \cot^2 T} \ge T - \frac{\cot T}{1 + \cot^2 T} = T - \frac{1}{2}\sin 2T > 0$ for all $T \in (0, \pi/2]$ and $\nu \ge 1$, the exact count is
$$n_N(0, T, \lambda) = \max\!\left(1,\; \left\lfloor \frac{\nu T}{\pi} + \frac{1}{2} + \frac{1}{\pi}\arctan\!\left(\frac{\cot T}{\nu}\right) \right\rfloor\right).$$
Comparing against $\Phi(r_\lambda, \frac{1}{2}; T) + \beta = \frac{r_\lambda T}{\pi} + \frac{1}{2} + \frac{1}{\pi}\int_0^{1/2} \arcsin\!\left(\frac{x\cot T}{\sqrt{\lambda - x^2}}\right) dx - \frac{1}{15 X} + \frac{\nu - r_\lambda}{2}$ yields a universal inequality with zero exceptional penalty for every $T \in (0, \pi/2]$ and $X \ge 4$: setting $u := \frac{\cot T}{\nu} \le \frac{\cos T}{X} \le \frac{1}{4}$, we have $\arctan u \ge \frac{47}{48} u$ and $\frac{x\cot T}{\sqrt{\lambda - x^2}} \le \frac{1}{2\sqrt{16 - 1/4}} < 0.13$ on $[0, \frac{1}{2}]$, so $\int_0^{1/2}\arcsin\!\left(\frac{x\cot T}{\sqrt{\lambda - x^2}}\right) dx \le \frac{1.01}{8}\sqrt{\frac{17}{15.75}}\, u \le 0.132\,u$, whence the phase bracket is at least $\frac{47/48 - 0.132}{\pi}\frac{\cos T}{\nu\sin T} \ge 0.269\frac{\cos T}{\nu} \ge 0.2609\frac{\cos T}{r_\lambda}$ (since $r_\lambda \ge 4$, with equality $0 = 0$ at $T = \pi/2$). By concavity of $\cos T$ on $[0, \pi/2]$, $\frac{1}{2} - \frac{T}{\pi} \le \frac{1}{2}\cos T$, so $(\nu - r_\lambda)(\frac{1}{2} - \frac{T}{\pi}) \le \frac{\cos T}{4 r_\lambda}$ (again with equality at $T = \pi/2$), leaving
$$\frac{\nu T}{\pi} + \frac{1}{2} + \frac{1}{\pi}\arctan\!\left(\frac{\cot T}{\nu}\right) - \left(\Phi(r_\lambda, \tfrac{1}{2}; T) + \beta\right) \ge \frac{1}{15 X} + 0.0109\frac{\cos T}{r_\lambda} > 0,$$
with equality to $\frac{1}{15 X} > 0$ at the hemisphere $T = \pi/2$. Thus $n_N(0, T, \lambda) \ge \lfloor \Phi(r_\lambda, \frac{1}{2}; T) + \beta \rfloor$ universally with $\kappa_0 = 0$ for all $T \in (0, \pi/2]$ and $X \ge 4$.

Let $u(y) := \Phi(r_\lambda, \cdot; T)^{-1}(y)$ on $[0, Y]$ ($Y := r_\lambda T/\pi$) and $F(y) := u(y)^2$. Because $\sum_{\ell=0}^{K-1}(2\ell+1) = K^2$, interchanging the order of summation (layer-cake identity) yields
$$N_N(B_T; \lambda) \ge \sum_{m=1}^{M_1} \left\lfloor u(m - \beta) + \frac{1}{2} \right\rfloor^2 \ge \sum_{m=1}^{M_0} \big(F(m - \beta) - u(m - \beta)\big) + \frac{M_1}{4}, \tag{3.1}$$
where $M_0 := \lfloor Y + \beta \rfloor$, $M_1 := \lfloor \Phi(r_\lambda, \frac{1}{2}; T) + \beta \rfloor$, and we used $\lfloor u + \frac{1}{2} \rfloor^2 \ge (u - \frac{1}{2})^2 = u^2 - u + \frac{1}{4}$ for $u \ge \frac{1}{2}$ and $0 \ge u^2 - u$ for $u \in [0, \frac{1}{2}]$.

```{=latex}
\begin{lemma}[Universal curvature bound $F''(y) \ge 8$]\label{lem:Fpp}
```
For every $T \in (0, \pi/2]$ and every $y \in (0, Y)$, the inverse squared profile $F(y) = u(y)^2$ satisfies $F''(y) \ge 8$, while $u(y)$ is decreasing and convex.
```{=latex}
\end{lemma}
```

<!-- statement
id: L3
label: PROVED
-->

*Proof of Lemma \ref{lem:Fpp}.* By $(2.14)$ and $(2.15)$, on $(0, X)$ we have $-\frac{1}{2} \le \Phi'(x) < 0$ and $\Phi''(x) \ge 0$, so $u(y)$ is decreasing and convex. Differentiating $F(y) = u(y)^2$ twice via $d/dy = (\Phi'(u))^{-1} d/du$ gives
$$F''(y) = \frac{2}{(\Phi'(u))^2} - \frac{2 u \Phi''(u)}{(\Phi'(u))^3} \ge \frac{2}{(1/2)^2} + 0 = 8. \qquad \square$$

By Lemma \ref{lem:Fpp}, the second-order trapezoid identity $\frac{1}{2}(F(a)+F(a+1)) - \int_a^{a+1} F(y)\,dy = \frac{1}{2}\int_a^{a+1} (y-a)(a+1-y) F''(y)\,dy \ge \frac{2}{3}$ on each unit interval $[m-\beta, m+1-\beta]$ ($m = 1, \dots, M_0 - 1$), together with the same bound on $[0, 1-\beta]$, yields
$$\sum_{m=1}^{M_0} F(m - \beta) \ge W_3(T; \lambda) + \left(\beta - \frac{1}{2}\right) X^2 - \frac{\beta}{2}\big(X^2 - u(1-\beta)^2\big) + \frac{2}{3}(1-\beta)^3 + \frac{2}{3}(M_0 - 1),$$
using $\int_0^Y F(y)\,dy = \int_0^X 2x\,\Phi(r_\lambda, x; T)\,dx = W_3(T; \lambda)$ by $(2.17)$. Moreover, since $u(y)$ is convex, we have $u(m-\beta) \le \int_{m-\beta-1/2}^{m-\beta+1/2} u(y)\,dy$ for $m \ge 2$ and $(2-2\beta)u(1-\beta) \le \int_0^{2-2\beta} u(y)\,dy$, whence
$$\sum_{m=1}^{M_0} u(m-\beta) \le \frac{1 - c}{4}\,\lambda + \left(\beta - \frac{1}{2}\right)\big(u(1-\beta) + u(1-\beta) - u(\tfrac{3}{2}-\beta)\big),$$
using $\int_0^Y u(y)\,dy = \int_0^X \Phi(r_\lambda, x; T)\,dx = \frac{1-c}{4}\lambda$ by $(2.17)$. Notice the crucial cancellation of the $O(\lambda)$ terms:
$$\left(\beta - \frac{1}{2}\right) X^2 - \frac{1 - c}{4}\,\lambda = \frac{c}{4(1+c)}\,X^2 + \left(\beta - \frac{3}{4}\right) X^2 \ge \frac{c}{4(1+c)}\,X^2 + \left(\frac{s}{4} - \frac{1}{15}\right) X - \frac{1}{16 X},$$
using $\frac{\nu - r_\lambda}{2} = \frac{s}{2(\sqrt{X^2 + s^2} + X)} = \frac{s}{4X} - \frac{s^3}{4X(\sqrt{X^2 + s^2} + X)^2} \ge \frac{s}{4X} - \frac{1}{16 X^3}$ and $\beta \in [\frac{3}{4} - \frac{1}{15X}, \frac{3}{4} + \frac{11}{60X}] \subset [0.74955, 0.75123]$ for all $X \ge 150$. To remove all floor functions, note that $-\frac{\partial\Phi}{\partial x} \le \frac{1}{2}$ on $(0, X)$ implies $\Phi(r_\lambda, \frac{1}{2}; T) \ge Y - \frac{1}{4}$, so $M_0 \ge Y + \beta - 1$ and $M_1 \ge Y + \beta - \frac{5}{4}$. Dropping $\frac{2}{3}(1-\beta)^3 > 0$, we get
$$\frac{2}{3}(M_0 - 1) + \frac{1}{4} M_1 \ge \frac{11}{12} Y + \frac{11}{12}\beta - \frac{79}{48} \ge \frac{11}{12}\frac{T}{\pi s}\,X - 0.96$$
for all $X \ge 150$. For $y > 0$, setting $D(y) := X^2 - u(y)^2$ we have $u(1-\beta) \le X$, $u(1-\beta) - u(\frac{3}{2}-\beta) \le X - u(\frac{3}{2}-\beta) \le D(\frac{3}{2}-\beta)/X$, and the elementary upper bound
$$D(y) \le D_{\mathrm{ub}}(y) := \min\!\left((3\pi y)^{2/3} X^{4/3},\; \left(\frac{cX}{s} + \sqrt{\left(\frac{cX}{s}\right)^2 + 4 y X}\right)^{\!2}\right)$$
(combining the Euclidean lower bound $\Phi \ge \frac{X}{3\pi}(1 - u^2/X^2)^{3/2}$ with $(2.14)$ integrated from $u$ to $X$: $y \ge \frac{X-u}{2} - \frac{c}{2s}\sqrt{X^2 - u^2}$). $$\begin{aligned}
N_N(B_T; \lambda) - W_3(T; \lambda) \ge{}& \frac{c}{4(1+c)} X^2 + \left(\beta - \frac{3}{4}\right) X^2 \\
& + \frac{2}{3}(M_{0,\mathrm{lb}} - 1) + \frac{1}{4} M_{1,\mathrm{lb}} - \frac{\beta}{2} D_{\mathrm{ub}}(1-\beta) \\
& - \left(\beta - \frac{1}{2}\right)\left(X + \min\!\left(X, \frac{D_{\mathrm{ub}}(\frac{3}{2}-\beta)}{X}\right)\right),
\end{aligned} \tag{3.2}$$
valid for every $T \in (0, \pi/2]$ and $X \ge 4$ satisfying $\beta \in (\frac{1}{2}, 1)$ and $M_{0,\mathrm{lb}} := Y + \beta - 1 \ge 1$, $M_{1,\mathrm{lb}} := Y + \beta - \frac{5}{4} \ge 0$ (which `cert_sub_analytic_box` checks explicitly via interval arithmetic on $X \ge 25$). Using $\frac{2}{3}(M_{0,\mathrm{lb}}-1) + \frac{1}{4} M_{1,\mathrm{lb}} \ge \frac{11}{12}\frac{T}{\pi s} X - 0.96$ and $(\beta - \frac{3}{4})X^2 \ge (\frac{s}{4} - \frac{1}{15})X - \frac{1}{16 X}$ yields the smooth envelope
$$\begin{aligned}
N_N(B_T; \lambda) - W_3(T; \lambda) \ge E_{\mathrm{I}}(T, X) :={}& \frac{c}{4(1+c)} X^2 + \left(\frac{s}{4} - \frac{1}{15} + \frac{11}{12}\frac{T}{\pi s}\right) X \\
& - \frac{\beta}{2} D_{\mathrm{ub}}(1-\beta) - 0.96 - \frac{1}{16 X} \\
& - \left(\beta - \frac{1}{2}\right)\left(X + \frac{D_{\mathrm{ub}}(\frac{3}{2}-\beta)}{X}\right).
\end{aligned}$$

We verify $E_{\mathrm{I}}(T, X) > 0$ for all $T \in (0, \pi/2]$ and all $X \ge 150$ directly from the smooth envelope in three elementary ranges of $c = \cos T$:

1. *Near-hemispherical range $0 \le c \le 0.10$ ($s \ge \sqrt{0.99} > 0.99498$).* Use the second branch of $D_{\mathrm{ub}}(y)$ with $a := cX/s$: since $\sqrt{a^2 + 4yX} \le a + 2\sqrt{yX}$, we have $D_{\mathrm{ub}}(y) \le 4yX + 4a^2 + 4a\sqrt{yX}$. For every real $\beta$, $2\beta(1-\beta) + (\beta - \frac{1}{2}) = \frac{5}{8} - 2(\beta - \frac{3}{4})^2 \le \frac{5}{8}$, and on $(0, \pi/2]$ we have $\frac{T}{\pi s} \ge \frac{1}{2} - \frac{c}{\pi}$ (the function $q(T) = T - \frac{\pi}{2}\sin T + \frac{1}{2}\sin 2T$ vanishes at $0$ and $\pi/2$, and $q'(T) = \cos T(2\cos T - \frac{\pi}{2})$ changes sign once from positive to negative). Also $s \ge 1 - 0.51 c^2$ on $c \in [0, 0.10]$, $y_1 = 1 - \beta \le 0.25045$, $y_2 = \frac{3}{2} - \beta \le 0.75045$, and $4(\beta - \frac{1}{2}) y_2 \le 0.7542$. Collecting the $c = 0$ terms and the $c$-proportional terms gives
   $$E_{\mathrm{I}}(T, X) \ge \left(\frac{1}{60} X - 1.72\right) + c\Big(0.0755 X^2 - 0.756 X^{3/2} - 0.41 X - 0.88 X^{1/2}\Big),$$
   where $\frac{1}{4(1+0.10)} - \frac{2(0.75123)(0.10)}{0.99} > 0.0755$. At $X = 150$, $\frac{X}{60} - 1.72 = +0.78 > 0$ and the bracket multiplying $c$ exceeds $+237 > 0$, and both expressions have strictly positive $X$-derivatives for every $X \ge 150$.
2. *Mid range $0.10 \le c \le 0.50$ ($s \ge \sqrt{3}/2 > 0.866$).* Use the first branch of $D_{\mathrm{ub}}(y)$ together with $\frac{T}{\pi s} \ge \frac{1}{\pi}$ and $\frac{c}{4(1+c)} \ge \frac{0.10}{4.4} = \frac{1}{44}$:
   $$E_{\mathrm{I}}(T, X) \ge \frac{1}{44} X^2 + 0.190 X - 0.666 X^{4/3} - 0.926 X^{1/3} - 0.961 =: g_{1\mathrm{b}}(X).$$
   At $X = 150$, $g_{1\mathrm{b}}(150) > +3.1 > 0$ and $g_{1\mathrm{b}}'(150) > +2.2 > 0$, while $g_{1\mathrm{b}}''(X) = \frac{1}{22} - \frac{4}{9}(0.666) X^{-2/3} + \frac{2}{9}(0.926) X^{-5/3} > 0.034 > 0$ for all $X \ge 150$.
3. *Small-cap range $0.50 \le c \le 1$ ($s \ge 0$, $\frac{c}{4(1+c)} \ge \frac{1}{12}$).* Using the first branch of $D_{\mathrm{ub}}(y)$ and $\frac{T}{\pi s} \ge \frac{1}{\pi}$ gives
   $$E_{\mathrm{I}}(T, X) \ge \frac{1}{12} X^2 - 0.027 X - 0.666 X^{4/3} - 0.926 X^{1/3} - 0.961 =: g_{1\mathrm{c}}(X).$$
   At $X = 150$, $g_{1\mathrm{c}}(150) > +1334 > 0$ and $g_{1\mathrm{c}}'(150) > +20 > 0$, with $g_{1\mathrm{c}}''(X) > 0.15 > 0$ for all $X \ge 150$.

Thus $N_N(B_T; \lambda) > W_3(T; \lambda)$ for every $T \in (0, \pi/2]$ and every $X \ge 150$.

## Finite box certification for Regime I {#sec.regime1-box}

The remaining compact region outside the low-energy range $W_3 \le 9$ (which covers $(0, 1.30] \times (0, 4]$ and $[1.30, \pi/2] \times (0, 3.75]$) and below $X = 150$ is certified rigorously in `code/cert_s3_neumann_sub.txt`, alongside the trial-function inequalities $W_3(T; R[u_1](T)) \le 0.898294 < 1$ and $W_3(T; R[u_2](T)) \le 3.999948 < 4$ on $[0.20, \pi/2]$ (`265` adaptive tiles): for $T \in (0, 0.1]$ and $X \in [4, 150]$ we use the $T$-monotone Euclidean lower bound $\Phi(r_\lambda, b_\ell; T) \ge \frac{1}{\pi}(\sqrt{X^2 - b_\ell^2} - b_\ell \arccos(b_\ell/X))$ against $W_3(0.1; (X/\sin 0.1)^2)$ (`143` optimal marching steps, minimum right-endpoint step margin $+0.000000$); for $T \in [0.1, \pi/2]$ with $X \in [4, 150]$ and $T \in [1.30, \pi/2]$ with $X \in [3.75, 4]$ we certify $(2.18)$ directly via optimal stepping combined with the closed-form Lemma \ref{lem:Fpp} shortcut (`26,894` marching steps + `58` analytic boxes, minimum right-endpoint step margin $+0.000000$). This completes the proof of Theorem \ref{thm:s3} on $(0, \pi/2]$.

# Proof of Theorem 1: Super-Hemispherical Caps and Failure Beyond $T_N^*(3)$ {#sec.regime2}

Fix $T \in (\pi/2, T_N^*(3)]$ and write $\delta := T - \pi/2 \in (0, 0.29964]$, $s := \sin T = \cos\delta$, $c := |\cos T| = \sin\delta \le 0.29518$, $S := \nu s$, and $A_\nu := \nu \delta / \pi$. Write $\nu = K + \theta$ with $K := \lfloor \nu \rfloor$ and $\theta \in [0, 1)$.

## Clean-split two-parity layer-cake proof for $\nu \ge 300$ {#sec.regime2-high}

For $T > \pi/2$, the crude rounding bound $\lfloor u + \frac{1}{2} \rfloor \ge u - \frac{1}{2}$ used in Section \ref{sec.regime1} fails because $\frac{\cos T(1-\cos T)}{4} < 0$. We bypass this obstruction completely without exponential sums by measuring the excess above the hemisphere spectrum $N_N(B_{\pi/2}; \lambda) = \frac{K(K+1)(K+2)}{6}$ and splitting by parity of $K - \ell$.

Set $\Psi(\nu, x; T) := \Phi(\nu, x; T) - \frac{\nu - x}{2} \ge 0$. For $T > \pi/2$, $(2.14)$ gives $-\frac{\partial \Phi}{\partial x} > \frac{1}{2}$, so $\Phi(\nu, b_\ell; T) + \frac{1}{2} + \frac{b_\ell - \ell}{2} > \Phi(\nu, x_\ell; T) + \frac{3}{4}$ with **zero loss** when passing from $b_\ell$ to $x_\ell = \ell + \frac{1}{2}$. For each $\ell \in \{1, \dots, K\}$, Corollary \ref{cor:pointwise}(2)-(4) implies
$$n_N(\ell, T, \lambda) - n_N(\ell, \tfrac{\pi}{2}, \lambda) \ge \begin{cases} \lfloor (K - \ell)/2 \rfloor & \text{if } b_\ell \ge \sqrt{\lambda}\, s, \\ \max\!\big(0,\; \lfloor \frac{1 + \theta - \sigma_\ell}{2} + \Psi(\nu, x_\ell; T) - \delta_{\mathrm{ub}}(\ell) \rfloor\big) & \text{if } \ell + 1 < S, \\ \max\!\big(0,\; \lfloor \frac{1 + \theta - \sigma_\ell}{2} + \Psi(\nu, x_\ell; T) - \frac{1}{2} \rfloor\big) & \text{otherwise}, \end{cases} \tag{4.1}$$
where $\sigma_\ell = 0$ if $K - \ell$ is even, $\sigma_\ell = 1$ if $K - \ell$ is odd, and $\delta_{\mathrm{ub}}(\ell) := \frac{1}{\pi}\arctan\!\big(c S^2/(S^2 - (\ell+1)^2)^{3/2}\big)$. At $\ell = 0$, $n_N(0, T, \lambda) - n_N(0, \pi/2, \lambda) \ge \lfloor \frac{\theta - \sigma_0}{2} + A_\nu \rfloor_+$, which differs from the $\ell \ge 1$ formula by at most $1$ (multiplicity $1$).

Recall the exact hemisphere expansion (valid for all $\nu \ge 2$, $\theta \in [0, 1)$, using $(\nu^2 - 1)^{3/2}/6 \le \nu^3/6 - \nu/4 + 0.12$):
$$N_N(B_{\pi/2}; \lambda) - W_3(\pi/2; \lambda) \ge \frac{1 - \theta}{2}\,\nu^2 + \frac{\nu}{12} - 0.12. \tag{4.2}$$
We first record two exact structural lemmas for the inverse squared profile $G(t) := U(t)^2$, where $x = U(t)$ inverts $t = \Psi(\nu, x; T)$ on $t \in [B_\nu, A_\nu]$ ($B_\nu := \frac{\nu}{2}(1 - s)$, $A_\nu := \frac{\nu\delta}{\pi}$), extended by $G(t) := S^2$ on $[0, B_\nu]$.

```{=latex}
\begin{lemma}[Strict concavity of $G(t)$]\label{lem:Gconc}
```
For every $T \in (\pi/2, \pi)$, $G(t)$ is strictly decreasing and strictly concave on $[B_\nu, A_\nu]$, with $|G'(t)|$ strictly increasing from $4 S$ at $t = B_\nu$ to $|G'(A_\nu)| = \frac{2\pi s \nu}{c}$ at $t = A_\nu$.
```{=latex}
\end{lemma}
```

<!-- statement
id: L4
label: PROVED
-->

*Proof of Lemma \ref{lem:Gconc}.* By $(2.14)$, $-\frac{\partial \Psi}{\partial x} = \frac{1}{\pi}\arcsin\!\left(\frac{x |\cot T|}{\sqrt{\nu^2 - x^2}}\right)$. Writing $f(x) := (-\partial \Psi/\partial x)/x = \frac{1}{\pi}\frac{\arcsin z}{z}\frac{|\cot T|}{\sqrt{\nu^2 - x^2}}$ with $z = x|\cot T|/\sqrt{\nu^2 - x^2}$, both $\arcsin(z)/z$ and $(\nu^2 - x^2)^{-1/2}$ are strictly increasing on $(0, S)$. Hence $f(x)$ is strictly increasing in $x$, so $|G'(t)| = 2/f(U(t))$ is strictly increasing in $t$, proving $G''(t) < 0$ and $|G'(A_\nu)| = 2/f(0^+) = 2\pi s \nu/c$. $\square$

```{=latex}
\begin{lemma}[Parabola dominance and exact few-layer Riemann excess]\label{lem:parabola}
```
For every $T = \frac{\pi}{2} + \delta \in (\frac{\pi}{2}, \pi)$ and every $\nu > 0$:

1. $G(t) \ge S^2\big(1 - t^2/A_\nu^2\big)$ for every $t \in [0, A_\nu]$, and
   $$\int_0^{A_\nu} G(t)\,dt \le \frac{2}{3} A_\nu S^2 + \frac{4\pi^2}{9} A_\nu^3.$$
2. For any $A > 0$ and $\theta \in [0, 1)$, setting $t_r := \frac{r - \theta}{2}$ ($r \ge 1$), the normalized parabolic Riemann excess $\mathcal{P}(A, \theta) := t_1 + \frac{1}{2}\sum_{r \ge 1,\; t_r < A}(1 - t_r^2/A^2) - \frac{2}{3} A$ satisfies
   $$\mathcal{P}(A, \theta) \ge \begin{cases} \dfrac{A}{3} & \text{if } 0 < A \le \dfrac{1}{2}, \\[6pt] \dfrac{1}{4} - \dfrac{1}{24 A} - \dfrac{\sqrt{3}}{108 A^2} & \text{if } A \ge \dfrac{1}{2}. \end{cases} \tag{4.3}$$
```{=latex}
\end{lemma}
```

<!-- statement
id: L5
label: PROVED
-->

*Proof of Lemma \ref{lem:parabola}.* For (1), setting $u = x/S \in [0, 1]$ and $w(u) := \arcsin\!\left(\frac{u\sin\delta}{\sqrt{1 - u^2\cos^2\delta}}\right) \in [0, \pi/2]$ gives $\cos w = \frac{\sqrt{1 - u^2}}{\sqrt{1 - u^2\cos^2\delta}}$, hence $\tan w = \frac{u\sin\delta}{\sqrt{1 - u^2}}$ and $w(u) = \arctan\!\left(\frac{u\sin\delta}{\sqrt{1 - u^2}}\right) \le \frac{u\sin\delta}{\sqrt{1 - u^2}}$. Therefore $\phi(u) := \Psi(\nu, uS; T)/A_\nu - \sqrt{1 - u^2}$ satisfies $\phi(0) = 0$ and
$$\phi'(u) = \frac{u}{\sqrt{1 - u^2}} - \frac{\cos\delta}{\delta}\,w(u) \ge \left(1 - \frac{\sin 2\delta}{2\delta}\right)\frac{u}{\sqrt{1 - u^2}} > 0 \qquad \forall u \in (0, 1),$$
so $\Psi(\nu, uS; T) \ge A_\nu\sqrt{1 - u^2}$, which is equivalent to $G(t) \ge S^2(1 - t^2/A_\nu^2)$. By $(2.17)$, $\int_0^{A_\nu} G(t)\,dt = \int_0^S 2x\,\Psi(\nu, x; T)\,dx = \nu^3\big[\frac{2\delta + \sin 2\delta}{6\pi} - (\frac{1}{6} - \frac{s^2}{2} + \frac{s^3}{3})\big]$. Subtracting $\frac{2}{3} A_\nu S^2 = \frac{2\delta\cos^2\delta}{3\pi}\nu^3$ leaves $\frac{\sin 2\delta - 2\delta\cos 2\delta}{6\pi}\nu^3 - \frac{(1-s)^2(1+2s)}{6}\nu^3 \le \frac{4}{9\pi}\delta^3\nu^3 = \frac{4\pi^2}{9} A_\nu^3$, using $\sin 2\delta - 2\delta\cos 2\delta \le \frac{8}{3}\delta^3$ (whose difference vanishes at $0$ and has derivative $4\delta(2\delta - \sin 2\delta) > 0$).

For (2), let $R := \#\{r \ge 1 : t_r < A\}$ and $p(t) := 1 - t^2/A^2$. If $R = 0$ (possible only when $A \le t_1 \le \frac{1}{2}$), then $\mathcal{P}(A, \theta) = t_1 - \frac{2}{3} A \ge \frac{A}{3}$. If $R = 1$ and $A \le \frac{1}{2}$, then $\mathcal{P}(A, \theta) = t_1 + \frac{1}{2}(1 - t_1^2/A^2) - \frac{2}{3} A$ is concave in $t_1 \in [0, A]$, attaining its minimum at $t_1 = A$ ($\frac{A}{3}$) or $t_1 = 0$ ($\frac{1}{2} - \frac{2}{3} A \ge \frac{1}{6} \ge \frac{A}{3}$). For any $R \ge 1$ (which holds automatically for $A \ge \frac{1}{2}$), write $\eta := A - t_R \in (0, \frac{1}{2}]$, so $\frac{R - 1}{2} = A - t_1 - \eta$. Since $p''(t) = -2/A^2$ is constant, Euler-Maclaurin is exact on each step $[t_r, t_{r+1}]$ of width $\frac{1}{2}$: $\frac{1}{2} p(t_r) - \int_{t_r}^{t_{r+1}} p(t)\,dt = \frac{1}{4}(p(t_r) - p(t_{r+1})) - \frac{1}{48 A^2}$. Summing over $r = 1, \dots, R - 1$ and adding the exact integrals on $[0, t_1]$ and $[t_R, A]$ yields the identity
$$\mathcal{P}(A, \theta) = \frac{1}{4} - \frac{1}{24 A} + \frac{A\eta(\frac{1}{2} - \eta) + Q_1(t_1) + Q_1(\eta)}{A^2}, \qquad Q_1(u) := \frac{u}{24}(2u - 1)(4u - 1).$$
On $[0, \frac{1}{2}]$, $A\eta(\frac{1}{2} - \eta) \ge 0$ and $Q_1(u)$ achieves its global minimum $-\frac{\sqrt{3}}{216}$ at $u = \frac{3 + \sqrt{3}}{12}$, proving $(4.3)$. $\square$

Writing $\Delta_W := W_3(T; \lambda) - W_3(\pi/2; \lambda) = I_\Psi(T)(\nu^2 - 1)^{3/2} < \frac{2\delta + \sin 2\delta}{6\pi}\nu^3 \le \frac{2}{3} A_\nu \nu^2$, we now prove $N_N(B_T; \lambda) \ge W_3(T; \lambda)$ across all $T \in (\pi/2, T_N^*(3)]$ and all $\nu \ge 300$ in four exhaustive ranges of $A_\nu = \nu \delta / \pi$ (note $c \le c_{\max} := \sin(T_N^*(3) - \pi/2) < 0.29518$ and $s \ge s_{\min} := \cos(T_N^*(3) - \pi/2) > 0.95544$):

1. **Tiny $\delta$ ($\delta \nu^2 \le 0.25$, i.e. $A_\nu \le 0.25/(\pi\nu)$):** Using only $N_N(B_T; \lambda) \ge N_N(B_{\pi/2}; \lambda)$, we have $\Delta_W \le \frac{2\delta}{3\pi}\nu^3 \le \frac{0.5}{3\pi}\nu < 0.0531\,\nu < \frac{\nu}{12} - 0.12$ for all $\nu \ge 5$.
2. **Single-layer regime ($0 < A_\nu \le 0.35$):** Write $t_1 := \frac{1 - \theta}{2}$. If $t_1 \ge \frac{2}{3} A_\nu$, then $(4.2)$ alone gives $N_N(B_T; \lambda) - W_3(T; \lambda) \ge (t_1 - \frac{2}{3} A_\nu)\nu^2 + \frac{\nu}{12} - 0.12 > 0$. If $t_1 < \frac{2}{3} A_\nu \le \frac{7}{30}$, then $\delta = \pi A_\nu/\nu \le 0.00367$, $s > 0.99999$, and $c\nu < \pi A_\nu < 1.10$. For every $\ell \le S - 2$, we have $\ell + 1 \le S - 1$ and $S^2 - (\ell+1)^2 \ge 2S - 1 = 2S(1 - \frac{1}{2S})$, so
   $$\delta_{\mathrm{ub}}(\ell) \le \frac{c S^2}{\pi(2S - 1)^{3/2}} = \frac{c\sqrt{S}}{2\sqrt{2}\,\pi(1 - \frac{1}{2S})^{3/2}} \le \frac{A_\nu}{2\sqrt{2\nu}\,(1 - \frac{1}{2S})^{3/2}} < 0.0205\,A_\nu =: \eta$$
   for all $\nu \ge 300$. Hence $(t_1 + \eta)/A_\nu < \frac{2}{3} + 0.0205 = 0.6872$, and by Lemma \ref{lem:parabola}(1) the single parity layer $r = 1$ ($K - \ell$ even, covering all even-parity $\ell \le \min(S - 2, U(t_1 + \eta) - \frac{1}{2})$) contributes at least $\frac{1}{2}(1 - 0.6872^2) S^2 - 3S - 1 > 0.2639 S^2 - 3S - 1$ (including at most $1$ from $\ell = 0$). Since $\Delta_W \le \frac{7}{30}\nu^2 = \frac{7}{30} S^2 + \frac{7}{30} c^2 \nu^2 < 0.2334 S^2 + 0.30$, adding $\frac{\nu}{12} - 0.12$ from $(4.2)$ yields at least $0.0305 S^2 - 3S + \frac{\nu}{12} - 1.42$, which exceeds $+1865 > 0$ at $\nu = 300$ and increases strictly for all $\nu \ge 300$.
3. **Few-layer regime ($0.35 < A_\nu \le 2.5$):** Set $L_t := \lceil S - \frac{1}{2} \rceil \ge S - \frac{1}{2}$ (note $L_t < S + \frac{1}{2} \le \nu + \frac{1}{2}$, so $L_t \le K + 1$ for every $\nu \ge 1$). Since $s^2 > \frac{1}{4}$ on $(\pi/2, T_N^*(3)]$, every $\ell \ge L_t$ has $x_\ell \ge S$ and hence $b_\ell^2 = x_\ell^2 - \frac{1}{4} > S^2 - s^2 = \lambda s^2$, so $\ell \ge L_t$ is trapped. When $L_t = K + 1$ (which happens only if $S > K + \frac{1}{2}$, forcing $\theta > \frac{1}{2}$ and $1 - \theta < \frac{1}{2}$), the trapped sum $\sum_{\ell=L_t}^K$ is empty and the remaining terms give $-\frac{(1-\theta)^2}{6}(9K + 4\theta + 5) \ge -\frac{3}{8}\nu - \frac{5}{24}$, satisfying $(4.4)$ directly (and combining with $\int_S^{K+1} x(\nu-x)\,dx \le \int_S^\nu x(\nu-x)\,dx \le \frac{\nu}{8}$ gives total loss $\le \frac{\nu}{2} + \frac{5}{24}$). When $L_t \le K$, using $\lfloor (K-\ell)/2 \rfloor = \frac{K-\ell}{2} - \frac{1}{4} + \frac{(-1)^{K-\ell}}{4}$ and pairing consecutive terms from $\ell = K$ downward (where $(2K+1) - (2K-1) = 2 > 0$, ending in an unpaired nonnegative term if parity is even) gives $\sum_{\ell=L_t}^K (2\ell+1)\frac{(-1)^{K-\ell}}{4} \ge 0$. Evaluating the remaining cubic sum in $K$ and $L_t$, combining with $\frac{1-\theta}{2}(\nu^2 - L_t^2) - \int_{L_t}^\nu x(\nu-x)\,dx$ ($\nu = K + \theta$, $\int_{L_t}^\nu x(\nu-x)\,dx = \frac{\nu^3}{6} - \frac{\nu L_t^2}{2} + \frac{L_t^3}{3}$), and cancelling the $K^3$, $\theta K^2$, and $\frac{1}{4}(K^2 - L_t^2)$ leading terms identically yields
   $$\begin{aligned}
   \sum_{\ell = L_t}^K (2\ell + 1)\left\lfloor\frac{K - \ell}{2}\right\rfloor
   &+ \frac{1 - \theta}{2}(\nu^2 - L_t^2) - \int_{L_t}^\nu x(\nu - x)\,dx \\
   &\ge \left(\frac{1}{2} - \theta\right)(K^2 - L_t^2) - \left(\frac{3}{2}\theta^2 - \theta + \frac{5}{12}\right)K \\
   &\quad - \frac{L_t}{12} - \frac{2}{3}\theta^3 + \frac{1}{2}\theta^2 - \frac{1}{4}.
   \end{aligned}$$
   Since $|\frac{1}{2} - \theta| \le \frac{1}{2}$, $\nu^2 - S^2 = c^2 \nu^2$, $K^2 - L_t^2 \le \nu^2 - (S - \frac{1}{2})^2 = c^2\nu^2 + S - \frac{1}{4} < c^2\nu^2 + S$ (so $-\frac{1}{2}(K^2 - L_t^2) \ge -\frac{c^2}{2}\nu^2 - \frac{S}{2}$), $L_t \le K \le \nu$, $\max_{\theta \in [0,1)} (\frac{3}{2}\theta^2 - \theta + \frac{5}{12}) = \frac{11}{12}$ (giving $-(\frac{3}{2}\theta^2 - \theta + \frac{5}{12})K - \frac{L_t}{12} \ge -(\frac{11}{12} + \frac{1}{12})K = -K \ge -\nu$), and $-\frac{2}{3}\theta^3 + \frac{1}{2}\theta^2 - \frac{1}{4} \ge -\frac{5}{12} > -1$ on $[0, 1)$, we obtain for all $\nu \ge 2$ (including $L_t = K + 1$, where $-\frac{3}{8}\nu - \frac{5}{24} > -(1 + \frac{s}{2})\nu - 1$):
   $$\sum_{\ell = L_t}^K (2\ell + 1)\left\lfloor\frac{K - \ell}{2}\right\rfloor + \frac{1 - \theta}{2}(\nu^2 - L_t^2) - \int_{L_t}^\nu x(\nu - x)\,dx \ge -\frac{c^2}{2}\nu^2 - \left(1 + \frac{s}{2}\right)\nu - 1 \ge -\frac{c^2}{2}\nu^2 - \frac{3}{2}\nu - 1. \tag{4.4}$$
   Accounting for the boundary gap when $L_t > S$ and $L_t \le K$ (so $L_t - S < \frac{1}{2}$ and $\nu - S = (1-s)\nu$):
   $$\begin{aligned}
   \int_S^{L_t} x(\nu - x)\,dx &\le \frac{1}{2}(L_t^2 - S^2)(\nu - S) \le \frac{1}{2}\!\left(S + \frac{1}{4}\right)(1-s)\nu \\
   &= \frac{1}{2} s(1-s)\nu^2 + \frac{1-s}{8}\nu \le \frac{c^2}{4}\nu^2 + \frac{1-s}{8}\nu
   \end{aligned}$$
   (using $s(1-s) = s(1-s^2)/(1+s) \le c^2/2$). Combining the linear term $-(1 + \frac{s}{2})\nu$ from $(4.4)$ with $-\frac{1-s}{8}\nu$ gives total linear loss at most $(1 + \frac{s}{2} + \frac{1-s}{8})\nu = (\frac{9}{8} + \frac{3s}{8})\nu \le \frac{3}{2}\nu$ (and when $L_t = K + 1$, the combined loss is at most $\frac{\nu}{2} + \frac{5}{24} < \frac{3}{2}\nu + 1$), so the combined trapped plus boundary-gap loss is at most $\frac{3}{4} c^2 \nu^2 + \frac{3}{2}\nu + 1 \le \frac{3}{4}(\pi A_\nu)^2 + \frac{3}{2}\nu + 1$.
   For the untrapped modes, take cutoff $L_K := S - 3$ (valid for all $S > 6$, hence all $\nu \ge 20$). For all $x_\ell \le L_K$, $\ell + 1 \le S - 2.5$, so $\eta_K := \delta_{\mathrm{ub}}(L_K - \frac{1}{2}) = \frac{1}{\pi}\arctan\!\big(c S^2/(S^2 - (L_K + \frac{1}{2})^2)^{3/2}\big)$ satisfies $\eta_K < A_\nu/(11.109\sqrt{S})$ for $\nu \ge 300$. By Lemma \ref{lem:parabola}(1), each level $t_r < A_\nu - \eta_K$ obeys $\min(L_K^2, G(t_r + \eta_K)) \ge S^2(1 - t_r^2/A_\nu^2) - \frac{2\eta_K}{A_\nu} S^2 - (S^2 - L_K^2)$, while at most one level $t_r \in [A_\nu - \eta_K, A_\nu)$ is dropped (losing at most $\frac{\eta_K}{A_\nu} S^2$ after multiplying by $\frac{1}{2}$). Each single-parity layer $t_r$ with $X_r \le L_K = S - 3$ obeys $\sum_{\ell \equiv q, 1 \le \ell \le \lfloor X_r - 1/2 \rfloor}(2\ell+1) - \frac{1}{2} X_r^2 \ge -(X_r + \frac{13}{8}) \ge -S$ (plus at most $1$ from $\ell = 0$). With $R := \#\{r \ge 1 : t_r < A_\nu\} \le \lfloor 2 A_\nu + 1 \rfloor$, combining Lemma \ref{lem:parabola}(1)-(2), $(4.2)$, and $(4.4)$ gives the finite-$\nu$ bound evaluated directly in `cert_sup_analytic_box` for all $\nu \ge 20$ ($S > 6$); specializing $\eta_K$ and $S > 299.8$ to $\nu \ge 300$ yields
   $$N_N(B_T; \lambda) - W_3(T; \lambda) \ge \mathcal{P}(A_\nu, \theta) S^2 - \frac{R + 1}{11.109} S^{3/2} - \left(4R + \frac{3}{2} - \frac{1}{12}\right)\nu - \frac{4\pi^2}{9} A_\nu^3 - \frac{3}{4}\pi^2 A_\nu^2 - 2.12.$$
   By $(4.3)$, on $A_\nu \in (0.35, 1.0]$ we have $R \le 2$ and $\mathcal{P}(A_\nu, \theta) \ge \min(0.35/3, \frac{1}{4} - \frac{1}{12} - \frac{\sqrt{3}}{27}) > 0.1025$, giving $\ge 0.10249\nu^2 - 0.271\nu^{3/2} - 9.42\nu - 14.0$ ($> +4975$ at $\nu = 300$, strictly increasing for $\nu \ge 300$); on $A_\nu \in [1.0, 2.5]$ we have $R \le 5$ and $\mathcal{P}(A_\nu, \theta) \ge \frac{1}{4} - \frac{1}{24} - \frac{\sqrt{3}}{108} > 0.1922$, giving $\ge 0.19207\nu^2 - 0.541\nu^{3/2} - 21.42\nu - 117.0$ ($> +7932$ at $\nu = 300$, strictly increasing for $\nu \ge 300$).
4. **Macroscopic regime ($A_\nu \ge 2.5$):** Split at $L_t := \lceil S - \frac{1}{2} \rceil$ so every $\ell \ge L_t$ is trapped and satisfies $(4.4)$ (trapped loss $\le \frac{1}{2} c^2\nu^2 + \frac{3}{2}\nu + 1$, with zero boundary gap since $h$ extends up to $L_t$), while every $\ell \le L_t - 1$ has $x_\ell \le L_t - \frac{1}{2} < S$. Set $L_K := 0.95 S$ and $\eta_K := \delta_{\mathrm{ub}}(L_K - \frac{1}{2})$ (requiring only $L_K + \frac{1}{2} < S$, satisfied for all $\nu \ge 20$). Define the decreasing minorant $h(x)$ on $[0, L_t]$ by $h(x) := \Psi(\nu, x; T) - \eta_K$ on $[0, L_K]$, $h(x) := \Psi(\nu, x; T) - \delta_{\mathrm{ub}}(x - \frac{1}{2})$ on $(L_K, \min(S - 1, L_t)]$, and $h(x) := (\Psi(\nu, \min(x, S); T) - \frac{1}{2})_+$ on $(\min(S - 1, L_t), L_t]$ (valid for all $\ell \le L_t - 1$ by $(4.1)$). Substituting $u = x + \frac{1}{2}$ and $v = (S^2 - u^2)/(c^{2/3} S^{4/3})$ gives the exact closed-form integral
   $$\int_{L_K}^{S-1} 2x\,\delta_{\mathrm{ub}}\!\left(x - \frac{1}{2}\right) dx < \frac{c^{2/3} S^{4/3}}{\pi}\int_0^\infty \arctan(v^{-3/2})\,dv = c^{2/3} S^{4/3},$$
   while on $(S - 1, L_t]$ we have $\Psi(\nu, x; T) - h(x) \le \frac{1}{2}$ on $(S - 1, \min(\nu, L_t)]$ (and if $L_t = K + 1 > \nu$, then $S > K + \frac{1}{2}$ forces $B_\nu = \frac{\nu - S}{2} < \frac{1}{4}$, so $h(x) = (B_\nu - \frac{1}{2})_+ = 0$ on $[S, L_t]$), contributing at most $\frac{1}{2}(L_t^2 - (S-1)^2) < \frac{3}{2} S$ for all $S > 1$. Hence the total integral loss $\int_0^{L_t} 2x(\Psi(\nu, x; T) - h(x))\,dx$ is at most $\eta_K L_K^2 + c^{2/3} S^{4/3} + \frac{3}{2} S$ with **zero** $O(c^2 \nu^2)$ boundary gap (for $\nu \ge 300$, $S \ge 286.6$, giving $\eta_K L_K^2 < 9.95\,c\nu$).

   Applying the two-parity layer-cake sum to $h(x)$ with levels $t_r = \frac{r - \theta}{2}$ and profile $H(t) := (h^{-1}(t))^2$ on $[0, A']$ ($A' := A_\nu - \eta_K$): for levels $t_r \le h(L_t)$ ($h(L_t) \ge B_\nu - \frac{3}{4}$), both parity classes run up to $L_t - 1$, summing pairwise to $\sum_{\ell=1}^{L_t-1} (2\ell+1) = L_t^2 - 1$ against $L_t^2$ (loss $1$). Each higher level $t_r > h(L_t)$ loses at most $X_r + \frac{13}{8}$ from single-parity rounding (`M_r = \lfloor X_r - 1/2 \rfloor` missing the top odd/even integer), which sums by Riemann integration over $t \in [B_\nu - \frac{3}{4}, A']$ (accounting for $\ell = 0$ and the $\le 2$ levels in $[B_\nu - \frac{3}{4}, B_\nu]$) to at most $2\int_{B_\nu}^{A_\nu} U(t)\,dt + 3S + 2 = \frac{c(1-c)}{2}\nu^2 + 3S + 2$ for every $\nu \ge 20$. For the Riemann excess $\Delta_{\mathrm{Riem}}[H]$, every left rectangle on $[0, t_*]$ ($t_* := \Psi(\nu, L_K; T) - \eta_K$) is nonnegative since $H$ is decreasing. On $[t_*, A']$, $H(t) = G(t + \eta_K)$ is strictly concave and decreasing by Lemma \ref{lem:Gconc}. Letting $t_{r_0}$ be the first level $\ge t_*$ and $t_R$ the last level $< A'$ (with $\eta := A' - t_R \in (0, \frac{1}{2}]$), tangent-line domination $\int_{t_r}^{t_{r+1}} H(t)\,dt \le \frac{1}{2} H(t_r) + \frac{1}{8} H'(t_r)$ and monotonicity of $-H'(t)$ yield
   $$\sum_{r=r_0}^{R-1}\left(\frac{1}{2} H(t_r) - \int_{t_r}^{t_{r+1}} H(t)\,dt\right) \ge \frac{1}{8}\sum_{r=r_0}^{R-1}\big(-H'(t_r)\big) \ge \frac{1}{4}\big(H(t_{r_0}) - H(t_R)\big) - \frac{1}{8}\big(-H'(t_R)\big).$$
   Adding the terminal interval $\frac{1}{2} H(t_R) - \int_{t_R}^{A'} H(t)\,dt \ge (\frac{1}{2} - \eta) H(t_R) + \frac{\eta^2}{2}(-H'(t_R))$ produces $(\frac{1}{4} - \eta) H(t_R) + (\frac{\eta^2}{2} - \frac{1}{8})(-H'(t_R)) \ge -\frac{1}{8}|G'(A_\nu)| = -\frac{\pi s}{4 c}\nu$ for every $\eta \in (0, \frac{1}{2}]$ (using $0 \le H(t_R) \le \eta |G'(A_\nu)|$). Moreover, since $-\frac{\partial\Psi}{\partial x} \ge \frac{x\tan\delta}{\pi\sqrt{\nu^2 - x^2}}$, integrating on $[0, L_K]$ gives $A' - t_* = A_\nu - \Psi(\nu, 0.95 S; T) \ge A_\nu(1 - \sqrt{1 - (0.95 s_{\min})^2}) > 0.58 A_\nu$ for all $T \in (\pi/2, T_N^*(3)]$, whence concavity of $H$ on $[t_*, A']$ and $t_{r_0} - t_* \le \frac{1}{2}$ give $H(t_{r_0}) \ge (1 - \frac{0.5}{0.58 A_\nu}) L_K^2 > (1 - \frac{0.87}{A_\nu}) L_K^2$. Thus for all $\nu \ge 20$ ($A_\nu \ge 2.5$),
   $$\Delta_{\mathrm{Riem}}[H] \ge \frac{1}{4}\left(1 - \frac{0.87}{A_\nu}\right) L_K^2 - \frac{\pi s}{4 c}\,\nu,$$
   validating all interval bounds checked dynamically by `cert_sup_analytic_box` on $\nu \ge 20$. Combining $(4.2)$, $(4.4)$, the integral loss, and the linear rounding loss for $\nu \ge 300$ (noting the exact cancellation $\frac{c^2}{2} + \frac{c(1-c)}{2} = \frac{c}{2}$, and using $A_\nu = \frac{\nu\arcsin c}{\pi} \ge \frac{\nu c}{\pi}$ to merge both $1/c$ terms via $0.225625(0.87\pi) + \frac{\pi}{4} < 1.4021$) yields the single closed-form smooth lower envelope
   $$N_N(B_T; \lambda) - W_3(T; \lambda) \ge E_{\mathrm{II}}(c, \nu) := \big(0.225625(1 - c^2) - 0.5 c\big)\nu^2 - 1.4021\frac{\nu}{c} - c^{2/3}\nu^{4/3} - (9.95 c + 5.92)\nu - 3.12. \tag{4.5}$$
   By weighted AM-GM with weights $(\frac{5}{9}, \frac{4}{9})$,
   $$0.45125\,\nu^2 + 2.8042\,\frac{\nu}{c^3} \ge \left(\frac{0.45125}{5/9}\right)^{5/9}\left(\frac{2.8042}{4/9}\right)^{4/9} c^{-4/3}\nu^{14/9} > 2.01\,c^{-4/3}\nu^{14/9} > \frac{2}{9} c^{-4/3}\nu^{4/3},$$
   so $\frac{\partial^2 E_{\mathrm{II}}}{\partial c^2}(c, \nu) = -0.45125\,\nu^2 - 2.8042\,\frac{\nu}{c^3} + \frac{2}{9} c^{-4/3}\nu^{4/3} < 0$ for every $\nu \ge 1$ and $c > 0$. Hence, for every fixed $\nu \ge 300$, $c \mapsto E_{\mathrm{II}}(c, \nu)$ is **strictly concave** on $[c_{\min}(\nu), c_{\max}]$, where $c_{\min}(\nu) := \frac{7.736}{\nu} < \sin(2.5\pi/\nu)$ (since $\frac{\sin\delta}{\delta} \ge \frac{\sin 0.30}{0.30} > 0.985$) and $c_{\max} = 0.29518$. Its minimum over all $c$ is therefore attained at one of the two endpoints:
   - at $c = c_{\min}(\nu)$: $E_{\mathrm{II}}(\frac{7.736}{\nu}, \nu) = 0.04438\,\nu^2 - 9.788\,\nu - 3.913\,\nu^{2/3} - 93.60$, which equals $+788.8 > 0$ at $\nu = 300$ with strictly positive first and second $\nu$-derivatives for all $\nu \ge 300$;
   - at $c = c_{\max}$: $E_{\mathrm{II}}(0.29518, \nu) = 0.058376\,\nu^2 - 0.4433\,\nu^{4/3} - 13.607\,\nu - 3.12$, which exceeds $+278 > 0$ at $\nu = 300$ with first derivative $\ge +17.4 > 0$ and second derivative $> 0.11 > 0$ for all $\nu \ge 300$.

Together, Cases 1 through 4 establish $N_N(B_T; \lambda) > W_3(T; \lambda)$ for every $T \in (\pi/2, T_N^*(3)]$ and every $\nu \ge 300$. It remains only to verify the bounded super-hemispherical region $\nu \in [1, 300]$ and strict failure beyond $T_N^*(3)$.

## Compact boxes $[\pi/2, T_N^*(3)] \times [1, 300]$ and failure for all $T \in (T_N^*(3), \pi)$ {#sec.regime2-box}

The remaining compact region $[\pi/2, T_N^*(3)] \times [1, 300]$ splits cleanly at $\nu = 8.5$:

- On $[\pi/2, T_N^*(3)] \times [8.5, 300]$, `code/cert_s3_neumann_sup_mid.txt` certifies $(4.1)$ via optimal marching plus the closed-form Case 1/3/4 analytic boxes proved above.
- On $[\pi/2, T_N^*(3)] \times [1, 8.5]$, only angular momenta $\ell \in \{0, 1, \dots, 7\}$ can have eigenvalues $\le 8.5^2 - 1 = 71.25$ (since $\sqrt{8 \cdot 9 + 1} = \sqrt{73} > 8.5$). Evaluating the exact trigonometric polynomials $(2.3)$ in decoupled $(A_\ell, B_\ell)$ form, `code/cert_s3_neumann_sup_low.txt` certifies $N_N(B_T; \lambda) \ge W_3(T; \lambda)$ across all adaptive $T$-tiles covering $[\pi/2, T_N^*(3)]$ (using $g'(T) \ge 0.4977 > 0$ on $[1.8700, 1.8709]$ from `code/cert_constants.txt` for $\mu_1$ on the final $4.4 \times 10^{-4}$ rad strip).

Finally, we prove failure for **every** $T \in (T_N^*(3), \pi)$:

- On $(T_N^*(3), 1.8709]$, `code/cert_constants.txt` certifies $g'(T) = \frac{d}{dT} W_3(T; \mu_1(B_T)) \ge 0.4977 > 0$ via implicit differentiation of $(2.4)$, so $W_3(T; \mu_1(B_T)) > 1$.
- On $[1.8709, 2.187]$, `code/cert_s3_neumann_failure.txt` certifies $F_1(\nu, T) < 0$ for all $\nu \in [1.73, \nu_{\mathrm{Weyl}}(T)]$ (and analytically $\nu_1(T) > \sqrt{3} > 1.732$), proving $\nu_1(T) > \nu_{\mathrm{Weyl}}(T)$ and hence $W_3(T; \mu_1(B_T)) > 1$.
- On $[2.187, \pi)$ (note $2.187 > \arccos(-1/\sqrt{3}) = 2.186276\ldots$), we have $\sin^2 T < 2/3$. By Lemma \ref{lem:mu1-lt-d} below, $\mu_1(B_T) < 3$ for all $T \in (\pi/2, \pi)$, whence $\mu_1(B_T)\sin^2 T < 2$. By Hadamard's variation formula for the simple radial mode $\ell = 1$ (normalized by $\int_0^T R_1(r)^2 \sin^2 r\,dr = 1$),
  $$\frac{d\mu_1}{dT} = \big(2 - \mu_1(B_T)\sin^2 T\big)\,R_1(T)^2 > 0 \qquad \forall T \in [2.187, \pi).$$
  Since both $2T - \sin 2T$ and $\mu_1(B_T)$ are strictly increasing on $[2.187, \pi)$, $W_3(T; \mu_1(B_T)) > W_3(2.187; \mu_1(B_{2.187})) > 1$ for all $T \in [2.187, \pi)$.

Combining the sub-hemispherical proof of Section \ref{sec.regime1}, the super-hemispherical verification above, and strict failure on $(T_N^*(3), \pi)$ completes the proof of Theorem \ref{thm:s3}. $\square$

# Universal High-Energy Equatorial Trapping on $S^d$ ($d \ge 2$) {#sec.higher-dim}

We now prove Theorem \ref{thm:equatorial} and Corollary \ref{cor:dim} in full generality for every dimension $d \ge 2$.

## Proof of Theorem 2 {#sec.thm2-proof}

Fix $d \ge 2$, $T \in (\pi/2, \pi)$, and $\epsilon \in \big(0, \min(\frac{\sin T}{2}, \frac{1 - \sin T}{2\sin T})\big)$. Consider the sequence of energies $\lambda = \lambda_K - 1$, where $\lambda_K := K(K + d - 1)$ is the $K$-th distinct eigenvalue of the closed sphere $S^d$. Since $\ell(\ell + d - 2) > \lambda_K - 1$ for every $\ell \ge K + 1$, no sector $\ell > K$ contributes any eigenvalue $\le \lambda_K - 1$. Decompose the angular momentum sum $N_N(B_T; \lambda_K - 1) = \sum_{\ell=0}^K m_d(\ell) n_N(\ell, B_T; \lambda_K - 1)$ into three zones:

**Step 1 (Trapped modes $\ell \ge (1 + \epsilon) K \sin T$ via Agmon decay and extension).** We prove that for all sufficiently large $K$, every $\ell \in [(1 + \epsilon) K \sin T, K]$ satisfies
$$n_N(\ell, B_T; \lambda_K - 1) \le K - \ell. \tag{5.1}$$
Suppose for contradiction that $n_N(\ell, B_T; \lambda_K - 1) \ge k := K - \ell + 1$, and let $V_k = \mathrm{span}\{R_1, \dots, R_k\}$ be the $k$-dimensional span of orthonormal radial Neumann eigenfunctions of $B_T$ in sector $\ell$ with eigenvalues $\mu_1 \le \dots \le \mu_k \le \lambda_K - 1$. On the right classically forbidden interval $[r_2, T]$, where $\sin r_2 = (1 + \epsilon/2)\sin T$ (so $r_2 < T$ is bounded uniformly away from $T$), the potential satisfies $q_j(r) := \ell(\ell+d-2)\sin^{-2} r - \mu_j \ge c_1(\epsilon) K^2 > 0$. Define the Agmon weight $\phi_j(r) := 0$ on $[0, r_2]$ and $\phi_j'(r) := \frac{1}{2}\sqrt{q_j(r)}$ on $[r_2, T]$. Multiplying the radial equation for $R_j$ by $e^{2\phi_j} R_j$ and integrating by parts on $(0, T)$ (with vanishing boundary term since $R_j'(T) = 0$) gives
$$\int_{r_2}^T e^{2\phi_j}\left((R_j' + \phi_j' R_j)^2 + \frac{3}{4} q_j R_j^2\right)\sin^{d-1} r\,dr \le \mu_j \|R_j\|_{L^2(B_T)}^2.$$
Applying the 1D trace inequality $f(T)^2 \le C_\epsilon K \int_{r_2}^T ((f')^2 + K^2 f^2)\sin^{d-1} r\,dr$ to $f = e^{\phi_j} R_j$ (after a smooth cutoff on $[r_2, (r_2+T)/2]$) yields $|R_j(T)|^2 \le C_2(\epsilon) K e^{-2 c_2(\epsilon) K} \|R_j\|_{L^2}^2$, where $c_2(\epsilon) := \frac{1}{4}\sqrt{c_1(\epsilon)}(T - r_2) > 0$. By Cauchy-Schwarz over the $k \le K$ basis functions, every $R \in V_k$ satisfies $|R(T)|^2 \le C_2(\epsilon) K^2 e^{-2 c_2(\epsilon) K} \|R\|_{L^2(B_T)}^2$.

Extend each $R \in V_k$ continuously to $\tilde{R} \in H^1(S^d)$ (in sector $\ell$) by setting $\tilde{R}(r) := R(T)(\sin r / \sin T)^\ell$ for $r \in [T, \pi)$. Since $\sin r \le \sin T$ on $[T, \pi)$, the tail energy on $(T, \pi)$ obeys
$$\mathcal{E}_{(T,\pi)}[\tilde{R}] \le \frac{2\ell(\ell+d)}{\sin^3 T} |R(T)|^2 \sin^{d-1} T \cdot (\pi - T) \le C_3(\epsilon, T) K^4 e^{-2 c_2(\epsilon) K} \|R\|_{L^2(B_T)}^2.$$
Consequently, for every $R \in V_k \setminus \{0\}$, the Rayleigh quotient of $\tilde{R}$ on $S^d$ is at most $\lambda_K - 1 + C_3 K^4 e^{-2 c_2 K} < \lambda_K$ for all sufficiently large $K$. By the min-max principle on $S^d$ in sector $\ell$, the $k$-th eigenvalue $\lambda_{\ell + k - 1} = \lambda_K$ would be strictly less than $\lambda_K$, a contradiction. This proves $(5.1)$. The exact same contradiction with threshold $\lambda_K - 2 C_3(\epsilon, T) K^4 e^{-2 c_2(\epsilon) K}$ in place of $\lambda_K - 1$ proves the stronger exponential eigenvalue lower bound
$$\lambda_{\ell, k}^N(B_T) \ge \lambda_K - C_4(\epsilon, T) K^4 e^{-2 c_2(\epsilon) K}, \qquad K := \ell + k - 1, \quad \ell \ge (1+\epsilon) K \sin T,$$
for all sufficiently large $K$.

Recall the centered angular index $a := \ell + \frac{d-2}{2}$. For $d = 2$, $m_2(0) = 1$ and $m_2(\ell) = 2$ ($\ell \ge 1$); for $d \ge 3$, factoring
$$m_d(\ell) = \frac{2a}{(d-2)!}\prod_{\substack{j = -(d-4)/2}}^{\substack{(d-4)/2}}(a + j) = \frac{2}{(d-2)!}\,a^{d-2} + O(a^{d-4}) \qquad (d \ge 3),$$
(where the product steps by $1$ over $j$) pairs $\pm j$ symmetrically around $a$, so the $a^{d-3}$ term vanishes identically.
With $\nu := \sqrt{\lambda_K - 1 + (\frac{d-1}{2})^2} = K + \frac{d-1}{2} + O(K^{-1})$, on the trapped zone $\Phi(\nu, a; T) = \nu - a = K - \ell + \frac{1}{2} + O(K^{-1})$, so $(5.1)$ implies $n_N(\ell, B_T; \lambda_K - 1) - \Phi(\nu, a; T) \le -\frac{1}{2} + O(K^{-1})$. Summing with multiplicity $m_d(\ell)$ yields
$$\sum_{\ell = \lceil(1+\epsilon)K\sin T\rceil}^K m_d(\ell)\big(n_N(\ell, B_T; \lambda_K - 1) - \Phi(\nu, a; T)\big) \le -\frac{1 - ((1+\epsilon)\sin T)^{d-1}}{(d-1)!}\,K^{d-1} + O(K^{d-2}). \tag{5.2}$$

**Step 2 (Untrapped modes $\epsilon K \le \ell \le (1-\epsilon) K \sin T$ via uniform Airy phase and van der Corput).** Applying the Liouville-exponential transformation $t = \ln\tan(r/2)$, $w(t) = (\sin r)^{(d-2)/2} R(r)$ converts the radial equation to $w''(t) + (\tilde{\nu}^2 \mathrm{sech}^2 t - a^2) w(t) = 0$ with $\tilde{\nu}^2 = \lambda + \frac{d(d-2)}{4}$ and boundary condition $w'(t_T) + \frac{d-2}{2}|\cos T| w(t_T) = 0$ at $t_T = \ln\tan(T/2) > 0$. For any $\lambda \in [\frac{1}{2}\lambda_K, \lambda_K]$ (with $\nu := \sqrt{\lambda + (\frac{d-1}{2})^2}$, so $\nu - \tilde{\nu} = O(K^{-1})$) and any $a \in [\epsilon K, (1-\epsilon) K \sin T]$ (for large $K$, ensuring $a \le (1 - \frac{\epsilon}{2})\tilde{\nu}\sin T$ when $\lambda = \lambda_K - O(K)$), $t_T$ lies strictly inside the oscillatory region $(-t_0, t_0)$ separated from both turning points $\pm t_0 = \pm\mathrm{arccosh}(\tilde{\nu}/a)$ by a uniform distance $\eta_0(\epsilon, T) > 0$. By Olver's uniform Airy asymptotic together with its uniform $C^1$ derivative expansion [Olv97, Ch. 11, Thm. 3.1], the Prüfer ratio $w'(t_T)/w(t_T)$ approaches the WKB phase shifted by $\frac{\pi}{4}$ with error $O_{\epsilon, T}(1/K)$ uniformly over $a \in [\epsilon K, (1-\epsilon) K \sin T]$, while anchoring the branch index via regularity $w(t) \sim e^{a t}$ as $t \to -\infty$ ($\psi_\ell(-\infty) = 0$) ensures exact global phase indexing. Because Neumann eigenvalues satisfy $\psi_\ell(T) = (k - \frac{1}{2})\pi$, we obtain uniformly on $[\epsilon K, (1-\epsilon) K \sin T]$ the two-sided bound
$$\left\lfloor \Phi(\nu, a; T) + \frac{3}{4} - \frac{C_{\epsilon, T}}{K} \right\rfloor \le n_N(\ell, B_T; \lambda) \le \left\lfloor \Phi(\nu, a; T) + \frac{3}{4} + \frac{C_{\epsilon, T}}{K} \right\rfloor.$$
Writing $\lfloor x \rfloor = x - \frac{1}{2} + (\frac{1}{2} - \{x\})$ and noting that $\frac{\partial^2 \Phi}{\partial a^2}(\nu, a; T) \asymp_{\epsilon, T} -K^{-1}$ uniformly on $[\epsilon K, (1-\epsilon)K\sin T]$ by $(2.15)$, van der Corput's second-derivative exponential-sum estimate (paired with Vaaler's trigonometric approximation of the sawtooth function [Vaa85, GK91]) bounds the oscillatory sum for both sides by $O_{\epsilon, T}(K^{d - 4/3}) = o(K^{d-1})$. In particular, at $\lambda = \lambda_K - 1$,
$$\sum_{\ell = \lceil \epsilon K \rceil}^{\lfloor (1-\epsilon) K \sin T \rfloor} m_d(\ell)\big(n_N(\ell, B_T; \lambda_K - 1) - \Phi(\nu, a; T)\big) \le \frac{((1-\epsilon)\sin T)^{d-1} - \epsilon^{d-1}}{2(d-1)!}\,K^{d-1} + o_{\epsilon, T}(K^{d-1}). \tag{5.3}$$

**Step 3 (Uniform transition estimate, full-interval quadrature, and eigenvalue failure).** We first prove the universal two-sided transition bound
$$-2 \le n_N(\ell, B_T; \lambda) - \Phi(\nu, a; T) \le \frac{7}{2} \tag{5.4}$$
for every $d \ge 2$, $\ell \ge 0$, $T \in (0, \pi)$, and $\lambda \ge 0$ (with $\nu = \sqrt{\lambda + (\frac{d-1}{2})^2}$ and $a = \ell + \frac{d-2}{2}$), without invoking any special-function transition expansion. Setting $v(r) := (\sin r)^{(d-1)/2} R(r)$ converts the radial Sturm-Liouville equation on $S^d$ identically to
$$v''(r) + \left(\nu^2 - \frac{a^2 - \frac{1}{4}}{\sin^2 r}\right) v(r) = 0, \qquad r \in (0, T),$$
with Frobenius regular behavior $v(r) \sim r^{a + 1/2}$ as $r \to 0^+$ (since $\ell(\ell + d - 2) + \frac{(d-1)(d-3)}{4} = a^2 - \frac{1}{4}$). By Sturm interlacing between Dirichlet and Neumann eigenvalues on $(0, T)$, $n_D(\ell, B_T; \lambda) \le n_N(\ell, B_T; \lambda) \le n_D(\ell, B_T; \lambda) + 1$, where $n_D(\ell, B_T; \lambda)$ equals the number of zeros of $v$ in $(0, T]$. Whenever $a \ge \frac{1}{2}$ (all $(d, \ell)$ except $(2, 0)$), let $m_- := \lfloor a - \frac{1}{2} \rfloor \in \mathbb{Z}_{\ge 0}$ and $m_+ := \lceil a - \frac{1}{2} \rceil \in \mathbb{Z}_{\ge 0}$, so $m_-(m_- + 1) \le a^2 - \frac{1}{4} \le m_+(m_+ + 1)$ and $m_- + 1 \le a + \frac{1}{2} \le m_+ + 1$. Comparing $v$ against the regular $S^3$ solutions $v_{m_\pm}^{(S^3)}(r) \sim r^{m_\pm + 1}$ at spectral parameter $\nu$ (note the boundary Wronskian $v'(\varepsilon) v_{m_\pm}(\varepsilon) - v(\varepsilon) v_{m_\pm}'(\varepsilon) = O(\varepsilon^{a + m_\pm + 1/2}) \to 0$ as $\varepsilon \to 0^+$), the Sturm-Picone comparison theorem gives
$$n_D\big(m_+, B_T^{(S^3)}; \nu^2 - 1\big) \le n_D(\ell, B_T; \lambda) \le n_D\big(m_-, B_T^{(S^3)}; \nu^2 - 1\big).$$
For the upper bound, if $\nu \le m_-$ then the potential is negative on $(0, T)$ and $n_D = 0$; if $m_- < \nu < b_{m_-} := \sqrt{m_-(m_-+1)}$ then $\vartheta_{m_-}(T)/\pi < \nu - m_- < \frac{1}{2}$ so $n_D = 0$; and if $\nu \ge b_{m_-}$ then $(2.6)$ and Lemma \ref{lem:sandwich} $(2.10)$ together with $\Phi(\nu, b_{m_-}; T) + \Phi(\nu, b_{m_-}; \pi - T) = \nu - b_{m_-}$ and $|\partial_a\Phi| \le 1$ yield
$$\begin{aligned}
n_D\big(m_-, B_T^{(S^3)}; \nu^2 - 1\big) &= \left\lfloor \frac{\vartheta_{m_-}(T)}{\pi} \right\rfloor \le (\nu - m_-) - \Phi(\nu, b_{m_-}; \pi - T) \\
&= \Phi(\nu, b_{m_-}; T) + (b_{m_-} - m_-) \le \Phi(\nu, a; T) + (a - m_-).
\end{aligned}$$
Since $a - m_- < \frac{3}{2}$, adding $1$ from Sturm interlacing gives $n_N(\ell, B_T; \lambda) \le \Phi(\nu, a; T) + \frac{5}{2}$. For the lower bound, if $\nu \le b_{m_+}$ then $\Phi(\nu, a; T) \le (b_{m_+} - a)_+ < 1 \le n_N + 1$. If $\nu > b_{m_+}$, then $(2.10)$ yields
$$n_N(\ell, B_T; \lambda) \ge n_D(\ell, B_T; \lambda) \ge \left\lfloor \frac{\vartheta_{m_+}(T)}{\pi} \right\rfloor > \Phi(\nu, b_{m_+}; T) - 1 \ge \Phi(\nu, a; T) - 2$$
(since $b_{m_+} - a < 1$). Finally, in the sole remaining case $(d = 2, \ell = 0)$, $R_1 := R_0'$ solves the $\ell = 1$ radial equation on $S^2$, so Rolle's theorem gives $n_D(0, B_T^{(S^2)}; \lambda) \le n_D(1, B_T^{(S^2)}; \lambda) + 1$, whence $n_N(0, B_T^{(S^2)}; \lambda) \le \Phi(\nu, 1; T) + \frac{7}{2} \le \Phi(\nu, 0; T) + \frac{7}{2}$. In the other direction, Sturm comparison with $v_0^{(S^3)}(r) = \sin(\nu r)$ (since $\nu^2 + \frac{1}{4}\sin^{-2} r > \nu^2$ and $\frac{1}{2} + 1 - 1 > 0$) gives $n_N \ge n_D \ge \lfloor \nu T/\pi \rfloor > \Phi(\nu, 0; T) - 1$. This proves $(5.4)$ completely. Summing $m_d(\ell) = O(K^{d-2})$ against $(5.4)$ over the two thin strips $0 \le \ell < \epsilon K$ and $(1-\epsilon) K \sin T < \ell < (1+\epsilon) K \sin T$ (each of length $O(\epsilon K)$) contributes $O(\epsilon K^{d-1})$.

For the full discrete sum $\sum_{\ell=0}^K m_d(\ell)\Phi(\nu, a_\ell; T)$ (writing $a_\ell := \ell + \frac{d-2}{2}$), consider $f(a) := a^{d-2}\Phi(\nu, a; T)$ on the **entire** interval $[0, \nu]$, comprising both the untrapped interval $[0, \nu\sin T]$ and the trapped interval $[\nu\sin T, \nu]$ where $\Phi(\nu, a; T) = \nu - a$. By $(2.14)$-$(2.15)$, $\Phi(\nu, \cdot; T)$ is globally $C^1$ on $[0, \nu]$ (matching $\partial_a\Phi = -1$ continuously at $a = \nu\sin T$) with $\partial_a^2\Phi \equiv 0$ on $(\nu\sin T, \nu)$ and $\int_0^\nu |\partial_a^2\Phi(\nu, a; T)|\,da = \int_0^{\nu\sin T} (-\partial_a^2\Phi)\,da = \frac{1}{2}$. Hence $f \in W^{2,1}(0, \nu)$ and, using $0 \le \Phi \le \nu$ and $|\partial_a\Phi| \le 1$, its second-derivative variation over all of $[0, \nu]$ obeys $\int_0^\nu |f''(a)|\,da \le (d + \frac{1}{2})\nu^{d-2} = O_d(K^{d-2})$. For $d = 2$, $m_2(0) = 1 = \frac{1}{2}\cdot 2$ supplies the exact trapezoid half-weight at $a = 0$, while $f(K) = O(1)$ and $\int_K^\nu f(a)\,da = O(1)$ (since $\nu - K = \frac{1}{2} + O(K^{-1})$), giving $\sum_{\ell=0}^K m_2(\ell)\Phi(\nu, \ell; T) = 2\int_0^\nu \Phi(\nu, a; T)\,da + O(1)$. For $d \ge 3$, the unit midpoint cells $I_\ell := [a_\ell - \frac{1}{2}, a_\ell + \frac{1}{2}]$ ($\ell = 0, \dots, K - 1$) lie inside $[0, \nu]$ and partition $[\frac{d-3}{2}, K + \frac{d-3}{2}]$, with $|f(a_\ell) - \int_{I_\ell} f(a)\,da| \le \frac{1}{8}\int_{I_\ell} |f''(a)|\,da$. Since $\int_0^{(d-3)/2} f(a)\,da = O_d(K)$ (empty for $d = 3$), $a_K + \frac{1}{2} = K + \frac{d-1}{2} = \nu + O(K^{-1})$, $f(a_K) = O(K^{d-2})$, $\int_{K + (d-3)/2}^\nu f(a)\,da = O(K^{d-2})$, and $m_d(\ell) = \frac{2}{(d-2)!} a_\ell^{d-2} + O_d(a_\ell^{d-4})$ has vanishing $a_\ell^{d-3}$ term, summing over $\ell = 0, \dots, K$ yields
$$\sum_{\ell=0}^K m_d(\ell)\Phi(\nu, a_\ell; T) = \frac{2}{(d-2)!}\int_0^\nu a^{d-2}\Phi(\nu, a; T)\,da + O_d(K^{d-2}).$$
By Fubini's theorem over the full domain $\{(r, a) \in (0, T) \times (0, \nu) : a < \nu\sin r\}$ (which includes the trapped piece $a \in [\nu\sin T, \nu]$ where $r$ ranges over $(\arcsin(a/\nu), \pi - \arcsin(a/\nu)) \subset (0, T)$), substituting $a = (\nu\sin r) u$ and applying Legendre's duplication formula $(d-2)! = \frac{2^{d-2}}{\sqrt{\pi}}\Gamma(\frac{d-1}{2})\Gamma(\frac{d}{2})$ yields
$$\begin{aligned}
\frac{2}{(d-2)!}\int_0^\nu a^{d-2}\Phi(\nu, a; T)\,da &= \frac{2\nu^d}{(d-2)!\pi}\!\left(\int_0^T \sin^{d-1} r\,dr\right)\!\left(\int_0^1 u^{d-2}\sqrt{1 - u^2}\,du\right) \\
&= \frac{\omega_d \mathrm{Vol}(B_T)}{(2\pi)^d}\,\nu^d = W_d(T; \nu^2) \\
&= W_d(T; \lambda_K - 1) + O_d(K^{d-2}).
\end{aligned}$$
Adding $(5.2)$, $(5.3)$, and the $O(\epsilon K^{d-1})$ strip bound and letting $\epsilon \to 0^+$ yields
$$\liminf_{\lambda \to \infty} \frac{N_N(B_T; \lambda) - W_d(T; \lambda)}{\lambda^{(d-1)/2}} \le \frac{\sin^{d-1} T}{2(d-1)!} - \frac{1 - \sin^{d-1} T}{(d-1)!} = \frac{3\sin^{d-1} T - 2}{2(d-1)!}.$$

Now let $T \in (T_{\mathrm{asymp}}(d), \pi)$, so $c_*(T, d) := \frac{2 - 3\sin^{d-1} T}{2(d-1)!} > 0$, and set $m_K := N_N(B_T; \lambda_K - 1) \ge 1$ at large $K$ where $N_N(B_T; \lambda_K - 1) - W_d(T; \lambda_K - 1) \le -\frac{3}{4} c_*(T, d) K^{d-1}$. Because eigenvalue indexing starts at $0$ ($\mu_0, \mu_1, \dots, \mu_{m_K - 1} \le \lambda_K - 1 < \mu_{m_K}$), the next eigenvalue after the $m_K$ counted ones is $\mu_{m_K}(B_T)$, giving $N_N(B_T; \mu_{m_K}(B_T)^-) = m_K < W_d(T; \lambda_K - 1) < W_d(T; \mu_{m_K}(B_T))$ and violating the left-limit criterion $W_d(T; \mu_k(B_T)) \le k$ at $k = m_K$. To establish strict failure of the **inclusive** right-continuous count $N_N(B_T; \lambda) \ge W_d(T; \lambda)$ at an eigenvalue itself (after the jump), fix $\delta_0 > 0$ small enough that $\frac{d}{2}\frac{\omega_d \mathrm{Vol}(B_T)}{(2\pi)^d}\delta_0 \le \frac{1}{4} c_*(T, d)$ and set $\lambda' := \lambda_K - 1 - \delta_0 K$, with $\nu' := \sqrt{\lambda' + (\frac{d-1}{2})^2} = \nu - \frac{\delta_0}{2} + O(K^{-1})$. On the fixed interior untrapped range $\mathcal{I}_K := [\frac{1}{4} K\sin T, \frac{3}{4} K\sin T]$, every $\alpha \in [\nu', \nu]$ and $a_\ell$ with $\ell \in \mathcal{I}_K$ satisfy $r_0(\alpha, a_\ell) = \arcsin(a_\ell/\alpha) < \frac{\pi}{2} < T$ for large $K$, so $\partial_\alpha\Phi(\alpha, a_\ell; T) \ge \frac{T - \pi/2}{\pi} > 0$ and $\Phi(\nu, a_\ell; T) - \Phi(\nu', a_\ell; T) \ge \frac{T - \pi/2}{2\pi}\delta_0 + O(K^{-1})$. Applying the two-sided Step 2 bound (with $\epsilon = \frac{1}{4}\sin T$) at $\lambda_K - 1$ (lower) and $\lambda'$ (upper) gives
$$\begin{aligned}
N_N(B_T; \lambda_K - 1) - N_N(B_T; \lambda') &\ge \sum_{\ell \in \mathcal{I}_K} m_d(\ell)\big(n_N(\ell, B_T; \lambda_K - 1) - n_N(\ell, B_T; \lambda')\big) \\
&\ge c_0(T, d)\,\delta_0 K^{d-1} - o(K^{d-1}) > 0
\end{aligned}$$
for all sufficiently large $K$, where $c_0(T, d) := \frac{T - \pi/2}{\pi(d-1)!}\big((\frac{3}{4})^{d-1} - (\frac{1}{4})^{d-1}\big)\sin^{d-1} T > 0$. Hence at least one eigenvalue lies in $(\lambda', \lambda_K - 1]$, so the largest eigenvalue $\mu_{m_K - 1}(B_T) \le \lambda_K - 1$ satisfies $\lambda' < \mu_{m_K - 1}(B_T) \le \lambda_K - 1 < \mu_{m_K}(B_T)$. Because no eigenvalue lies in $(\mu_{m_K - 1}(B_T), \lambda_K - 1]$, the inclusive count after the jump equals $N_N(B_T; \mu_{m_K - 1}(B_T)) = N_N(B_T; \lambda_K - 1) = m_K$, while
$$W_d\big(T; \mu_{m_K - 1}(B_T)\big) > W_d(T; \lambda') = W_d(T; \lambda_K - 1) - \frac{d}{2}\frac{\omega_d \mathrm{Vol}(B_T)}{(2\pi)^d}\,\delta_0 K^{d-1} + O(K^{d-2}).$$ Combining these bounds yields
$$N_N\big(B_T; \mu_{m_K - 1}(B_T)\big) - W_d\big(T; \mu_{m_K - 1}(B_T)\big) \le -\frac{1}{2} c_*(T, d)\,K^{d-1} + O(K^{d-2}) < 0$$
for all sufficiently large $K$, producing infinitely many arbitrarily large eigenvalues $\mu_{m_K - 1}(B_T) > \lambda' \to \infty$ at which the inclusive inequality fails strictly. Finally, setting $3\sin^{d-1} T - 2 = 0$ gives $T_{\mathrm{asymp}}(d) = \pi - \arcsin((2/3)^{1/(d-1)})$, whose large-$d$ expansion follows from $(2/3)^{1/(d-1)} = 1 - \frac{\ln(3/2)}{d-1} + O(d^{-2})$ and $\arccos(1 - x) = \sqrt{2x} + O(x^{3/2})$. $\square$

## Proof of Corollary \ref{cor:dim} (Dimensional Phase Transition) {#sec.dim-proof}

```{=latex}
\begin{lemma}[Universal first-eigenvalue bound on super-hemispherical caps]\label{lem:mu1-lt-d}
```
For every integer $d \ge 2$ and every radius $T \in (\pi/2, \pi)$, $\mu_1(B_T) < d$.
```{=latex}
\end{lemma}
```

<!-- statement
id: L6
label: PROVED
-->

*Proof of Lemma \ref{lem:mu1-lt-d}.* Test the Rayleigh quotient on $B_T \subset S^d$ with the first-harmonic coordinate function $u(r, \omega) = \sin r \, \omega_1$ (which is orthogonal to constants by oddness in $\omega_1$). Averaging $|\nabla_{S^{d-1}} \omega_1|^2$ over $S^{d-1}$ yields $(d-1)\int \omega_1^2$, so
$$\int_{B_T} \big(|\nabla u|^2 - d u^2\big)\,d\mathrm{vol} = c_d \int_0^T \big(\cos^2 r + (d-1) - d\sin^2 r\big)\sin^{d-1} r\,dr = c_d \int_0^T (d\cos^2 r - \sin^2 r)\sin^{d-1} r\,dr.$$
The integrand is the exact derivative $\frac{d}{dr}(\sin^d r \cos r)$, so the integral equals $c_d \sin^d T \cos T < 0$ for every $T \in (\pi/2, \pi)$. Hence $\mu_1(B_T) < d$. $\square$

*Proof of Corollary \ref{cor:dim}.* Item (1) is Lemma \ref{lem:mu1-lt-d}; item (2) is [Per26] combined with Theorem \ref{thm:equatorial}; item (3) combines Theorem \ref{thm:s3} with Theorem \ref{thm:equatorial}. For item (4) ($d = 4$), we first rule out any earlier crossing on $(0, T_{\mathrm{asymp}}(4)]$ globally using the radial trial function $f_a(r) Y_1(\omega) = \sin r (1 + a \cos r) Y_1(\omega)$. Substituting $x = \cos r \in [c, 1]$ ($c := \cos T$) converts the numerator and denominator of $R[f_a](T) = \mathcal{N}(a, c) / \mathcal{D}(a, c)$ into exact polynomials $\mathcal{N}(a, c) = \int_c^1 (1 - x^2)\big((x + 2ax^2 - a)^2 + 3(1+ax)^2\big)\,dx$ and $\mathcal{D}(a, c) = \int_c^1 (1 - x^2)^2 (1+ax)^2\,dx$. Because $W_4(T; R[f_a]) = \frac{2 - 3c + c^3}{48}\frac{\mathcal{N}^2}{\mathcal{D}^2}$, the inequality $W_4(T; R[f_a]) < 1$ is equivalent to $P(a, c) := 48 \mathcal{D}^2 - (2 - 3c + c^3)\mathcal{N}^2 > 0$. Exact symbolic expansion verifies that $(1+z)^{13} P(0, \frac{z}{1+z}) = \frac{1}{225}(8400 z^7 + 48000 z^6 + 113160 z^5 + 143560 z^4 + 106117 z^3 + 45726 z^2 + 10624 z + 1024) > 0$ for all $z \ge 0$ (covering $c \in [0, 1)$, i.e. $T \in (0, \pi/2]$) and $(1+z)^{17} P(-\frac{1}{5}, -\frac{z}{2+2z})$ has $18$ strictly positive rational coefficients from $z^0$ to $z^{17}$ (leading coefficient $\frac{122984571564}{56448000000}$, constant term $\frac{191472205824}{56448000000}$, covering all $c \in (-\frac{1}{2}, 0]$, i.e. $T \in [\pi/2, 2\pi/3)$). Since $\cos T_{\mathrm{asymp}}(4) = -\sqrt{1 - (2/3)^{2/3}} \approx -0.48668 > -\frac{1}{2}$, we obtain $W_4(T; \mu_1(B_T)) < 1$ for every $T \in (0, T_{\mathrm{asymp}}(4)]$. At the endpoint $T_{\mathrm{asymp}}(4) = \pi - \arcsin((2/3)^{1/3}) \in [2.07908129, 2.07908130]$ with $a = -\frac{1}{5}$, `code/cert_constants.txt` additionally certifies $R[f_{-1/5}] \in [3.666870922, 3.666870923]$ and $W_4(T_{\mathrm{asymp}}(4); R[f_{-1/5}]) \in [0.936948458, 0.936948459] < 1$. Thus $T_N^*(4) \le T_{\mathrm{asymp}}(4) < T_1^*(4)$.

For item (5) ($d \ge 5$), Legendre's duplication formula gives $\omega_d \mathrm{Vol}(S^d)/(2\pi)^d = 2/d!$, so $W_d(\pi; \lambda) = \frac{2}{d!}\lambda^{d/2}$. By Lemma \ref{lem:mu1-lt-d}, for every $T \in (\pi/2, \pi)$,
$$W_d(T; \mu_1(B_T)) < W_d(\pi; d) = \frac{2 d^{d/2}}{d!}.$$
At $d = 5$, $2 \cdot 5^{5/2}/120 = 5\sqrt{5}/12 \approx 0.93169 < 1$, and the ratio between $d+1$ and $d$ is $\frac{(d+1)^{(d+1)/2}}{(d+1) d^{d/2}} = \frac{(1 + 1/d)^{d/2}}{\sqrt{d+1}} < \frac{\sqrt{e}}{\sqrt{6}} < 1$ for all $d \ge 5$, so $2 d^{d/2}/d! < 1$ for all $d \ge 5$. $\square$

![Universal dimensional phase transition across $S^d$ ($d = 2, \dots, 12$).](figures/fig2_dimensional_transition.png){width=100%}

<!-- audio-description
Two-panel figure showing the dimensional phase transition across spheres S^d for d from 2 to 12. Panel (a) plots critical cap radii in degrees versus dimension d. The purple curve T_asymp(d) = pi - arcsin((2/3)^(1/(d-1))) decreases smoothly from 138.19 degrees at d = 2 toward the dotted 90-degree hemisphere line, shading the permitted region for T_N^*(d) between 90 degrees and T_asymp(d). The dashed red curve T_1^*(d) for the first eigenvalue rises from 90 degrees at d = 2 through 107.17 degrees at d = 3 (marked with blue diamonds for the exact T_N^*(d)) to 125.14 degrees at d = 4, crossing above T_asymp(4) = 119.12 degrees, and ceases to exist for d >= 5. Panel (b) uses a logarithmic vertical scale to plot the full-sphere Weyl ratio W_d(pi; d) = 2 d^(d/2)/d! (red circles) and hemisphere ratio W_d(pi/2; d) = d^(d/2)/d! (dashed blue squares) against dimension d. Both decay super-exponentially; the full-sphere curve drops below the horizontal Polya threshold W_d = 1 at d = 5, showing that mu_1 never violates Polya's bound in dimensions five and higher.
-->

Figure 2 illustrates this dimensional phase transition across $d = 2, \dots, 12$, contrasting the steady shrinkage of $T_{\mathrm{asymp}}(d)$ toward $90^\circ$ with the rapid decay of $W_d(\pi; d)$ below $1$ at $d = 5$. Having established why pointwise Neumann Pólya fails at infinity past $T_{\mathrm{asymp}}(d)$, we now examine whether spectral averaging via the first Riesz mean removes these equatorial spikes on $S^3$.

# Sharp Riesz-Mean Comparisons on $S^3$ (Proof of Theorem \ref{thm:riesz}) {#sec.riesz}

*Proof of Theorem \ref{thm:riesz}.* Item (1) follows immediately by integrating Theorem \ref{thm:s3} from $0$ to $\lambda$:
$$R_1^{(N)}(B_T; \lambda) = \int_0^\lambda N_N(B_T; t)\,dt \ge \int_0^\lambda W_3(T; t)\,dt = \frac{2}{5}\,W_3(T; \lambda)\lambda = \frac{2T - \sin 2T}{15\pi}\,\lambda^{5/2}.$$
For item (2) ($T \in (0, \pi/2]$), the algebraic lower bound in Section \ref{sec.regime1-high} (proved uniformly with $\kappa_0 = 0$) gives $N_N(B_T; t) - W_3(T; t) \ge \frac{\cos T(1 - \cos T)}{4} t - C_T t^{2/3}$ for all large $t$; integrating from $0$ to $\lambda$ yields the explicit two-term remainder $+\frac{\cos T(1 - \cos T)}{8}\lambda^2 - O_T(\lambda^{5/3})$.

For item (3) ($T \in (T_{\mathrm{asymp}}(3), \pi)$), we argue purely from Corollary \ref{cor:pointwise} and the full phase integral on $[0, \nu]$ (without invoking Step 1 or Step 3 of Theorem \ref{thm:equatorial}). Write $\nu := \sqrt{t + 1} \in [1, \Lambda]$ with $\Lambda := \sqrt{\lambda + 1}$ and $a_\ell := \ell + \frac{1}{2}$. By $(2.17)$ over the full interval $[0, \nu]$ (combining both $[0, \nu\sin T]$ and the trapped interval $[\nu\sin T, \nu]$ where $\Phi(\nu, a; T) = \nu - a$), we have $\int_0^\nu 2a\,\Phi(\nu, a; T)\,da = W_3(T; \nu^2) = W_3(T; t) + O(\nu)$. Since $f(a) := 2a\,\Phi(\nu, a; T) \in W^{2,1}(0, \nu)$ satisfies $\int_0^\nu |f''(a)|\,da \le 5\nu$, the midpoint quadrature bound on $[\ell, \ell + 1]$ ($\ell = 0, \dots, \lfloor \nu \rfloor - 1$) plus the $O(\nu)$ tail on $[\lfloor \nu \rfloor, \nu]$ gives $\sum_{\ell=0}^{\lfloor \nu \rfloor} (2\ell + 1)\Phi(\nu, a_\ell; T) = W_3(T; t) + O(\nu)$ uniformly for $t \ge 0$; integrating over $t \in [0, \lambda]$ yields
$$\int_0^\lambda \sum_{\ell=0}^{\lfloor \sqrt{t+1} \rfloor} (2\ell + 1)\Phi(\sqrt{t+1}, a_\ell; T)\,dt = \frac{2T - \sin 2T}{15\pi}\,\lambda^{5/2} + O(\lambda^{3/2}).$$

Fix $\epsilon \in (0, \frac{1}{4}\sin T)$, choose $t_0(\epsilon, T) \ge 1$ so that $(1 - \epsilon)\sqrt{t_0 + 1}\sin T + 1 < \sqrt{t_0 + 1}\sin T$, and partition $\{(\ell, t) : 0 \le t \le \lambda,\; 0 \le \ell \le \lfloor \sqrt{t+1} \rfloor\}$ into three disjoint regions:

- *Trapped region* $\mathcal{R}_{\mathrm{tr}} := \{(\ell, t) : \ell \ge \lceil \nu\sin T \rceil,\; \ell \le \nu\}$. Here $b_\ell > \ell \ge \nu\sin T > \sqrt{t}\sin T$, so Corollary \ref{cor:pointwise}(3) eq. $(2.20)$ gives $n_N(\ell, T, t) \ge \lfloor \nu - \ell \rfloor_+$ while $\Phi(\nu, a_\ell; T) = (\nu - \ell - \frac{1}{2})_+$. Integrating in $t$ first (for each fixed $1 \le \ell \le \lfloor \Lambda \rfloor$, $\nu$ ranges over $[\ell, B_\ell]$ with $B_\ell := \min(\Lambda, \ell/\sin T)$ and $dt = 2\nu\,d\nu$), write $x := \nu - \ell$, $M := \lfloor B_\ell - \ell \rfloor$, $r := B_\ell - \ell - M \in [0, 1)$.   On each full unit interval $x \in [k, k+1]$ ($1 \le k \le M - 1$), we have $\int_0^1 2(\ell + k + u)(\frac{1}{2} - u)\,du = -\frac{1}{6}$ (the $O(\ell + k)$ term has mean zero). On the initial interval $x \in [0, \min(1, B_\ell - \ell)]$,
  $$\int_0^{\min(1, B_\ell-\ell)} 2(\ell + u)\!\left(-\left(u - \tfrac{1}{2}\right)_+\right) du \ge -\frac{\ell}{4} - \frac{5}{24},$$
  and when $M \ge 1$ the terminal piece contributes
  $$\int_0^r 2(\ell + M + u)\!\left(\tfrac{1}{2} - u\right) du = (\ell + M)r(1-r) + \frac{r^2}{2} - \frac{2r^3}{3} \ge -\frac{1}{6}.$$
  Hence each sector $\ell$ contributes at least $-\frac{\ell}{4} - \frac{M}{6} - \frac{5}{24} \ge -\frac{B_\ell}{4} - \frac{5}{24} \ge -\frac{\Lambda}{4} - \frac{5}{24}$, summing with multiplicity $2\ell + 1$ over $1 \le \ell \le \lfloor \Lambda \rfloor$ to $-O(\lambda^{3/2})$.
- *Untrapped interior* $\mathcal{R}_{\mathrm{untr}} := \{(\ell, t) : t_0 \le t \le \lambda,\; \epsilon\nu \le \ell \le (1-\epsilon)\nu\sin T\}$. Here $\ell + 1 < \nu\sin T$, so Corollary \ref{cor:pointwise}(4) eq. $(2.21)$ with $-\partial_a\Phi > \frac{1}{2}$ (giving $\Phi(\nu, b_\ell; T) + \frac{1}{2} + \frac{b_\ell - \ell}{2} > \Phi(\nu, a_\ell; T) + \frac{3}{4}$) and $\delta_{\mathrm{ub}}(\ell) \le C_{\epsilon, T}/\nu$ yields $n_N(\ell, T, t) \ge \lfloor \Phi(\nu, a_\ell; T) + \frac{3}{4} - C_{\epsilon, T}/\nu \rfloor$. By $(2.15)$ and van der Corput + Vaaler, the pointwise excess at each $t \in [t_0, \lambda]$ is at least $\frac{(1 - \epsilon)^2 \sin^2 T - \epsilon^2}{4}\,t - O_{\epsilon, T}(t^{5/6})$, integrating over $[t_0, \lambda]$ to at least $\frac{(1 - \epsilon)^2 \sin^2 T - \epsilon^2}{8}\,\lambda^2 - O_{\epsilon, T}(\lambda^{11/6})$.
- *Transition strips* $\mathcal{R}_{\mathrm{strip}}$ (all remaining $(\ell, t)$, namely $t < t_0$, $0 \le \ell < \epsilon\nu$, or $(1-\epsilon)\nu\sin T < \ell < \nu\sin T$). By Corollary \ref{cor:pointwise}(4) directly, $n_N(\ell, T, t) \ge \Phi(\nu, a_\ell; T) - 1$ for every $\ell \ge 0$ and $t \ge 0$ (using $n_N(0, T, t) \ge \lfloor \nu T/\pi \rfloor \ge \Phi(\nu, \frac{1}{2}; T) - 1$ and, for $1 \le \ell < \nu$, $\Phi(\nu, b_\ell; T) + \frac{b_\ell - \ell}{2} \ge \Phi(\nu, a_\ell; T)$). Summing $-(2\ell + 1)$ over the two strips at each $t \in [t_0, \lambda]$ gives $\ge -(\epsilon^2 + (2\epsilon - \epsilon^2)\sin^2 T)\nu^2 - O(\nu)$, integrating over $[0, \lambda]$ to at least $-\frac{\epsilon^2 + (2\epsilon - \epsilon^2)\sin^2 T}{2}\lambda^2 - O_{\epsilon, T}(\lambda^{3/2})$.

Summing all three regions yields
$$R_1^{(N)}(B_T; \lambda) - \frac{2T - \sin 2T}{15\pi}\,\lambda^{5/2} \ge \left(\frac{(1 - \epsilon)^2 \sin^2 T - \epsilon^2}{8} - \frac{\epsilon^2 + (2\epsilon - \epsilon^2)\sin^2 T}{2}\right)\lambda^2 - O_{\epsilon, T}(\lambda^{11/6}).$$
Dividing by $\lambda^2$, taking $\liminf_{\lambda \to \infty}$, and letting $\epsilon \to 0^+$ proves item (3). $\square$

![Exact phase-derivative sandwich on $S^3$ and pointwise failure vs. Riesz-mean survival at $T = 140^\circ$.](figures/fig3_phase_and_riesz.png){width=100%}

<!-- audio-description
Two-panel figure illustrating the S^3 phase-derivative sandwich and Riesz-mean stability. Panel (a) plots four symmetric arch-shaped curves against geodesic radius r from 30 to 150 degrees for l = 3 and nu = 7, peaking at the dotted 90-degree equator line. From top to bottom, the exact Dirichlet phase derivative theta'_l(r) (solid blue) lies strictly above sqrt(nu^2 - l(l+1)/sin^2 r) (dashed green), which lies above sqrt(lambda - l(l+1)/sin^2 r) (dash-dotted orange), which in turn lies strictly above the exact Neumann phase derivative psi'_l(r) (solid red). Panel (b) compares the normalized pointwise counting excess (N_N(lambda) - W_3(lambda))/lambda (thin red sawtooth curve) against the normalized first Neumann Riesz-mean excess (R_1^(N)(lambda) - (2/5) W_3(lambda) lambda)/lambda^2 (thick blue curve) for lambda from 4 to 440 at T = 140 degrees. While the red pointwise curve repeatedly plunges below zero to about -0.19, the thick blue Riesz-mean curve stays strictly positive and converges smoothly toward the dotted boundary limit (1/8) sin^2(140 degrees) approximately +0.0517.
-->

Figure 3 highlights both sides of the $S^3$ analysis: the tight four-curve ordering of Lemma \ref{lem:sandwich} in panel (a), and the contrast at $T = 140^\circ > T_{\mathrm{asymp}}(3)$ in panel (b), where integrating the pointwise sawtooth immediately stabilizes the normalized excess around the positive boundary limit $\frac{1}{8}\sin^2 T$. We now summarize the rigorous interval-arithmetic certification of all bounded spectral regions and independent numerical cross-checks.

# Interval-Arithmetic Certification and Independent Verification {#sec.cert}

All bounded spectral regions in Theorem \ref{thm:s3} and the explicit $S^4$ trial-function witness in Corollary \ref{cor:dim}(4) are certified by the standalone C99 program `code/cert_s3_neumann.c`. Every elementary function ($\sqrt{\cdot}$, $\sqrt[3]{\cdot}$, $\sin$, $\cos$, $\arctan$, $\arccos$, $\lfloor \cdot \rfloor$) is implemented in software using only IEEE-754 double addition, subtraction, multiplication, and division under hardware SSE2 `ldmxcsr` directed rounding (`FE_UPWARD` with explicit `FTZ=0`, `DAZ=0`, exact IEEE-754 negation rules $\mathrm{RD}(x \pm y) = -\mathrm{RU}((-x) \pm (-y))$, $\mathrm{RD}(x \cdot y) = -\mathrm{RU}((-x) \cdot y)$, $\mathrm{RD}(x / y) = -\mathrm{RU}((-x) / y)$, and volatile register barriers). The certifier also enforces explicit `jumps[256]` capacity bounds, checks all output path lengths and stream writes, and verifies $N_{\mathrm{lo}} - W_{3,\mathrm{hi}}(x_{\mathrm{next}}) \ge 0$ at the right endpoint of every adaptive marching step $[x, x_{\mathrm{next}}]$ so nonnegativity holds throughout each entire step. The program is compiled without `-lm` at both `-O2` and `-O0` using
```
gcc -std=c99 -O2 -Wall -Wextra -mfpmath=sse -msse2 -mno-fma \
    -fno-fast-math -ffp-contract=off -frounding-math -fno-builtin \
    cert_s3_neumann.c -o cert_s3_neumann_O2
```
Disassembly verification via `ldd` and `objdump -d` confirms **0 `libm` links, 0 FMA instructions, 0 hardware `sqrtsd` instructions, and 0 x87 instructions** in both the `-O2` and `-O0` binaries. Running both binaries produces **byte-identical** certificate files (`0` diffs across all five files).

| Certificate | Region / Claim | Units / Steps | Min margin | Status |
|----------|----------------------|-----------------|------------------------|---------|
| `cert_constants.txt` | $T_N^*(3)$, $g' > 0$, $T_{\mathrm{asymp}}$, $S^4$ witness | 11 enclosures | $W_4 \le 0.936949$ | PASS |
| `cert_s3_neumann_failure.txt` | Failure on $[1.8709, 2.187]$ | 39 $T$-, 190 $\nu$-boxes | $F_1 \le$ $-3.32 \times 10^{-5}$ | PASS |
| `cert_s3_neumann_sub.txt` | Regime I: trial $[0.20, \pi/2]$; $(0, \pi/2]$ $\times$ $[4, 150]$; $[1.30, \pi/2]$ $\times$ $[3.75, 4]$ | 265 tiles, 27,037 steps, 58 boxes | $\ge 0.000000$ | PASS |
| `cert_s3_neumann_sup_mid.txt` | Regime II mid: $[\pi/2, T_N^*]$ $\times$ $[8.5, 300]$ | 165,230 steps, 12 boxes | $\ge 0.000000$ | PASS |
| `cert_s3_neumann_sup_low.txt` | Regime II low: $[\pi/2, T_N^*]$ $\times$ $[1, 8.5]$ | 106 tiles, 2,394 jumps | $+0.000058$ | PASS |

: Summary of the five zero-libm C99 directed-rounding interval certificates in `code/`.

An independent 50-digit `mpmath` script (`code/verify_mpmath.py`) verifies all 11 scalar constant enclosures in `cert_constants.txt`, and spot-checks the exact closed-form modulus polynomial $(2.5)$ and derivative inequalities $(2.10)$-$(2.11)$ to $< 10^{-40}$ relative error, the Regime I trial functions $u_1, u_2$, and exact Sturm-Liouville counting across interior and failure points, reporting **0 violations**. SHA-256 digests of the source code, certificates, and scripts are shipped in `code/SHA256SUMS`.

# Concluding remarks {#sec.concluding}

We have determined the sharp Neumann Pólya radius on geodesic caps of the three-sphere, $T_N^*(3) = 1.870431623056319\ldots$ radians ($107.167837868932\ldots^\circ$), proving that $N_N(B_T; \lambda) \ge \frac{2T - \sin 2T}{6\pi}\lambda^{3/2}$ holds for all $\lambda \ge 0$ if and only if $T \le T_N^*(3)$. Alongside the Dirichlet and Neumann thresholds on $S^2$ ($\pi/2$) and the Dirichlet threshold on $S^3$ ($83.192^\circ$) established in [Per26], this completes the full Dirichlet-Neumann Pólya portrait for spherical caps in dimensions two and three and reveals a clean asymmetry on $S^3$: $T_D^*(3) < \pi/2 < T_N^*(3) < T_{\mathrm{asymp}}(3)$. In higher dimensions, the universal equatorial-trapping threshold $T_{\mathrm{asymp}}(d) = \pi - \arcsin((2/3)^{1/(d-1)})$ forces $T_N^*(d) \to \frac{\pi}{2}^+$ as $d \to \infty$ and overtakes the first-eigenvalue threshold already at $d = 4$, isolating $d = 3$ as the unique dimension where the sharp Neumann Pólya radius strictly exceeds a hemisphere while remaining governed by the fundamental tone $\mu_1$.

# Code and data {#sec.code}

All source code, certificate outputs, and figure scripts accompany this paper in the `code/` directory:

- `code/cert_s3_neumann.c`: standalone zero-libm C99 directed-rounding interval certifier.
- `code/cert_constants.txt`, `code/cert_s3_neumann_failure.txt`, `code/cert_s3_neumann_sub.txt`, `code/cert_s3_neumann_sup_mid.txt`, `code/cert_s3_neumann_sup_low.txt`: byte-identical `-O0` / `-O2` certificate transcripts.
- `code/SHA256SUMS`: SHA-256 checksums for all source, certificate, and verification files in `code/`.
- `code/verify_mpmath.py`: independent 50-digit `mpmath` verification and spot-check script (`0` violations).
- `code/generate_figures.py`: script reproducing Figures 1-3 in `figures/`.

Running `code/build_certs.sh` and `code/run_verify_mpmath.py` reproduces the full `-O0` and `-O2` certificate suite, disassembly checks, and 50-digit cross-checks from scratch. The code and data are archived at https://github.com/mik-tf/neumann-spherical-caps-polya (DOI: 10.5281/zenodo.25645528).

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

- **[AB95]** M. S. Ashbaugh and R. D. Benguria, *Sharp upper bound to the first nonzero Neumann eigenvalue for bounded domains in spaces of constant curvature*, J. London Math. Soc. (2) **52** (1995), no. 2, 402-416, doi:10.1112/jlms/52.2.402.
- **[Bag90]** F. E. Baginski, *Ordering the zeroes of Legendre functions $P_\nu^m(z_0)$ when considered as a function of $\nu$*, J. Math. Anal. Appl. **147** (1990), no. 1, 296-308, doi:10.1016/0022-247X(90)90400-A.
- **[BB80]** P. Bérard and G. Besson, *Spectres et groupes cristallographiques. II : domaines sphériques*, Ann. Inst. Fourier **30** (1980), no. 3, 237-248, doi:10.5802/aif.800.
- **[BLMN25]** D. Bucur, R. S. Laugesen, E. Martinet, and M. Nahon, *Spherical caps do not always maximize Neumann eigenvalues on the sphere*, arXiv:2503.15385 (2025).
- **[BLPS23]** D. Buoso, P. Luzzini, L. Provenzano, and J. Stubbe, *Semiclassical estimates for eigenvalue means of Laplacians on spheres*, J. Geom. Anal. **33** (2023), no. 9, Art. 280, doi:10.1007/s12220-023-01326-6.
- **[Col22]** N. Coleman, *Pólya's eigenvalue conjecture is false for spheres*, arXiv:2209.12671 (2022).
- **[DZ26]** G. Dai and L. Zhao, *Pólya's conjecture for hyperbolic balls and Berezin-Li-Yau type inequalities*, arXiv:2611.13910 (2026).
- **[FLPS23]** N. Filonov, M. Levitin, I. Polterovich, and D. A. Sher, *Pólya's conjecture for Euclidean balls*, Invent. Math. **234** (2023), no. 1, 129-169, doi:10.1007/s00222-023-01198-1.
- **[FLPS26]** N. Filonov, M. Levitin, I. Polterovich, and D. A. Sher, *Pólya's conjecture for higher-dimensional Neumann balls*, arXiv:2607.29305 (2026).
- **[FMS25]** P. Freitas, J. Mao, and I. Salavessa, *Pólya-type inequalities on spheres and hemispheres*, Ann. Inst. Fourier **75** (2025), no. 3, 979-1051, doi:10.5802/aif.3657.
- **[GK91]** S. W. Graham and G. Kolesnik, *Van der Corput's Method of Exponential Sums*, London Math. Soc. Lecture Note Ser. **126**, Cambridge Univ. Press, 1991, doi:10.1017/CBO9780511661976.
- **[IL19]** A. Ilyin and A. Laptev, *Berezin-Li-Yau inequalities on domains on the sphere*, J. Math. Anal. Appl. **473** (2019), no. 2, 1253-1269, doi:10.1016/j.jmaa.2019.01.020.
- **[LL23]** J. J. Langford and R. S. Laugesen, *Maximizers beyond the hemisphere for the second Neumann eigenvalue*, Math. Ann. **386** (2023), no. 3-4, 2255-2281, doi:10.1007/s00208-022-02455-z.
- **[Li26]** Y. Li, *Pólya's conjecture for the Neumann eigenvalues on Euclidean balls*, arXiv:2607.25958 (2026).
- **[Olv97]** F. W. J. Olver, *Asymptotics and Special Functions*, AKP Classics, A K Peters, Wellesley, MA, 1997 (reprint of the 1974 Academic Press ed.), doi:10.1201/9781439864548.
- **[Per26]** M. Perreault, *The Sharp Pólya Radius for Geodesic Caps: Dirichlet and Neumann on the Two-Sphere, Dirichlet on the Three-Sphere*, v1.0.1, Zenodo (2026), doi:10.5281/zenodo.25571365.
- **[Vaa85]** J. D. Vaaler, *Some extremal functions in Fourier analysis*, Bull. Amer. Math. Soc. **12** (1985), no. 2, 183-216, doi:10.1090/S0273-0979-1985-15349-2.
