#!/usr/bin/env python3
"""
Generate publication-grade PNG figures (300 DPI) for:
  Sharp Neumann Polya-Type Spectral Radii and Eigenvalue Counting on
  Geodesic Spherical Caps of S^d
"""

import os
import math
import numpy as np
import mpmath as mp
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10.5,
    "axes.titlesize": 11.5,
    "axes.labelsize": 10.5,
    "legend.fontsize": 9.0,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "figure.dpi": 300,
})

FIG_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def W3(T, lam):
    return (2.0 * T - np.sin(2.0 * T)) / (6.0 * np.pi) * (lam ** 1.5)


def F1_s3(nu, T):
    s = np.sin(T)
    c = np.cos(T)
    return (2.0 * c * c + (1.0 - nu * nu) * s * s) * np.sin(nu * T) - 2.0 * nu * s * c * np.cos(nu * T)


def mu1_s3(T):
    if T < 0.08:
        # Small-T Bessel limit j'_{3/2, 1} = 2.0815759778
        return (2.0815759778 / T) ** 2
    if abs(T - np.pi / 2) < 1e-9:
        return 3.0
    # Scan bracket
    lo = 1.75
    hi = max(2.5, 2.5 / T + 2.0)
    nus = np.linspace(lo, hi, 400)
    vals = [F1_s3(x, T) for x in nus]
    for i in range(len(nus) - 1):
        if vals[i] * vals[i + 1] <= 0:
            r = brentq(lambda x: F1_s3(x, T), nus[i], nus[i + 1], xtol=1e-13)
            return r * r - 1.0
    raise RuntimeError(f"Root not found at T={T}")


def exact_NN_s3_mp(T, nu):
    mp.mp.dps = max(45, int(nu * 1.15) + 25)
    Tm = mp.mpf(T)
    nm = mp.mpf(nu)
    c = mp.cot(Tm)
    v_prev = mp.sin(nm * Tm)
    v_curr = nm * mp.cos(nm * Tm) - c * v_prev
    nD = int(mp.floor(nm * Tm / mp.pi))
    nN_tot = nD + (1 if (v_curr / v_prev) <= 0 else 0)
    L_max = int(mp.floor(nm)) + 1
    for l in range(0, L_max):
        if l >= 1:
            if l * (l + 1) + 1 >= nm * nm:
                break
            q = v_curr / v_prev
            nN_tot += (2 * l + 1) * (nD + (1 if (q + l * c) <= 0 else 0))
        q = v_curr / v_prev
        if l + 1 < nm:
            if q > 0:
                nD -= 1
        else:
            nD = 0
        v_next = -(2 * (l + 1) + 1) * c * v_curr - (nm * nm - (l + 1) ** 2) * v_prev
        v_prev, v_curr = v_curr, v_next
    return nN_tot


def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.4))

    # Left panel: W_3(T; mu_1(B_T)) across T in (0, 180 deg)
    degs = np.linspace(2.0, 178.0, 260)
    Ts = np.deg2rad(degs)
    W_vals = [W3(T, mu1_s3(T)) for T in Ts]

    T_D = 83.192344
    T_N = 107.167838
    T_as = np.rad2deg(np.arccos(-1.0 / np.sqrt(3.0)))  # 125.264390

    ax1.axvspan(0, T_D, color="#d9f0d3", alpha=0.45, label="Dirichlet & Neumann Pólya")
    ax1.axvspan(T_D, T_N, color="#cce5ff", alpha=0.45, label="Neumann Pólya only")
    ax1.axvspan(T_N, T_as, color="#fff0cc", alpha=0.55, label="Low-energy failure only")
    ax1.axvspan(T_as, 180, color="#f8d7da", alpha=0.55, label="High-energy equatorial failure")

    ax1.plot(degs, W_vals, color="#0b3d91", lw=2.2, label=r"$W_3(T;\,\mu_1(B_T))$")
    ax1.axhline(1.0, color="#222222", ls="--", lw=1.1)
    ax1.axvline(90.0, color="#555555", ls=":", lw=1.1)
    ax1.axvline(T_N, color="#b2182b", ls="-.", lw=1.4)
    ax1.axvline(T_as, color="#762a83", ls=":", lw=1.4)

    ax1.plot([90.0, T_N], [np.sqrt(3) / 2, 1.0], "o", color="#b2182b", ms=5.5, zorder=5)
    ax1.annotate(r"Hemisphere $90^\circ$" + "\n" + r"($\sqrt{3}/2 \approx 0.866$)",
                 xy=(90.0, 0.866), xytext=(38, 1.18),
                 arrowprops=dict(arrowstyle="->", color="#444444", lw=0.9), fontsize=8.8)
    ax1.annotate(r"$T_N^*(3) \approx 107.17^\circ$",
                 xy=(T_N, 1.0), xytext=(129.5, 0.56),
                 arrowprops=dict(arrowstyle="->", color="#b2182b", lw=1.0),
                 fontsize=9.2, fontweight="bold", color="#b2182b")
    ax1.annotate(r"$T_{\mathrm{asymp}}(3) \approx 125.26^\circ$",
                 xy=(T_as, 1.20), xytext=(131, 0.82),
                 arrowprops=dict(arrowstyle="->", color="#762a83", lw=1.0),
                 fontsize=8.8, color="#762a83")

    ax1.set_xlim(0, 180)
    ax1.set_ylim(0.50, 1.82)
    ax1.set_xlabel(r"Geodesic cap radius $T$ (degrees)")
    ax1.set_ylabel(r"Weyl ratio $W_3(T;\,\mu_1(B_T))$")
    ax1.set_title(r"(a) Sharp Neumann Pólya radius on $S^3$")
    ax1.legend(loc="upper left", framealpha=0.92, fontsize=8.0)

    # Right panel: (N_N - W_3) / lambda vs nu at resonances K + 1 - 0.01 for T = 60, 90, 107.17, 120, 135 deg
    Ks = np.arange(4, 56, 2)
    curves = [
        (60.0, "#1b7837", "-", r"$T=60^\circ$ (sub-hemisphere)"),
        (90.0, "#444444", "--", r"$T=90^\circ$ (hemisphere)"),
        (T_N, "#0b3d91", "-", r"$T=T_N^*(3)\approx 107.17^\circ$"),
        (120.0, "#e08214", "-.", r"$T=120^\circ$ ($< T_{\mathrm{asymp}}$)"),
        (135.0, "#b2182b", "-", r"$T=135^\circ$ ($> T_{\mathrm{asymp}}$)"),
    ]
    for deg, col, ls, lab in curves:
        T = np.deg2rad(deg)
        ys = []
        for K in Ks:
            # Sample 3 offsets just below K+1 to capture the resonant dip
            best = 1e9
            for off in (-0.002, -0.05, -0.15):
                nu = K + 1.0 + off
                lam = nu * nu - 1.0
                nn = exact_NN_s3_mp(T, nu)
                val = (nn - W3(T, lam)) / lam
                if val < best:
                    best = val
            ys.append(best)
        ax2.plot(Ks + 1, ys, color=col, ls=ls, lw=1.8, label=lab)

    # Asymptotic limit horizontal ticks on right edge
    ax2.axhline(0.0, color="#000000", lw=1.0)
    ax2.axhline((3 * np.sin(np.deg2rad(135.0)) ** 2 - 2) / 4.0, color="#b2182b", ls=":", lw=1.1, alpha=0.8)
    ax2.annotate(r"$\frac{3\sin^2(135^\circ)-2}{4} = -\frac{1}{8}$",
                 xy=(40, -0.125), xytext=(22, -0.165), fontsize=8.5, color="#b2182b")

    ax2.set_xlim(5, 56)
    ax2.set_ylim(-0.19, 0.48)
    ax2.set_xlabel(r"Spectral parameter $\nu = \sqrt{\lambda + 1}$ (resonant shells)")
    ax2.set_ylabel(r"Normalized excess $(N_N(B_T;\lambda)-W_3(T;\lambda))/\lambda$")
    ax2.set_title(r"(b) High-energy equatorial trapping on $S^3$")
    ax2.legend(loc="upper right", framealpha=0.95, fontsize=7.8)

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "fig1_s3_phase_diagram.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out}")


def make_fig2():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))

    dims = np.arange(2, 13)
    T_asymp_deg = [np.rad2deg(np.pi - np.arcsin((2.0 / 3.0) ** (1.0 / (d - 1)))) for d in dims]
    # Exact T_1^*(d) for d = 2, 3, 4 (does not exist for d >= 5!)
    T1_dims = [2, 3, 4]
    T1_degs = [90.0, 107.167838, 125.137418]

    ax1.plot(dims, T_asymp_deg, "o-", color="#762a83", lw=2.0, ms=6.0,
             label=r"$T_{\mathrm{asymp}}(d) = \pi - \arcsin((2/3)^{1/(d-1)})$")
    ax1.plot(T1_dims, T1_degs, "s--", color="#b2182b", lw=2.0, ms=7.0,
             label=r"$T_1^*(d)$ (first eigenvalue $\mu_1$)")
    ax1.axhline(90.0, color="#444444", ls=":", lw=1.2, label=r"Hemisphere $\pi/2 = 90^\circ$")

    ax1.fill_between(dims, 90.0, T_asymp_deg, color="#e7d4e8", alpha=0.35,
                     label=r"Permitted range for $T_N^*(d)$")
    ax1.plot([2, 3], [90.0, 107.167838], "D", color="#0b3d91", ms=8.0, zorder=6,
             label=r"Exact $T_N^*(d)$ ($d=2$ [Per26], $d=3$ Thm. 1)")

    ax1.annotate("Crossover at $d=4$:\n$T_{\\mathrm{asymp}}(4) < T_1^*(4)$",
                 xy=(4.06, 119.35), xytext=(4.85, 121.8),
                 arrowprops=dict(arrowstyle="->", color="#333333", lw=1.0),
                 fontsize=8.4, fontweight="bold")
    ax1.annotate("Unique super-hemispherical\n$\\mu_1$-governed dimension ($d=3$)",
                 xy=(3, 107.17), xytext=(5.0, 94.5),
                 arrowprops=dict(arrowstyle="->", color="#0b3d91", lw=1.0),
                 fontsize=8.5, color="#0b3d91")
    ax1.annotate(r"For $d \geq 5$, $T_1^*(d)$" + "\ndoes not exist",
                 xy=(5.0, 115.36), xytext=(8.2, 114.5),
                 fontsize=8.5, color="#b2182b")

    ax1.set_xlim(1.6, 12.4)
    ax1.set_ylim(85, 148)
    ax1.set_xticks(dims)
    ax1.set_xlabel(r"Sphere dimension $d$")
    ax1.set_ylabel(r"Critical cap radius (degrees)")
    ax1.set_title(r"(a) Dimensional phase transition across $S^d$")
    ax1.legend(loc="upper right", framealpha=0.94, fontsize=7.6)

    # Right panel: Full-sphere first-eigenvalue Weyl ratio W_d(pi; d) = 2 d^{d/2} / d!
    W_full = [2.0 * (d ** (d / 2.0)) / math.factorial(d) for d in dims]
    W_hemi = [(d ** (d / 2.0)) / math.factorial(d) for d in dims]

    ax2.semilogy(dims, W_full, "o-", color="#b2182b", lw=2.0, ms=6.0,
                 label=r"Full sphere $W_d(\pi; d) = 2 d^{d/2}/d!$")
    ax2.semilogy(dims, W_hemi, "s--", color="#0b3d91", lw=1.8, ms=5.5,
                 label=r"Hemisphere $W_d(\pi/2; d) = d^{d/2}/d!$")
    ax2.axhline(1.0, color="#111111", ls="--", lw=1.2, label=r"Pólya threshold $W_d = 1$")
    ax2.axvspan(4.5, 12.5, color="#f2f2f2", alpha=0.6)
    ax2.text(6.1, 1.35, r"$d \geq 5$: $\mu_1$ never violates Pólya!", fontsize=9.0,
             fontweight="bold", color="#333333")

    ax2.set_xlim(1.6, 12.4)
    ax2.set_ylim(1e-3, 4.0)
    ax2.set_xticks(dims)
    ax2.set_xlabel(r"Sphere dimension $d$")
    ax2.set_ylabel(r"Weyl ratio at $\lambda = d$ (log scale)")
    ax2.set_title(r"(b) Super-exponential decay of $W_d(\pi;\,\mu_1)$")
    ax2.legend(loc="lower left", framealpha=0.92, fontsize=8.2)

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "fig2_dimensional_transition.png")
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"Saved {out}")


def make_fig3():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.7))

    # Left panel: Phase-derivative sandwich for l = 3, nu = 7.0 on S^3!
    l = 3
    nu = 7.0
    C = nu
    for j in range(1, l + 1):
        C *= (nu * nu - j * j)
    r_turn = np.arcsin(np.sqrt(l * (l + 1)) / np.sqrt(nu * nu - 1.0))
    rs = np.linspace(r_turn + 0.002, np.pi - r_turn - 0.002, 220)
    thp_list, rad_nu_list, rad_lam_list, psip_list = [], [], [], []
    for r in rs:
        s = np.sin(r)
        c = np.cos(r) / s
        P_prev = 1.0 + 0.0j
        P_curr = -c + 1.0j * nu
        for j in range(1, l + 1):
            P_next = -(2 * j + 1) * c * P_curr - (nu * nu - j * j) * P_prev
            P_prev, P_curr = P_curr, P_next
        Ml = abs(P_prev) ** 2
        Nl = abs(P_curr + l * c * P_prev) ** 2
        thp_list.append(C / Ml)
        psip_list.append((nu * nu - 1.0 - l * (l + 1) / (s * s)) * C / Nl)
        rad_nu_list.append(np.sqrt(nu * nu - l * (l + 1) / (s * s)))
        rad_lam_list.append(np.sqrt(max(0.0, nu * nu - 1.0 - l * (l + 1) / (s * s))))

    r_degs = np.rad2deg(rs)
    ax1.plot(r_degs, thp_list, color="#0b3d91", lw=2.0, label=r"$\vartheta_\ell'(r) = C_{\nu,\ell}/M_\ell(r)$")
    ax1.plot(r_degs, rad_nu_list, color="#1b7837", ls="--", lw=1.7,
             label=r"$\sqrt{\nu^2 - \ell(\ell+1)/\sin^2 r}$")
    ax1.plot(r_degs, rad_lam_list, color="#e08214", ls="-.", lw=1.7,
             label=r"$\sqrt{\lambda - \ell(\ell+1)/\sin^2 r}$")
    ax1.plot(r_degs, psip_list, color="#b2182b", lw=2.0,
             label=r"$\psi_\ell'(r) = (\lambda - \ell(\ell+1)/\sin^2 r)C_{\nu,\ell}/N_\ell(r)$")
    ax1.axvline(90.0, color="#666666", ls=":", lw=1.0)
    ax1.set_xlabel(r"Geodesic radius $r$ (degrees)")
    ax1.set_ylabel(r"Phase derivative")
    ax1.set_title(r"(a) Exact phase-derivative sandwich on $S^3$ ($\ell=3, \nu=7$)")
    ax1.legend(loc="lower center", framealpha=0.92, fontsize=8.0)

    # Right panel: Pointwise counting failure vs Riesz-mean R_1^(N) survival at T = 140 deg!
    T = np.deg2rad(140.0)
    # Compute exact Neumann eigenvalues of B_T (T=140 deg) up to nu = 18!
    def neumann_s3_val(l_val, nu_val, T_val):
        c = np.cos(T_val) / np.sin(T_val)
        vp = np.sin(nu_val * T_val)
        vc = nu_val * np.cos(nu_val * T_val) - c * vp
        if l_val == 0:
            return vc
        for j in range(1, l_val + 1):
            vn = -(2 * j + 1) * c * vc - (nu_val * nu_val - j * j) * vp
            vp, vc = vc, vn
            m = max(abs(vp), abs(vc))
            if m > 1e100 or (0 < m < 1e-100):
                vp /= m
                vc /= m
        return vc + l_val * c * vp

    eigs = [(0.0, 1)]
    nu_max = 22.0
    for l_val in range(0, int(nu_max) + 1):
        ns = 1.001 if l_val == 0 else np.sqrt(l_val * (l_val + 1) + 1.0)
        if ns >= nu_max:
            break
        grid = np.linspace(ns, nu_max, int((nu_max - ns) * 45) + 120)
        vals = [neumann_s3_val(l_val, x, T) for x in grid]
        for i in range(len(grid) - 1):
            if vals[i] * vals[i + 1] < 0:
                r = brentq(lambda x: neumann_s3_val(l_val, x, T), grid[i], grid[i + 1], xtol=1e-11)
                eigs.append((r * r - 1.0, 2 * l_val + 1))
    eigs.sort()

    lam_grid = np.linspace(4.0, 440.0, 900)
    pt_excess = []
    riesz_excess = []
    for lam in lam_grid:
        cnt = 0
        r1 = 0.0
        for ev, m in eigs:
            if ev <= lam:
                cnt += m
                r1 += m * (lam - ev)
            else:
                break
        w = W3(T, lam)
        pt_excess.append((cnt - w) / lam)
        riesz_excess.append((r1 - 0.4 * w * lam) / (lam * lam))

    ax2.plot(lam_grid, pt_excess, color="#b2182b", lw=1.2, alpha=0.85,
             label=r"Pointwise $(N_N(\lambda)-W_3(\lambda))/\lambda$")
    ax2.plot(lam_grid, riesz_excess, color="#0b3d91", lw=2.2,
             label=r"Riesz mean $(R_1^{(N)}(\lambda)-\frac{2}{5}W_3(\lambda)\lambda)/\lambda^2$")
    ax2.axhline(0.0, color="#000000", lw=1.0)
    ax2.axhline(0.125 * (np.sin(T) ** 2), color="#0b3d91", ls=":", lw=1.1,
                label=r"Boundary limit $\frac{1}{8}\sin^2(140^\circ) \approx +0.0517$")
    ax2.set_xlim(4, 440)
    ax2.set_ylim(-0.22, 0.25)
    ax2.set_xlabel(r"Spectral parameter $\lambda$")
    ax2.set_ylabel(r"Normalized excess")
    ax2.set_title(r"(b) Pointwise failure vs. Riesz-mean survival ($T=140^\circ$)")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=1,
               framealpha=0.96, fontsize=8.0)

    fig.tight_layout()
    out = os.path.join(FIG_DIR, "fig3_phase_and_riesz.png")
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    print("ALL 3 FIGURES GENERATED SUCCESSFULLY.")
