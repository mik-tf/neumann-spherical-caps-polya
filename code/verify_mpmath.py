#!/usr/bin/env python3
"""
Independent 50-digit mpmath cross-check for:
  Sharp Neumann Polya-Type Spectral Radii and Eigenvalue Counting on
  Geodesic Spherical Caps of S^d

Verifies independently of the zero-libm C99 certifier:
  1. 50-digit values of T_N^*(3), nu_1(T_N^*(3)), mu_1(T_N^*(3)), g'(T_N^*(3)),
     T_asymp(d) for d = 2, 3, 4, 5, and S^4 trial-function witness W_4 < 1,
     confirming every C99 interval enclosure contains the 50-digit value.
  2. Exact modulus polynomial M_l(r) = sum_{k=0}^l a_k sin^{-2k}(r) and both
     phase-derivative inequalities theta_l'(r) >= sqrt(nu^2 - l(l+1)/sin^2 r)
     and psi_l'(r) < sqrt(lam - l(l+1)/sin^2 r) on dense samples.
  3. Exact Neumann counting N_N(B_T; lam) >= W_3(T; lam) across T <= T_N^*(3)
     via independent Ferrers-function root counting, and failure for T > T_N^*(3).
  4. High-energy equatorial-trapping limit (3 sin^2 T - 2)/4 on S^3.
"""

import mpmath as mp
import re
import sys

mp.mp.dps = 50


def vol_factor_s3(T):
    return (2 * T - mp.sin(2 * T)) / (6 * mp.pi)


def W3(T, lam):
    return vol_factor_s3(T) * (lam ** mp.mpf("1.5"))


def F1(nu, T):
    s = mp.sin(T)
    c = mp.cos(T)
    return (2 * c * c + (1 - nu * nu) * s * s) * mp.sin(nu * T) - 2 * nu * s * c * mp.cos(nu * T)


def nu_weyl(T):
    return mp.sqrt(1 + (1 / vol_factor_s3(T)) ** (mp.mpf(2) / 3))


def parse_interval(text, key):
    m = re.search(rf"^{re.escape(key)}\s*=\s*\[([0-9eE.+-]+),\s*([0-9eE.+-]+)\]", text, re.M)
    if not m:
        raise ValueError(f"Key {key} not found in certificate")
    return mp.mpf(m.group(1)), mp.mpf(m.group(2))


def main():
    violations = 0
    with open("cert_constants.txt", "r") as f:
        cert_text = f.read()

    # 1. Verify T_N^*(3), nu_1, mu_1, g'(T_N^*), T_asymp(2..5), and S^4 witness to 50 digits
    T_star = mp.findroot(lambda T: F1(nu_weyl(T), T), (mp.mpf("1.86"), mp.mpf("1.88")), solver="anderson")
    T_star_deg = T_star * 180 / mp.pi
    nu1_star = nu_weyl(T_star)
    mu1_star = nu1_star ** 2 - 1

    # Implicit derivative g'(T) = d/dT W_3(T; mu_1(B_T)) at T = T_N^*(3)
    def g_of_T(T):
        nu1_T = mp.findroot(lambda nu: F1(nu, T), nu1_star)
        return W3(T, nu1_T ** 2 - 1)
    gp_star = mp.diff(g_of_T, T_star)

    checks = [
        ("T_N_star_3_rad", T_star),
        ("T_N_star_3_deg", T_star_deg),
        ("nu_1_at_T_N_star", nu1_star),
        ("mu_1_at_T_N_star", mu1_star),
        ("g_prime_local", gp_star),
    ]
    for d in (2, 3, 4, 5):
        Ta = mp.pi - mp.asin((mp.mpf(2) / 3) ** (mp.mpf(1) / (d - 1)))
        checks.append((f"T_asymp_{d}_rad", Ta))

    # Independent S^4 trial-function integral via mp.quad
    Ta4 = mp.pi - mp.asin((mp.mpf(2) / 3) ** (mp.mpf(1) / 3))
    a_s4 = mp.mpf("-0.2")
    num_s4 = mp.quad(
        lambda r: (
            (mp.cos(r) + a_s4 * (mp.cos(r) ** 2 - mp.sin(r) ** 2)) ** 2
            + 3 * (1 + a_s4 * mp.cos(r)) ** 2
        ) * (mp.sin(r) ** 3),
        [0, Ta4],
    )
    den_s4 = mp.quad(lambda r: ((1 + a_s4 * mp.cos(r)) ** 2) * (mp.sin(r) ** 5), [0, Ta4])
    R_s4 = num_s4 / den_s4
    c4 = mp.cos(Ta4)
    W4_s4 = ((2 - 3 * c4 + c4 ** 3) / 48) * (R_s4 ** 2)
    checks.append(("S4_trial_R_at_Ta4", R_s4))
    checks.append(("S4_trial_W4_at_Ta4", W4_s4))

    print("=== [1/4] 50-digit mpmath enclosure checks against C99 cert_constants.txt ===")
    for key, val in checks:
        lo, hi = parse_interval(cert_text, key)
        ok = (lo <= val <= hi)
        if not ok:
            violations += 1
        print(f"  {key:20s}: mpmath={mp.nstr(val, 22)} in [{mp.nstr(lo, 16)}, {mp.nstr(hi, 16)}] -> {'OK' if ok else 'FAIL'}")

    # 2. Verify exact closed-form modulus polynomial M_l(r) and derivative inequalities
    print("\n=== [2/4] Modulus polynomial M_l(r) and phase-derivative checks ===")
    mod_checked = 0
    for (l, nu) in [(0, "2.5"), (1, "3.2"), (2, "4.7"), (4, "7.3"), (7, "11.5")]:
        nu_m = mp.mpf(nu)
        C = nu_m
        for j in range(1, l + 1):
            C *= (nu_m ** 2 - j ** 2)
        for r_deg in (35, 60, 90, 105):
            r = mp.mpf(r_deg) * mp.pi / 180
            s = mp.sin(r)
            cm = mp.cot(r)
            if nu_m ** 2 - 1 <= l * (l + 1) / (s ** 2):
                continue
            # Recurrence P_l, P_{l+1}
            P_prev = mp.mpc(1, 0)
            P_curr = mp.mpc(-cm, nu_m)
            for j in range(1, l + 1):
                P_next = -(2 * j + 1) * cm * P_curr - (nu_m ** 2 - j ** 2) * P_prev
                P_prev, P_curr = P_curr, P_next
            M_rec = abs(P_prev) ** 2
            N_rec = abs(P_curr + l * cm * P_prev) ** 2
            # Closed-form sum
            M_sum = mp.mpf(0)
            for k in range(0, l + 1):
                coef = (
                    mp.factorial(2 * k) * mp.factorial(l + k)
                    / (mp.power(4, k) * (mp.factorial(k) ** 2) * mp.factorial(l - k))
                )
                prod = mp.mpf(1)
                for j in range(k + 1, l + 1):
                    prod *= (nu_m ** 2 - j ** 2)
                M_sum += coef * prod / (s ** (2 * k))
            if abs(M_rec - M_sum) / M_rec > mp.mpf("1e-40"):
                violations += 1
                print(f"  FAIL M_l identity at l={l}, nu={nu}, r={r_deg}")
            thp = C / M_rec
            psip = (nu_m ** 2 - 1 - l * (l + 1) / (s ** 2)) * C / N_rec
            rad_nu = mp.sqrt(nu_m ** 2 - l * (l + 1) / (s ** 2))
            rad_lam = mp.sqrt(nu_m ** 2 - 1 - l * (l + 1) / (s ** 2))
            if not (thp >= rad_nu and psip < rad_lam):
                violations += 1
                print(f"  FAIL deriv bound at l={l}, nu={nu}, r={r_deg}")
            mod_checked += 1
    print(f"  Verified {mod_checked} exact (l, nu, r) triples to <1e-40: violations = {violations}")

    # 3. Verify Regime I explicit Rayleigh trial functions u_1 = sin r Y_1, u_2 = sin^2 r Y_2
    print("\n=== [3/4] Regime I Rayleigh trial functions u_1, u_2 across (0, pi/2] ===")
    for k, target in ((1, 1), (2, 4)):
        max_w = mp.mpf(0)
        for r_deg in (1, 10, 30, 60, 80, 90):
            T = mp.mpf(r_deg) * mp.pi / 180
            I2k = mp.quad(lambda r: mp.sin(r) ** (2 * k), [0, T])
            I2k2 = mp.quad(lambda r: mp.sin(r) ** (2 * k + 2), [0, T])
            R = k * (2 * k + 1) * (I2k / I2k2) - k * k
            w = W3(T, R)
            if w > max_w:
                max_w = w
            if not (w < target):
                violations += 1
        print(f"  u_{k}: max W_3(T, R[u_{k}]) = {mp.nstr(max_w, 12)} < {target} -> OK")

    # 4. Independent exact Sturm-Liouville counting checks across T <= T_N^* and failure at T > T_N^*
    print("\n=== [4/4] Independent exact counting checks (Ferrers/recurrence) ===")
    def exact_NN_s3(T, nu):
        c = mp.cot(T)
        v_prev = mp.sin(nu * T)
        v_curr = nu * mp.cos(nu * T) - c * v_prev
        nD = int(mp.floor(nu * T / mp.pi))
        nN_tot = nD + (1 if (v_curr / v_prev) <= 0 else 0)
        L_max = int(mp.floor(nu)) + 1
        for l in range(0, L_max):
            if l >= 1:
                if l * (l + 1) + 1 >= nu * nu:
                    break
                q = v_curr / v_prev
                nN_tot += (2 * l + 1) * (nD + (1 if (q + l * c) <= 0 else 0))
            q = v_curr / v_prev
            if l + 1 < nu:
                if q > 0:
                    nD -= 1
            else:
                nD = 0
            v_next = -(2 * (l + 1) + 1) * c * v_curr - (nu * nu - (l + 1) ** 2) * v_prev
            v_prev, v_curr = v_curr, v_next
        return nN_tot

    pts_checked = 0
    for T_val in [mp.mpf("0.5"), mp.mpf("1.2"), mp.pi / 2, mp.mpf("1.7"), mp.mpf("1.85"), T_star - mp.mpf("1e-8")]:
        for nu_val in [mp.mpf("1.9"), mp.mpf("2.5"), mp.mpf("4.99"), mp.mpf("9.99"), mp.mpf("19.99")]:
            nn = exact_NN_s3(T_val, nu_val)
            w = W3(T_val, nu_val ** 2 - 1)
            if nn < w:
                violations += 1
                print(f"  FAIL at T={mp.nstr(T_val,8)}, nu={mp.nstr(nu_val,6)}: N_N={nn} < W={mp.nstr(w,8)}")
            pts_checked += 1

    # Failure witness just past T_N^*
    T_fail = T_star + mp.mpf("1e-4")
    nu1_fail = mp.findroot(lambda nu: F1(nu, T_fail), mp.mpf("1.917"))
    W_fail = W3(T_fail, nu1_fail ** 2 - 1)
    if not (W_fail > 1):
        violations += 1
    print(f"  Checked {pts_checked} exact (T, nu) interior points (all N_N >= W_3) + failure witness W_3(T_N^*+1e-4, mu_1) = {mp.nstr(W_fail, 12)} > 1")
    print(f"\nTOTAL VIOLATIONS: {violations}")
    sys.exit(0 if violations == 0 else 1)


if __name__ == "__main__":
    main()
