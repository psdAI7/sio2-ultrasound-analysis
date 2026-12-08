"""WP3 - Literature-parameterised kinetic models for TEOS hydrolysis/condensation.

No rate constant is derived from this study's end-point data. Two published rate
laws are applied to the S1-S5 compositions:

Model A: fitted here to Giesche (1994), Table 1 (29 measured first-order rate
         constants and induction times, 293-333 K):
         k = A [H2O]^a [NH3]^b exp(-Ea/RT)
Model B: Liu et al. (2004), 29Si NMR, 25 C:
         r = 7.32e-3 [TEOS][NH3]^0.457 [H2O]^0.051  (mol^-0.5 dm^1.5 min^-1)

Note: the water concentration of this study (about 18.5 mol/L) lies above the
range covered by Giesche (3-13 mol/L), so Model A is an extrapolation in water.
"""
import csv
import numpy as np
from scipy.integrate import solve_ivp
from common import *  # noqa: F401,F403
from wp1_mass_balance import batch

T_TOTAL_MIN = T_STIR_MIN + T_SONIC_MIN   # 150 min of reaction before drying


def load_giesche():
    rows = []
    with open(DATA / "giesche1994_table1.csv") as f:
        for line in f:
            if line.startswith("#") or line.startswith("water"):
                continue
            w, n, t, T, k, ti = map(float, line.split(","))
            rows.append((w, n, T, k * 1e-3, ti * 1e3))
    return np.array(rows)


def fit_power_law(d, col):
    """ln y = ln A + a ln W + b ln N - E/(R T); returns params, R2, covariance."""
    W, N, T, y = d[:, 0], d[:, 1], d[:, 2], d[:, col]
    X = np.column_stack([np.ones_like(W), np.log(W), np.log(N), -1 / (R_GAS * T)])
    Y = np.log(y)
    beta, res, *_ = np.linalg.lstsq(X, Y, rcond=None)
    pred = X @ beta
    ss_res = np.sum((Y - pred) ** 2); ss_tot = np.sum((Y - Y.mean()) ** 2)
    dof = len(Y) - X.shape[1]
    cov = ss_res / dof * np.linalg.inv(X.T @ X)
    return beta, 1 - ss_res / ss_tot, cov, np.sqrt(ss_res / dof)


def k_model_a(beta, W, N, T=T_REACTION):
    return np.exp(beta[0] + beta[1] * np.log(W) + beta[2] * np.log(N) - beta[3] / (R_GAS * T))


def k_model_b(W, N):
    return 7.32e-3 * N ** 0.457 * W ** 0.051 / 60.0   # s-1


def conversion_first_order(t_s, k, t_ind=0.0):
    return np.where(t_s > t_ind, 1 - np.exp(-k * (t_s - t_ind)), 0.0)


def consecutive(k_h, ratio, t_end_s, c0=1.0):
    """TEOS --k_h--> Si(OH)4 (monomer) --k_c--> SiO2 (particles), k_c = ratio * k_h."""
    k_c = ratio * k_h
    sol = solve_ivp(lambda t, y: [-k_h * y[0], k_h * y[0] - k_c * y[1], k_c * y[1]],
                    (0, t_end_s), [c0, 0, 0], method="LSODA", rtol=1e-9, atol=1e-12,
                    dense_output=True, t_eval=np.linspace(0, t_end_s, 600))
    return sol.t, sol.y


def order_projection(x1):
    """Fractional conversion after 2 h given conversion x1 after 1 h (same rate constant)."""
    return dict(zero=min(1.0, 2 * x1), first=1 - (1 - x1) ** 2, second=2 * x1 / (1 + x1))


def main():
    d = load_giesche()
    bk, r2k, covk, sek = fit_power_law(d, 3)
    bi, r2i, covi, sei = fit_power_law(d, 4)
    se = np.sqrt(np.diag(covk))
    print(f"Model A fit to Giesche (n={len(d)}): water order {bk[1]:.2f}±{se[1]:.2f}, NH3 order {bk[2]:.2f}±{se[2]:.2f}, "
          f"Ea {bk[3] / 1000:.1f}±{se[3] / 1000:.1f} kJ/mol, R2 {r2k:.2f}")
    print(f"Induction-time fit: water {bi[1]:.2f}, NH3 {bi[2]:.2f}, E {bi[3] / 1000:.1f} kJ/mol, R2 {r2i:.2f}")

    t_end = T_TOTAL_MIN * 60
    rows = []
    for s in SAMPLES:
        b = batch(s)
        W, N = b["c_water"], b["c_nh3"]
        kA = k_model_a(bk, W, N); kB = k_model_b(W, N)
        tind = k_model_a(bi, W, N)
        # uncertainty band on ln kA from parameter covariance
        x = np.array([1, np.log(W), np.log(N), -1 / (R_GAS * T_REACTION)])
        s_ln = np.sqrt(x @ covk @ x + sek ** 2)
        row = dict(sample=s, c_water=W, c_nh3=N, kA_s=kA, kA_lo=kA * np.exp(-1.96 * s_ln), kA_hi=kA * np.exp(1.96 * s_ln),
                   kB_s=kB, t_ind_A_s=tind, thalf_A_min=np.log(2) / kA / 60, thalf_B_min=np.log(2) / kB / 60)
        for tag, k, ti in (("A", kA, tind), ("B", kB, 0.0)):
            for tm in (60, 90, 120, 150):
                row[f"X{tag}_{tm}min"] = float(conversion_first_order(tm * 60, k, ti))
        row["mass_A_150"] = row["XA_150min"] * b["sio2_theoretical_g"]
        row["mass_B_150"] = row["XB_150min"] * b["sio2_theoretical_g"]
        row["sio2_theoretical_g"] = b["sio2_theoretical_g"]
        rows.append(row)
        print(f"{s}: kA={kA:.2e} s-1 (95% {row['kA_lo']:.1e}-{row['kA_hi']:.1e}), t1/2 {row['thalf_A_min']:.0f} min, "
              f"t_ind {tind / 60:.1f} min | kB={kB:.2e} s-1, t1/2 {row['thalf_B_min']:.0f} min | "
              f"X(150 min) A {row['XA_150min']:.3f}, B {row['XB_150min']:.3f}")
    with open(OUT / "wp3_kinetics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    with open(OUT / "wp3_fit_parameters.txt", "w") as f:
        f.write(f"Model A fit (Giesche 1994 Table 1, n={len(d)}):\n ln A = {bk[0]:.3f}, water order a = {bk[1]:.3f} +/- {se[1]:.3f},"
                f" NH3 order b = {bk[2]:.3f} +/- {se[2]:.3f}, Ea = {bk[3] / 1000:.2f} +/- {se[3] / 1000:.2f} kJ/mol, R2 = {r2k:.3f}\n")
        f.write(f"Induction time fit: ln A = {bi[0]:.3f}, a = {bi[1]:.3f}, b = {bi[2]:.3f}, E = {bi[3] / 1000:.2f} kJ/mol, R2 = {r2i:.3f}\n")
        f.write("Giesche (1994) reported orders: water 1.18, NH3 0.97, Ea 27 kJ/mol\n")

    # professor's question: yield after 2 h if 1 h gave x1, for zero/first/second order
    s5 = rows[-1]
    proj = {x1: order_projection(x1) for x1 in (0.5, 0.7, 0.9, 0.99)}
    with open(OUT / "wp3_two_hour_projection.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["X_1h", "X_2h_zero", "X_2h_first", "X_2h_second", "SiO2_cap_g_S5"])
        for x1, p in proj.items():
            w.writerow([x1, p["zero"], p["first"], p["second"], s5["sio2_theoretical_g"]])
    print("Two-hour projection (fraction):", {k: {kk: round(vv, 3) for kk, vv in v.items()} for k, v in proj.items()})

    figures(d, bk, bi, rows)
    return rows, bk, r2k


def figures(d, bk, bi, rows):
    s5 = rows[-1]; b5 = batch("S5"); cap = b5["sio2_theoretical_g"]
    t_min = np.linspace(0, 240, 600); t_s = t_min * 60

    # --- SI Fig: parity of Model A fit
    fig, ax = plt.subplots(figsize=(84 * MM, 70 * MM))
    pred = k_model_a(bk, d[:, 0], d[:, 1], d[:, 2])
    for T, c in zip((293, 313, 333), (C1, C3, C2)):
        m = d[:, 2] == T
        ax.loglog(d[m, 3], pred[m], "o", ms=3.5, color=c, label=f"{T} K")
    lim = [5e-5, 3e-2]; ax.plot(lim, lim, "k--", lw=0.7)
    ax.set_xlabel("Measured k (s$^{-1}$), Giesche 1994"); ax.set_ylabel("Fitted k (s$^{-1}$)"); ax.legend()
    save(fig, "SI2_Fig1_fit_parity")

    # --- SI Fig: concentrations vs time (consecutive model), rate, conversion
    fig, axs = plt.subplots(2, 2, figsize=(174 * MM, 120 * MM))
    for ax, (tag, k) in zip(axs[0], (("Model A", s5["kA_s"]), ("Model B", s5["kB_s"]))):
        t, y = consecutive(k, 5.0, 240 * 60, c0=b5["c_teos"])
        ax.plot(t / 60, y[0], color=C1, label="TEOS"); ax.plot(t / 60, y[1], color=C2, label="Si(OH)$_4$ intermediate")
        ax.plot(t / 60, y[2], color=C3, label="SiO$_2$ (as monomer units)")
        ax.axvspan(0, T_STIR_MIN, color="0.9", lw=0); ax.axvspan(T_STIR_MIN, T_STIR_MIN + T_SONIC_MIN, color=C2, alpha=0.08, lw=0)
        ax.set_title(f"{tag}, S5 composition (k$_c$/k$_h$ = 5)", fontsize=8)
        ax.set_xlabel("Time (min)"); ax.set_ylabel("Concentration (mol L$^{-1}$)"); ax.legend(fontsize=7)
    ax = axs[1, 0]
    for tag, k, c in (("Model A", s5["kA_s"], C1), ("Model B", s5["kB_s"], C2)):
        ax.plot(t_min, k * b5["c_teos"] * np.exp(-k * t_s) * 1e3 * 60, color=c, label=tag)
    ax.set_xlabel("Time (min)"); ax.set_ylabel("Hydrolysis rate (mmol L$^{-1}$ min$^{-1}$)"); ax.legend()
    ax = axs[1, 1]
    for tag, k, ti, c in (("Model A (with induction)", s5["kA_s"], s5["t_ind_A_s"], C1), ("Model B", s5["kB_s"], 0, C2)):
        ax.plot(t_min, conversion_first_order(t_s, k, ti), color=c, label=tag)
    ax.fill_between(t_min, conversion_first_order(t_s, s5["kA_lo"], s5["t_ind_A_s"]),
                    conversion_first_order(t_s, s5["kA_hi"], s5["t_ind_A_s"]), color=C1, alpha=0.15, lw=0, label="Model A 95% band")
    ax.axvline(T_STIR_MIN + T_SONIC_MIN, ls=":", color="k", lw=0.8)
    ax.set_xlabel("Time (min)"); ax.set_ylabel("TEOS conversion"); ax.legend(fontsize=7)
    for a_, l in zip(axs.flat, "abcd"): label(a_, f"({l})")
    fig.tight_layout(); save(fig, "SI2_Fig2_time_profiles")

    # --- SI Fig: consecutive-reaction sensitivity, US multiplier, initial concentration effects
    fig, axs = plt.subplots(1, 3, figsize=(174 * MM, 58 * MM))
    ax = axs[0]
    for ratio, c in zip((0.5, 1, 5, 50), (C2, C4, C3, C1)):
        t, y = consecutive(s5["kA_s"], ratio, 240 * 60)
        ax.plot(t / 60, y[1], color=c, label=f"k$_c$/k$_h$ = {ratio}")
    ax.set_xlabel("Time (min)"); ax.set_ylabel("Intermediate (fraction of TEOS$_0$)"); ax.legend(fontsize=7)
    ax = axs[1]
    m = np.logspace(0, 1, 30)
    for tag, k, ti, c in (("Model A", s5["kA_s"], s5["t_ind_A_s"], C1), ("Model B", s5["kB_s"], 0, C2)):
        ax.semilogx(m, [conversion_first_order(T_SONIC_MIN * 60, k * mm) for mm in m], color=c, label=f"{tag}, 60 min sonication only")
    ax.set_xlabel("Assumed rate enhancement by ultrasound (×)"); ax.set_ylabel("Conversion after 60 min"); ax.legend(fontsize=7)
    ax = axs[2]
    W = np.linspace(3, 25, 100)
    for N, c in zip((0.3, 0.67, 1.5), (C2, C1, C3)):
        ax.semilogy(W, np.log(2) / k_model_a(bk, W, N) / 60, color=c, label=f"[NH$_3$] = {N} M (Model A)")
    ax.axvspan(3, 13, color="0.9", lw=0, label="Range of Giesche data")
    ax.axvline(s5["c_water"], ls=":", color="k", lw=0.8)
    ax.set_xlabel("[H$_2$O] (mol L$^{-1}$)"); ax.set_ylabel("Hydrolysis half-life (min)"); ax.legend(fontsize=6.5)
    for a_, l in zip(axs, "abc"): label(a_, f"({l})")
    fig.tight_layout(); save(fig, "SI2_Fig3_sensitivity")

    # --- Main-text Fig. 8: (a) yield vs time for S5 with cap; (b) 2-h projection by reaction order
    fig, (a, b) = plt.subplots(1, 2, figsize=(174 * MM, 62 * MM))
    a.fill_between(t_min, cap * conversion_first_order(t_s, s5["kA_lo"], s5["t_ind_A_s"]),
                   cap * conversion_first_order(t_s, s5["kA_hi"], s5["t_ind_A_s"]), color=C1, alpha=0.15, lw=0)
    a.plot(t_min, cap * conversion_first_order(t_s, s5["kA_s"], s5["t_ind_A_s"]), color=C1, label="Model A (Giesche 1994 fit)")
    a.plot(t_min, cap * conversion_first_order(t_s, s5["kB_s"]), color=C2, label="Model B (Liu et al. 2004)")
    a.axhline(cap, ls="--", color="k", lw=0.8); a.text(5, cap + 0.06, f"TEOS-limited maximum {cap:.2f} g", fontsize=7)
    a.axvspan(0, T_STIR_MIN, color="0.92", lw=0); a.axvspan(T_STIR_MIN, T_STIR_MIN + T_SONIC_MIN, color=C2, alpha=0.08, lw=0)
    a.text(20, 0.15, "stirring", fontsize=7); a.text(T_STIR_MIN + 8, 0.15, "sonication", fontsize=7)
    a.set_ylim(0, cap + 0.4); a.set_xlabel("Reaction time (min)"); a.set_ylabel("Predicted SiO$_2$ (g), S5"); a.legend(loc="center right", fontsize=7)
    label(a, "(a)")
    x1 = np.linspace(0.05, 1, 100)
    for key, c, l in (("zero", C2, "zero order"), ("first", C1, "first order"), ("second", C3, "second order")):
        b.plot(x1 * cap, [order_projection(x)[key] * cap for x in x1], color=c, label=l)
    b.plot([0, cap], [0, 2 * cap], color="0.6", ls=":", lw=0.8, label="naive doubling")
    b.axhline(cap, ls="--", color="k", lw=0.8)
    b.set_xlim(0, cap); b.set_ylim(0, cap * 1.35)
    b.set_xlabel("SiO$_2$ formed after 1 h (g)"); b.set_ylabel("SiO$_2$ after 2 h (g)"); b.legend(fontsize=7, loc="lower right")
    label(b, "(b)")
    fig.tight_layout(w_pad=2.5); save(fig, "Fig8")


if __name__ == "__main__":
    main()
