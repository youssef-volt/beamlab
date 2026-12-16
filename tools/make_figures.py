"""Rebuild every figure in the README from the committed result files."""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
TEAL, ACCENT = "#0b7285", "#e8590c"


def figures():
    from beamlab import beam
    v = json.load(open(os.path.join(ROOT, "results", "verify.json")))
    b = json.load(open(os.path.join(ROOT, "results", "bracket.json")))
    sec = v["section"]
    L, EI, m = 0.25, v["EI_nm2"], sec["mass_per_m"]
    st = beam.static_tip_load(32, L, EI, m, 50.0)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    x = np.asarray(st["x_m"])
    fe = 1000 * np.asarray(st["deflection_m"])
    P, EIv = 50.0, EI
    exact = 1000 * P * x ** 2 * (3 * L - x) / (6 * EIv)
    ax[0].plot(x, exact, color=ACCENT, ls="--", lw=1.6, label="closed form, P x^2(3L-x)/6EI")
    ax[0].plot(x[::4], fe[::4], "o", ms=3.2, color=TEAL, label="finite element, 32 elements")
    gap = float(np.max(np.abs(fe - exact)))
    ax[0].text(0.03 * L, 0.86 * fe.max(),
               "largest gap anywhere: %.0e mm" % gap, fontsize=9, color=TEAL)
    ax[0].set_xlabel("distance along the beam (m)")
    ax[0].set_ylabel("deflection (mm)")
    ax[0].set_title("50 N at the tip, 32 elements")
    ax[0].legend(frameon=False, loc="lower right")
    rows = v["convergence"]
    n = [r["elements"] for r in rows]
    err = [max(r["error_pct"], 1e-8) for r in rows]
    ax[1].loglog(n, err, "o-", color=TEAL, label="measured error")
    ref = [err[0] * (n[0] / k) ** 4 for k in n]
    ax[1].loglog(n, ref, "--", color=ACCENT, lw=1.2, label="fourth order")
    ax[1].set_xlabel("elements")
    ax[1].set_ylabel("first mode error (%)")
    ax[1].set_title("convergence against the closed form")
    ax[1].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "results", "verify.png"), dpi=130)
    plt.close(fig)

    same = b["equal_mass"]
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.plot([1000 * r["thickness_m"] for r in same],
            [1000 * r["tip_deflection_m"] for r in same], "o-", color=TEAL)
    ax.set_xlabel("section depth (mm)")
    ax.set_ylabel("tip deflection (mm)")
    ax.set_title("the same 81 g, spent deeper instead of wider")
    ax.set_yscale("log")
    d = np.array([1000 * r["thickness_m"] for r in same])
    y0 = 1000 * same[0]["tip_deflection_m"]
    ax.loglog(d, y0 * (d / d[0]) ** -2.0, "--", color=ACCENT, lw=1.2,
              label="exactly t^-2 at fixed mass")
    ax.set_xticks(d)
    ax.set_xticklabels(["%g" % v for v in d])
    ax.minorticks_off()
    ax.legend(frameon=False, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(ROOT, "results", "equal_mass.png"), dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    figures()
    print("wrote results/verify.png and results/equal_mass.png")
