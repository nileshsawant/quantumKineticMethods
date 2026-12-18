"""
Garnet and Emerald side by side, and the server-side options on Emerald, from the saved counts.

Reads qlb_port/iqm_{garnet,emerald}/results_long.json and results_cube*.json (no server contact) and
writes the comparison figure of the paper plus the numbers quoted in the text.

Usage:
    PYTHONPATH=. /projects/hpcapps/nsawant/qcBac/lbmQC/envs/iqm/bin/python -m qlb_port.plot_iqm_compare
"""

import argparse
import json
from datetime import datetime

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import least_squares

DIR = "qlb_port/iqm_{}"
CUBE_VARIANTS = [("base", "plain"), ("base2", "plain, repeat"), ("dd", "dynamical decoupling"),
                 ("herald", "heralding"), ("ddherald", "both")]


def load(dev, name):
    R = json.load(open(f"{DIR.format(dev)}/results_{name}.json"))
    for j in R["jobs"]:
        j["counts"] = {int(k): v for k, v in j["counts"].items()}
    R["J"] = {j["name"]: j for j in R["jobs"]}
    return R


def times(R):
    tl = {e["status"]: datetime.fromisoformat(e["timestamp"]) for e in R["timeline"]}
    return tl["created"], (tl["execution_ended"] - tl["execution_started"]).total_seconds()


def long_summary(R):
    J, t = R["J"], np.arange(R["tmax"] + 1)
    v = lambda c: (c.get(1, 0) - c.get(0, 0)) / sum(c.values())
    ex = np.array([J[f"alpha_t{k}"]["exact"] for k in t])
    raw = np.array([v(J[f"alpha_t{k}"]["counts"]) for k in t])
    sig = np.sqrt((1 - raw ** 2) / R["shots"])
    b = [np.linalg.lstsq(np.column_stack([np.ones(hi - lo), ex[lo:hi]]), raw[lo:hi], rcond=None)[0]
         for lo, hi in ((0, 5), (5, 9), (9, 13))]
    m = lambda p: p[0] * np.exp(-p[1] * t) * np.sin(2 * R["E"] * t + p[3] * t) + p[2]
    fit = least_squares(lambda p: (m(p) - raw) / sig, [1, 0.01, 0, 0])
    tvd = []
    for k in t:
        j = J[f"dens_t{k}"]
        r = np.zeros(4)
        for i, c in j["counts"].items():
            r[i >> 2] += c / R["shots"]
        tvd.append(0.5 * np.abs(r - np.array(j["exact_rho"])).sum())
    return dict(t=t, ex=ex, raw=raw, sig=sig, b=b, fit=fit.x, chi2=(fit.fun ** 2).sum(), tvd=np.array(tvd))


def cube_velocity(R):
    """Readout-corrected <alpha_x>, its shot noise, and the shots kept, for every step."""
    J = R["J"]
    bit = lambda c, k: sum(v for i, v in c.items() if (i >> k) & 1) / sum(c.values())
    e01, e10 = bit(J["cal_0"]["counts"], 1), 1 - bit(J["cal_1"]["counts"], 1)
    out = []
    for t in R["ts"]:
        c = J[f"cube_t{t}"]["counts"]
        n = sum(c.values())
        vr = 2 * bit(c, 1) - 1
        out.append(((vr - e01 + e10) / (1 - e01 - e10), np.sqrt((1 - vr * vr) / n), n, J[f"cube_t{t}"]["exact"]))
    return np.array(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--png", default="proposal/quairk/ancillaStreaming/figures/hw_iqm_compare.png")
    a = ap.parse_args()

    L = {d: long_summary(load(d, "long")) for d in ("garnet", "emerald")}
    for d, s in L.items():
        print(f"{d:8s} long: b per period {[round(x[1], 3) for x in s['b']]}  a {[round(x[0], 3) for x in s['b']]}  "
              f"phase/step {s['fit'][3]:+.4f}  damping/step {s['fit'][1]:.4f}  A0 {s['fit'][0]:.3f}  "
              f"chi2 {s['chi2']:.1f}/9  mean|v-ex| {np.abs(s['raw'] - s['ex']).mean():.3f}  "
              f"TVD mean {s['tvd'].mean():.3f} max {s['tvd'].max():.3f}")
    for d in ("garnet", "emerald"):
        R = load(d, "long")
        print(f"{d:8s} long job {R['job_id']}  qubits {R['layout']}  created {times(R)[0]}  exec {times(R)[1]:.0f} s")

    C = {}
    for tag, lab in CUBE_VARIANTS:
        R = load("emerald", f"cube_{tag}")
        C[tag] = cube_velocity(R)
        d = C[tag][1:]
        print(f"emerald cube {tag:8s} v {np.round(C[tag][:, 0], 3).tolist()}  mean|err| t1-4 "
              f"{np.abs(d[:, 0] - d[:, 3]).mean():.3f}  chi2 {(((d[:, 0] - d[:, 3]) / d[:, 1]) ** 2).sum():.1f}/4  "
              f"shots kept {int(d[:, 2].min())}-{int(d[:, 2].max())}  created {times(R)[0]}  exec {times(R)[1]:.0f} s")
    G = cube_velocity(load("garnet", "cube"))
    E1 = cube_velocity(load("emerald", "cube"))

    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
    s = L["garnet"]
    ax[0].plot(s["t"], s["ex"], "k-", lw=1, label="exact")
    for d, mk, col in (("garnet", "s", "C0"), ("emerald", "^", "C3")):
        s = L[d]
        ax[0].errorbar(s["t"] + (0.08 if d == "emerald" else 0), s["raw"], s["sig"], fmt=mk, color=col, capsize=2,
                       ms=4, label=d.capitalize())
        ax[1].plot(s["t"], s["tvd"], mk + "-", color=col, ms=4, label=d.capitalize())
    ax[0].set_ylabel(r"$\langle\alpha_x\rangle$ (raw)"); ax[0].set_ylim(-1.2, 1.45)
    ax[0].legend(loc="upper right", fontsize=7, ncol=3); ax[0].set_title("(a) four sites: velocity")
    ax[1].set_ylabel("TVD of density from exact"); ax[1].set_ylim(0, 0.38)
    ax[1].legend(loc="upper left", fontsize=7); ax[1].set_title("(b) four sites: density error")
    for x in ax[:2]:
        x.set_xlabel("step $t$"); x.set_xticks(s["t"][::2])
    ts = np.arange(len(G))
    ax[2].plot(ts, G[:, 3], "k-", lw=1, label="exact")
    ax[2].errorbar(ts - 0.15, G[:, 0], G[:, 1], fmt="s", color="0.6", capsize=2, ms=4, label="Garnet")
    ax[2].errorbar(ts - 0.05, E1[:, 0], E1[:, 1], fmt="D", color="C1", capsize=2, ms=4,
                   label="Emerald, first qubits")
    base = (C["base"][:, 0] + C["base2"][:, 0]) / 2
    ax[2].errorbar(ts + 0.05, base, C["base"][:, 1] / np.sqrt(2), fmt="o", color="C0", capsize=2, ms=4,
                   label="Emerald, plain (mean of 2)")
    ax[2].errorbar(ts + 0.15, C["herald"][:, 0], C["herald"][:, 1], fmt="^", color="C3", capsize=2, ms=4,
                   label="Emerald, heralding")
    ax[2].set_xlabel("step $t$"); ax[2].set_xticks(ts); ax[2].set_ylabel(r"$\langle\alpha_x\rangle$ (readout-corrected)")
    ax[2].set_ylim(-0.15, 1.45); ax[2].legend(loc="upper right", fontsize=7, ncol=2)
    ax[2].set_title(r"(c) $4^3$ packet: velocity")
    fig.tight_layout()
    fig.savefig(a.png, dpi=150)
    print(f"wrote {a.png}")


if __name__ == "__main__":
    main()
