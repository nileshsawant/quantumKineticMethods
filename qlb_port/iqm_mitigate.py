"""
Randomized compiling and Clifford data regression for the 4^3 packet on an IQM processor.
=========================================================================================

Built on run_iqm.py. The circuits are compiled once onto pinned physical qubits; every further circuit is
derived from that compiled circuit without recompiling, so all of them have the same CZ gates.

  * Randomized compiling (twirling): around every CZ a random Pauli pair P is inserted before and
    CZ P CZ after (which leaves the circuit unchanged), then the single-qubit gates of each run are merged
    again into r gates. K variants per circuit at equal total shots.
  * Clifford data regression: training circuits replace each non-Clifford r gate by the nearest Clifford
    one (angles rounded to multiples of pi/2) with probability P_CLIFF. Their ideal values are computed
    exactly (eight qubits), and the fit ideal = a + b * measured of each observable, made on the twirled
    training circuits, is applied to the twirled target.
  * Observables: the velocity (bit q1 after the readout rotation) and, for each axis, <Z_lo>, <Z_hi>,
    <Z_lo Z_hi> of its two position bits, from which the marginal density is rebuilt.

Stages:
    --simulate   free: the whole procedure on the calibration noise model (plus a coherent CZ phase error,
                 --coherent rad) on a local simulator.
    --submit     the batch on the device (heralding on), split into jobs of --chunk circuits.
    --analyze    plain (from a run_iqm --herald batch), twirled + readout-corrected, and CDR estimates with
                 bootstrap uncertainties, and the figure.

Usage:
    P=/projects/hpcapps/nsawant/qcBac/lbmQC/envs/iqm/bin/python
    PYTHONPATH=. $P -m qlb_port.iqm_mitigate --simulate --coherent 0.05
    PYTHONPATH=. $P -m qlb_port.iqm_mitigate --submit --qc emerald
    PYTHONPATH=. $P -m qlb_port.iqm_mitigate --analyze --qc emerald --plain results_cube_herald.json
"""

import argparse
import json
import math
import os
import time

import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.library import CZGate
from qiskit.quantum_info import Clifford, Pauli, Statevector
from qiskit.transpiler import PassManager
from iqm.qiskit_iqm.iqm_transpilation import IQMOptimizeSingleQubitGates

from . import run_iqm as R

LAYOUT = "QB18,QB10,QB8,QB9,QB5,QB11,QB3,QB4"
TS = (1, 2, 3, 4)
K_TARGET, N_TRAIN, K_TRAIN, P_CLIFF = 16, 12, 4, 0.7
_CZ = Clifford(CZGate())
# one r gate per single-qubit run, z rotations moved to the end and dropped (all qubits are measured in z)
_MERGE = PassManager([IQMOptimizeSingleQubitGates(drop_final_rz=True)])


# ----------------------------------------------------------------------------- circuit variants

def _pauli(out, lab, q):
    """Pauli as r gates (the merge pass accepts only r and cz): X=r(pi,0), Y=r(pi,pi/2), Z~X.Y."""
    if lab in "XZ":
        out.r(math.pi, 0.0, q)
    if lab in "YZ":
        out.r(math.pi, math.pi / 2, q)


def twirl(tq, rng):
    """Pauli-twirl every CZ of a compiled circuit and merge the single-qubit gates again."""
    out = QuantumCircuit(*tq.qregs, *tq.cregs)
    for inst in tq.data:
        qs = inst.qubits
        if inst.operation.name == "cz":
            pre = "".join(rng.choice(list("IXYZ"), 2))
            post = Pauli(pre).evolve(_CZ, frame="s").to_label().lstrip("-i")
            for lab, q in zip(reversed(pre), qs):
                _pauli(out, lab, q)
            out.append(inst.operation, qs, inst.clbits)
            for lab, q in zip(reversed(post), qs):
                _pauli(out, lab, q)
        else:
            out.append(inst.operation, qs, inst.clbits)
    return _MERGE.run(out)


def _is_cliff(x):
    return abs(x / (math.pi / 2) - round(x / (math.pi / 2))) < 1e-6


def cliffordize(tq, rng, p=P_CLIFF):
    """Replace non-Clifford r gates by the nearest Clifford r gate with probability p."""
    out = QuantumCircuit(*tq.qregs, *tq.cregs)
    for inst in tq.data:
        op = inst.operation
        if op.name == "r":
            th, ph = (float(x) for x in op.params)
            if not (_is_cliff(th) and _is_cliff(ph)) and rng.random() < p:
                q = lambda x: round(x / (math.pi / 2)) * math.pi / 2
                out.r(q(th), q(ph), inst.qubits[0])
                continue
        out.append(op, inst.qubits, inst.clbits)
    return out


def ideal_clbit_probs(tq):
    """Exact outcome probabilities of a compiled circuit, indexed by classical bit string."""
    small, _ = R.compact(tq)
    meas = {small.find_bit(i.qubits[0]).index: small.find_bit(i.clbits[0]).index
            for i in small.data if i.operation.name == "measure"}
    p = np.abs(Statevector(small.remove_final_measurements(inplace=False)).data) ** 2
    idx = np.arange(len(p))
    cl = np.zeros_like(idx)
    for q, c in meas.items():
        cl |= ((idx >> q) & 1) << c
    out = np.zeros(2 ** small.num_clbits)
    np.add.at(out, cl, p)
    return out


# ----------------------------------------------------------------------------- observables

def observables(p, npos=2):
    """[velocity, then per axis <Z_lo>, <Z_hi>, <Z_lo Z_hi>] from a probability vector over clbits."""
    idx = np.arange(len(p))
    b = lambda k: (idx >> k) & 1
    z = lambda k: 1 - 2 * b(k)
    out = [p @ (2 * b(1) - 1)]
    for a in range(3):
        lo, hi = 2 + a * npos, 3 + a * npos
        out += [p @ z(lo), p @ z(hi), p @ (z(lo) * z(hi))]
    return np.array(out)


def marginal_from_z(zlo, zhi, zz):
    s = np.array([[1, 1], [-1, 1], [1, -1], [-1, -1]])     # (s_lo, s_hi) for sites 0..3
    rho = (1 + s[:, 0] * zlo + s[:, 1] * zhi + s[:, 0] * s[:, 1] * zz) / 4
    rho = np.clip(rho, 0, None)
    return rho / rho.sum()


def counts_to_p(counts, n):
    p = np.zeros(2 ** n)
    for i, c in counts.items():
        p[int(i)] += c
    return p / p.sum()


# ----------------------------------------------------------------------------- batch

def build(backend, layout, seed=1):
    jobs, meta = R.build_cube_jobs(ts=(0,) + TS)
    R.compile_jobs(jobs, backend, layout)
    rng = np.random.default_rng(seed)
    circ = []
    for j in jobs:
        if j["kind"] == "cal":
            for r in range(4):
                circ.append({"kind": "cal", "name": j["name"], "prepared": j["prepared"], "qc": j["compiled"]})
            continue
        if j["t"] not in TS:
            continue
        base = j["compiled"]
        ncz = j["cz"]
        for k in range(K_TARGET):
            c = twirl(base, rng)
            circ.append({"kind": "target", "t": j["t"], "var": k, "qc": c})
        for n in range(N_TRAIN):
            tr = cliffordize(base, rng)
            ideal = observables(ideal_clbit_probs(tr)).tolist()
            for k in range(K_TRAIN):
                circ.append({"kind": "train", "t": j["t"], "train": n, "var": k, "qc": twirl(tr, rng),
                             "ideal": ideal})
        meta.setdefault("exact", {})[str(j["t"])] = {"v": j["exact"], "rho": j["exact_rho"],
                                                    "obs": observables(ideal_clbit_probs(base)).tolist()}
        for c in circ:
            if c.get("t") == j["t"] and c["kind"] != "cal":
                got = sum(1 for i in c["qc"].data if i.operation.name == "cz")
                assert got == ncz, f"twirling changed the CZ count ({got} vs {ncz})"
    return circ, meta


def check_twirls(circ, meta, every=8):
    """Noiseless check: each sampled variant has the observables of its untwirled circuit."""
    worst = 0.0
    for c in circ[::every]:
        if c["kind"] == "target":
            worst = max(worst, np.abs(observables(ideal_clbit_probs(c["qc"])) - meta["exact"][str(c["t"])]["obs"]).max())
        elif c["kind"] == "train":
            worst = max(worst, np.abs(observables(ideal_clbit_probs(c["qc"])) - c["ideal"]).max())
    return worst


def r_count(qc):
    return sum(1 for i in qc.data if i.operation.name == "r")


# ----------------------------------------------------------------------------- estimates

def estimate(circ, n, rng=None):
    """Twirled + readout-corrected and CDR estimates; with rng, a bootstrap resample of the shots and the
    training set."""
    def p_of(c):
        cnt = c["counts"]
        if rng is None:
            return counts_to_p(cnt, n)
        keys = np.array([int(k) for k in cnt])
        vals = np.array(list(cnt.values()), float)
        draw = rng.multinomial(int(vals.sum()), vals / vals.sum())
        return counts_to_p(dict(zip(keys, draw)), n)

    cal = {}
    for c in circ:
        if c["kind"] == "cal":
            cal.setdefault(c["prepared"], []).append(p_of(c))
    p0, p1 = (np.mean(cal[b], axis=0) for b in sorted(cal))
    idx = np.arange(2 ** n)
    e01 = np.array([p0 @ ((idx >> k) & 1) for k in range(n)])
    e10 = np.array([p1 @ (1 - ((idx >> k) & 1)) for k in range(n)])

    out = {}
    for t in TS:
        tgt = np.mean([p_of(c) for c in circ if c["kind"] == "target" and c["t"] == t], axis=0)
        o_raw = observables(tgt)
        # readout correction of the twirled average (independent qubits)
        p1 = (o_raw[0] + 1) / 2
        v_rc = 2 * (p1 - e01[1]) / (1 - e01[1] - e10[1]) - 1
        rho_rc = []
        for a in range(3):
            lo, hi = 2 + 2 * a, 3 + 2 * a
            m = np.zeros(4)
            np.add.at(m, ((idx >> lo) & 1) | (((idx >> hi) & 1) << 1), tgt)
            M = lambda k: np.array([[1 - e01[k], e10[k]], [e01[k], 1 - e10[k]]])
            q = np.linalg.lstsq(np.kron(M(hi), M(lo)), m, rcond=None)[0]
            q = np.clip(q, 0, None)
            rho_rc.append(q / q.sum())
        # CDR: per observable, ideal = a + b * measured over the training circuits
        trains = sorted({c["train"] for c in circ if c["kind"] == "train" and c["t"] == t})
        if rng is not None:
            trains = list(rng.choice(trains, len(trains)))
        X, Y = [], []
        for n_ in trains:
            cs = [c for c in circ if c["kind"] == "train" and c["t"] == t and c["train"] == n_]
            X.append(observables(np.mean([p_of(c) for c in cs], axis=0)))
            Y.append(cs[0]["ideal"])
        X, Y = np.array(X), np.array(Y)
        o_rc = [v_rc]
        for r_ in rho_rc:
            s = np.array([[1, 1], [-1, 1], [1, -1], [-1, -1]])
            o_rc += [r_ @ s[:, 0], r_ @ s[:, 1], r_ @ (s[:, 0] * s[:, 1])]
        o_cdr, fits = [], []
        for k in range(len(o_raw)):
            if np.std(Y[:, k]) < 0.05:     # training circuits all share one ideal value: no fit possible
                o_cdr.append(o_rc[k])
                fits.append((float("nan"), float("nan")))
                continue
            A = np.column_stack([np.ones(len(X)), X[:, k]])
            a_, b_ = np.linalg.lstsq(A, Y[:, k], rcond=None)[0]
            o_cdr.append(a_ + b_ * o_raw[k])
            fits.append((a_, b_))
        rho_cdr = [marginal_from_z(*o_cdr[1 + 3 * a:4 + 3 * a]) for a in range(3)]
        out[t] = {"v_rc": v_rc, "v_cdr": o_cdr[0], "rho_rc": rho_rc, "rho_cdr": rho_cdr, "fits": fits,
                  "train_ideal_v": Y[:, 0].tolist()}
    return out


def summarize(circ, meta, plain=None, n=8, boot=200, png=None):
    est = estimate(circ, n)
    rng = np.random.default_rng(7)
    bs = [estimate(circ, n, rng) for _ in range(boot)]
    xs = np.arange(4)
    rows = []
    print("   t   v exact   plain(herald)   twirled+RO        CDR            "
          "TVD x,y,z: plain | twirled+RO | CDR")
    for t in TS:
        ex = meta["exact"][str(t)]
        sd = lambda key: np.std([b[t][key] for b in bs])
        tv = lambda rhos: [0.5 * np.abs(np.array(r) - np.array(e)).sum() for r, e in zip(rhos, ex["rho"])]
        pv, ptv = (plain[t] if plain else (float("nan"), [float("nan")] * 3))
        e = est[t]
        line = (f"  {t:2d}  {ex['v']:+.3f}   {pv:+.3f}          {e['v_rc']:+.3f}+-{sd('v_rc'):.3f}   "
                f"{e['v_cdr']:+.3f}+-{sd('v_cdr'):.3f}   "
                f"{' '.join(f'{x:.3f}' for x in ptv)} | {' '.join(f'{x:.3f}' for x in tv(e['rho_rc']))} | "
                f"{' '.join(f'{x:.3f}' for x in tv(e['rho_cdr']))}")
        print(line)
        rows.append((t, ex, pv, ptv, e, sd("v_rc"), sd("v_cdr"), tv(e["rho_rc"]), tv(e["rho_cdr"])))
        print(f"       CDR fit velocity: a={e['fits'][0][0]:+.3f} b={e['fits'][0][1]:.3f}; training ideal v in "
              f"[{min(e['train_ideal_v']):+.2f}, {max(e['train_ideal_v']):+.2f}]")
    for name, key in (("twirled+RO", "v_rc"), ("CDR", "v_cdr")):
        d = np.array([r[4][key] - r[1]["v"] for r in rows])
        s = np.maximum([r[5] if key == "v_rc" else r[6] for r in rows], 1e-3)
        print(f"  {name:11s} velocity mean |err| {np.abs(d).mean():.3f}  chi2 {((d / s) ** 2).sum():.1f}/4")
    if plain:
        print(f"  plain       velocity mean |err| {np.mean([abs(r[2] - r[1]['v']) for r in rows]):.3f}")
    for name, i in (("plain", 3), ("twirled+RO", 7), ("CDR", 8)):
        if name == "plain" and not plain:
            continue
        allv = [x for r in rows for x in r[i]]
        print(f"  {name:11s} marginal TVD mean {np.mean(allv):.3f} max {np.max(allv):.3f}")
    if png:
        plot(rows, png, plain is not None)
    return rows


def plot(rows, png, have_plain):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ts = np.array([r[0] for r in rows])
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    ax[0].plot(ts, [r[1]["v"] for r in rows], "k-o", label="exact")
    if have_plain:
        ax[0].plot(ts - 0.1, [r[2] for r in rows], "s", color="C0", label="heralding only")
    ax[0].errorbar(ts, [r[4]["v_rc"] for r in rows], [r[5] for r in rows], fmt="^", color="C2", capsize=3,
                   label="twirled + readout")
    ax[0].errorbar(ts + 0.1, [r[4]["v_cdr"] for r in rows], [r[6] for r in rows], fmt="D", color="C3",
                   capsize=3, label="twirled + CDR")
    ax[0].set_xlabel("step $t$"); ax[0].set_ylabel(r"$\langle\alpha_x\rangle$"); ax[0].set_xticks(ts)
    ax[0].legend(fontsize=7, loc="upper right"); ax[0].set_ylim(-0.1, 0.9); ax[0].set_title("(a) velocity")
    w = 0.25
    for k, (lab, i, col) in enumerate((("heralding only", 3, "C0"), ("twirled + readout", 7, "C2"),
                                       ("twirled + CDR", 8, "C3"))):
        if i == 3 and not have_plain:
            continue
        ax[1].bar(ts + (k - 1) * w, [np.mean(r[i]) for r in rows], w, color=col, label=lab)
    ax[1].set_xlabel("step $t$"); ax[1].set_ylabel("mean TVD of the $x,y,z$ marginals"); ax[1].set_xticks(ts)
    ax[1].legend(fontsize=7, loc="upper left"); ax[1].set_title("(b) position marginals")
    fig.tight_layout()
    fig.savefig(png, dpi=150)
    print(f"wrote {png}")


def plain_from(path, meta):
    """Readout-corrected velocity and marginal TVDs of a run_iqm cube batch (e.g. the heralded one)."""
    Rr = json.load(open(path))
    J = {j["name"]: {**j, "counts": {int(k): v for k, v in j["counts"].items()}} for j in Rr["jobs"]}
    n = Rr["n_qubits"]
    idx = np.arange(2 ** n)
    p0, p1 = counts_to_p(J["cal_0"]["counts"], n), counts_to_p(J["cal_1"]["counts"], n)
    e01 = [p0 @ ((idx >> k) & 1) for k in range(n)]
    e10 = [p1 @ (1 - ((idx >> k) & 1)) for k in range(n)]
    out = {}
    for t in TS:
        p = counts_to_p(J[f"cube_t{t}"]["counts"], n)
        v = 2 * ((p @ ((idx >> 1) & 1)) - e01[1]) / (1 - e01[1] - e10[1]) - 1
        tv = []
        for a in range(3):
            lo, hi = 2 + 2 * a, 3 + 2 * a
            m = np.zeros(4)
            np.add.at(m, ((idx >> lo) & 1) | (((idx >> hi) & 1) << 1), p)
            M = lambda k: np.array([[1 - e01[k], e10[k]], [e01[k], 1 - e10[k]]])
            q = np.clip(np.linalg.lstsq(np.kron(M(hi), M(lo)), m, rcond=None)[0], 0, None)
            tv.append(0.5 * np.abs(q / q.sum() - np.array(meta["exact"][str(t)]["rho"][a])).sum())
        out[t] = (float(v), tv)
    return out


# ----------------------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--simulate", action="store_true")
    mode.add_argument("--submit", action="store_true")
    mode.add_argument("--analyze", action="store_true")
    ap.add_argument("--qc", default="emerald")
    ap.add_argument("--qubits", default=LAYOUT)
    ap.add_argument("--shots", type=int, default=250, help="shots per circuit variant")
    ap.add_argument("--chunk", type=int, default=100, help="circuits per job")
    ap.add_argument("--coherent", type=float, default=0.0, help="extra ZZ-phase error per CZ in --simulate")
    ap.add_argument("--plain", default=None, help="run_iqm results file of a plain heralded batch, for --analyze")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    out = a.out or f"qlb_port/iqm_{a.qc.replace(':', '_')}/results_cube_mitig.json"
    layout = a.qubits.split(",")

    if a.analyze:
        D = json.load(open(out))
        circ = D["circuits"]
        for c in circ:
            c["counts"] = {int(k): v for k, v in c["counts"].items()}
        plain = plain_from(os.path.join(os.path.dirname(out), a.plain), D["meta"]) if a.plain else None
        summarize(circ, D["meta"], plain, png=os.path.join(os.path.dirname(out), "hw_iqm_cube_mitig.png"))
        return

    base = a.qc.split(":")[0]
    backend = (R.remote_backend(a.qc, use_metrics=False) if (a.submit or a.qc.endswith(":mock"))
               else R.fake_backend(base))
    t0 = time.time()
    circ, meta = build(backend, layout)
    tgt = [c for c in circ if c["kind"] == "target"]
    print(f"{len(circ)} circuits ({len(tgt)} twirled targets, "
          f"{sum(c['kind'] == 'train' for c in circ)} training, {sum(c['kind'] == 'cal' for c in circ)} readout) "
          f"built in {time.time() - t0:.0f} s; r gates per target variant {min(map(r_count, (c['qc'] for c in tgt)))}"
          f"-{max(map(r_count, (c['qc'] for c in tgt)))}")
    print(f"noiseless check of sampled variants: max observable deviation {check_twirls(circ, meta):.2e}")

    if a.simulate:
        from qiskit_aer import AerSimulator
        from qiskit_aer.noise import coherent_unitary_error
        from qiskit.circuit.library import RZZGate
        cal = R.calibration_from_exa(os.path.join(R.SCHOOL, R.CAL_FILES[base]))
        ro = R.readout_errors(os.path.join(R.SCHOOL, R.CAL_FILES[base]))
        rng = np.random.default_rng(11)
        for c in circ:
            small, act = R.compact(c["qc"])
            nm = R.noise_model([backend.index_to_qubit_name(p) for p in act], cal, ro)
            if a.coherent:
                err = coherent_unitary_error(RZZGate(a.coherent).to_matrix())
                for i in range(small.num_qubits):
                    for k in range(small.num_qubits):
                        if i != k:
                            nm.add_quantum_error(err, "cz", [i, k], warnings=False)
            sim = AerSimulator(method="density_matrix", noise_model=nm, seed_simulator=int(rng.integers(1 << 30)))
            c["counts"] = R.counts_to_ints(sim.run(small, shots=a.shots).result().get_counts())
        print(f"simulated with the calibration noise model{f' + coherent ZZ({a.coherent})' if a.coherent else ''}")
        summarize(circ, meta, None)
        return

    from iqm.iqm_client import CircuitCompilationOptions, HeraldingMode
    opts = CircuitCompilationOptions(heralding_mode=HeraldingMode.ZEROS)
    rec = {"meta": {**meta, "device": a.qc, "layout": layout, "shots": a.shots, "herald": True,
                    "K_target": K_TARGET, "N_train": N_TRAIN, "K_train": K_TRAIN, "p_cliff": P_CLIFF, "jobs": []},
           "circuits": []}
    for c in circ:
        rec["circuits"].append({k: v for k, v in c.items() if k != "qc"})

    def save():
        with open(out + ".tmp", "w") as fh:
            json.dump(rec, fh)
        os.replace(out + ".tmp", out)

    os.makedirs(os.path.dirname(out), exist_ok=True)
    handles = []
    for s in range(0, len(circ), a.chunk):
        job = backend.run([c["qc"] for c in circ[s:s + a.chunk]], shots=a.shots, circuit_compilation_options=opts)
        rec["meta"]["jobs"].append({"id": str(job.job_id()), "first": s, "n": len(circ[s:s + a.chunk])})
        handles.append((s, job))
        save()
        print(f"submitted job {job.job_id()} with circuits {s}..{s + len(circ[s:s + a.chunk]) - 1}", flush=True)
    for s, job in handles:
        res = job.result()
        info = next(j for j in rec["meta"]["jobs"] if j["first"] == s)
        info["calibration_set_id"] = str(getattr(getattr(res, "parameters", None), "calibration_set_id", ""))
        info["timeline"] = {str(e.status): str(e.timestamp) for e in (getattr(res, "timeline", None) or [])}
        for i in range(len(circ[s:s + a.chunk])):
            rec["circuits"][s + i]["counts"] = {str(k): v for k, v in R.counts_to_ints(res.get_counts(i)).items()}
        save()
        print(f"collected job {job.job_id()}", flush=True)
    print(f"results written to {out}")


if __name__ == "__main__":
    main()
