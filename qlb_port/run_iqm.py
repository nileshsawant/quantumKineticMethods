"""
Run the four-site Dirac-QLB hardware instance on an IQM quantum computer (IQM Resonance).
=========================================================================================

The circuits are the ones of the Rigetti QCS run (``qcs_quil_n2_fourier``): n_pos=2 (4 sites,
4 qubits), m~=0.8, k0=0, Fourier streaming, velocity <alpha_x>(t) and density rho(x,t) for
t=0..4, plus the 16 basis-state circuits of the readout confusion matrix.  They are built in
Qiskit, pinned to physical qubits chosen from the calibration, transpiled to the IQM native
set {r, cz}, and submitted as one batch through the IQM Qiskit adapter.

Stages (only --submit/--bell/--retrieve contact the server):
    --plan       free: build, choose qubits from the school calibration file, transpile against
                 the fake Garnet/Emerald target, and simulate the compiled circuits
                 (noiseless, and with the fake backend's generic noise model).
    --bell       one Bell circuit on the device: access and plumbing check.
    --submit     the 26-circuit batch; the job id is written to --out before waiting.
    --retrieve   collect a submitted job by id (if the wait was interrupted).
    --analyze    free: readout mitigation, table, and figure from the saved results.

The API token is read from ~/.iqm_token (chmod 600) or $IQM_TOKEN; it is never printed or saved.

Usage (separate venv, the shared qiskit module is not touched):
    P=/projects/hpcapps/nsawant/qcBac/lbmQC/envs/iqm/bin/python
    PYTHONPATH=. $P -m qlb_port.run_iqm --plan --qc garnet
    PYTHONPATH=. $P -m qlb_port.run_iqm --bell --qc garnet --qubits QB4,QB5
    PYTHONPATH=. $P -m qlb_port.run_iqm --submit --qc garnet --shots 2000
    PYTHONPATH=. $P -m qlb_port.run_iqm --analyze --out qlb_port/iqm_garnet/results.json
"""

import argparse
import json
import math
import os
import re
import stat
import sys
import time
from collections import Counter

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import StatePreparation, UnitaryGate
from qiskit.quantum_info import Statevector

from . import operators as ops
from . import run_hardware_zitterbewegung as H
from . import select_qubits as S
from . import threed

SERVER = "https://resonance.iqm.tech"
TOKEN_FILE = os.path.expanduser("~/.iqm_token")
SCHOOL = "iqmErrorCorrectionSchool"
CAL_FILES = {"garnet": "calibration_winter_school_2026_12_17_Garnet.json",
             "emerald": "calibration_winter_school_2026_12_17_Emerald.json"}
NATIVE = ["r", "cz"]


# ----------------------------------------------------------------------------- circuits

def build_jobs(npos=2, mass=0.8, k0=0.0, sigma=1.0, tmax=4, readout_cal=True):
    """Logical circuits and exact values, identical to export_quil --streaming fourier."""
    k0 = H.nearest_lattice_k(npos, k0)
    psi_m, E = H.mode_state(npos, k0, mass)
    psi_d, _ = H.packet_state(npos, k0, mass, sigma)
    traj_v = H.classical_evolution(psi_m, npos, mass, tmax)
    traj_d = H.classical_evolution(psi_d, npos, mass, tmax)
    xs = np.arange(2 ** npos)
    jobs = []
    for t in range(tmax + 1):
        jobs.append({"name": f"alpha_t{t}", "kind": "alpha", "t": t,
                     "circuit": H.alpha_x_circuit(npos, psi_m, mass, t, streaming_method="fourier"),
                     "exact": H.alpha_x_expectation(traj_v[t], npos)})
        rho = H.density(traj_d[t], npos)
        jobs.append({"name": f"dens_t{t}", "kind": "density", "t": t,
                     "circuit": H.density_circuit(npos, psi_d, mass, t, streaming_method="fourier"),
                     "exact_rho": [float(v) for v in rho], "exact": float(rho @ xs)})
    if readout_cal:
        n = 2 + npos
        for b in range(2 ** n):
            qc = QuantumCircuit(n, n)
            for k in range(n):
                if (b >> k) & 1:
                    qc.x(k)
            qc.measure(range(n), range(n))
            jobs.append({"name": f"cal_{b:0{n}b}", "kind": "cal", "t": 0, "circuit": qc,
                         "prepared": b, "exact": 1.0})
    meta = {"npos": npos, "n_qubits": 2 + npos, "mass": mass, "k0": k0, "sigma": sigma,
            "E": float(E), "tmax": tmax, "streaming": "fourier"}
    return jobs, meta


def _gaussian(n_pos, k0=0.5):
    N = 2 ** n_pos
    x = np.arange(N)
    env = np.exp(-(x - N / 4) ** 2 / (2 * (N / 8) ** 2) + 1j * k0 * x)
    return env / np.linalg.norm(env)


def build_cube_jobs(n_pos=2, mass=0.3, ts=(0, 1, 2, 3, 4)):
    """Three-dimensional packet of the Guppy study on a (2^n_pos)^3 lattice. Each circuit ends with the
    alpha_x readout rotation on the spinor and measures every qubit, so it gives both <alpha_x> (bit q1)
    and the position marginals (the rotation acts on the spinor only). Two circuits (all 0, all 1)
    calibrate the readout of every qubit."""
    w, v = np.linalg.eigh(ops.ALPHA_X)
    spinor = v[:, np.argmax(w)]
    step = threed.sweep3d_circuit(n_pos, n_pos, n_pos, m_tilde=mass, streaming_method="fourier")
    n = step.num_qubits
    jobs = []
    for t in ts:
        qc = QuantumCircuit(n)
        qc.append(StatePreparation(spinor), [0, 1])
        for a in range(3):
            qc.append(StatePreparation(_gaussian(n_pos)), list(range(2 + a * n_pos, 2 + (a + 1) * n_pos)))
        for _ in range(t):
            qc.compose(step, inplace=True)
        qc.append(UnitaryGate(np.linalg.inv(ops.X_ROTATION)), [0, 1])
        p = np.abs(Statevector(qc).data) ** 2
        meas = QuantumCircuit(n, n)
        meas.compose(qc, inplace=True)
        meas.measure(range(n), range(n))
        idx = np.arange(2 ** n)
        rho = [np.bincount((idx >> (2 + a * n_pos)) & (2 ** n_pos - 1), weights=p, minlength=2 ** n_pos)
               for a in range(3)]
        jobs.append({"name": f"cube_t{t}", "kind": "cube", "t": t, "circuit": meas,
                     "exact": float(p @ np.where((idx >> 1) & 1, 1.0, -1.0)),
                     "exact_rho": [[float(r) for r in ra] for ra in rho]})
    for b in (0, 2 ** n - 1):
        qc = QuantumCircuit(n, n)
        if b:
            qc.x(range(n))
        qc.measure(range(n), range(n))
        jobs.append({"name": f"cal_{'1' if b else '0'}", "kind": "cal", "t": 0, "circuit": qc,
                     "prepared": b, "exact": 1.0})
    meta = {"instance": "cube", "npos": n_pos, "n_qubits": n, "mass": mass, "k0": 0.5,
            "ts": list(ts), "streaming": "fourier",
            "packet": "spinor = +1 eigenvector of alpha_x; Gaussian centre N/4, width N/8, carrier 0.5 per axis"}
    return jobs, meta


def bell_job():
    qc = QuantumCircuit(2, 2)
    qc.h(0)
    qc.cx(0, 1)
    qc.measure([0, 1], [0, 1])
    return {"name": "bell", "kind": "bell", "t": 0, "circuit": qc, "exact": 1.0}


def interaction(jobs):
    """Union of the interaction graphs after all-to-all transpilation to {r, cz}."""
    edges, one = Counter(), Counter()
    n = jobs[0]["circuit"].num_qubits
    for j in jobs:
        tq = transpile(j["circuit"], basis_gates=NATIVE, optimization_level=3, seed_transpiler=1)
        it = S.interaction_from_qiskit(tq)
        edges.update(it.edges)
        one.update(it.one_qubit)
    return S.Interaction(n, edges, one, set(range(n)))


# ----------------------------------------------------------------------------- calibration

def _qb(name):
    return int(re.fullmatch(r"QB(\d+)", name).group(1))


def calibration_from_exa(path):
    """Calibration keyed by QB number from an EXA observation dump (the school files)."""
    f1q, fro, f2q = {}, {}, {}
    for o in json.load(open(path))["observations"]:
        if o.get("invalid"):
            continue
        f, v = o["dut_field"], o["value"]
        m = re.fullmatch(r"metrics\.rb\.prx\.drag_crf_sx\.(QB\d+)\.fidelity:par=d2", f)
        if m:
            f1q[_qb(m.group(1))] = v
        m = re.fullmatch(r"metrics\.ssro\.measure\.constant\.(QB\d+)\.fidelity", f)
        if m:
            fro[_qb(m.group(1))] = v
        m = re.fullmatch(r"metrics\.irb\.cz\.slepian_crf\.(QB\d+)__(QB\d+)\.fidelity:par=d2", f)
        if m:
            f2q[frozenset((_qb(m.group(1)), _qb(m.group(2))))] = v
    ok = S._usable
    return S.Calibration({q: v for q, v in f1q.items() if ok(v)}, {q: v for q, v in fro.items() if ok(v)},
                         {e: v for e, v in f2q.items() if ok(v)})


def calibration_from_backend(backend):
    """Live metrics from an IQMBackend created with use_metrics=True, keyed by QB number."""
    c = S.calibration_from_qiskit_target(backend.target, two_qubit_gate="cz", one_qubit_gate="r")
    nm = lambda i: _qb(backend.index_to_qubit_name(i))
    return S.Calibration({nm(q): v for q, v in c.f1q.items()}, {nm(q): v for q, v in c.fro.items()},
                         {frozenset(nm(q) for q in e): v for e, v in c.f2q.items()})


def choose_layout(inter, cal, top=5, exclude=()):
    res = S.select_layouts(inter, cal, top=top, exclude=exclude)
    if not res:
        sys.exit("no SWAP-free layout in this calibration")
    for rank, (score, lay) in enumerate(res, 1):
        print(f"  {rank}. estimated success {math.exp(score):.4f}   "
              f"{','.join(f'QB{p}' for p in lay)}")
    print(S.describe(inter, cal, res[0][1]))
    return [f"QB{p}" for p in res[0][1]]


# ----------------------------------------------------------------------------- backends

def read_token():
    tok = os.environ.get("IQM_TOKEN")
    if tok:
        return tok.strip()
    if not os.path.exists(TOKEN_FILE):
        sys.exit(f"no token: put it in {TOKEN_FILE} (chmod 600) or export IQM_TOKEN")
    if os.stat(TOKEN_FILE).st_mode & (stat.S_IRWXG | stat.S_IRWXO):
        sys.exit(f"{TOKEN_FILE} is readable by others; run: chmod 600 {TOKEN_FILE}")
    return open(TOKEN_FILE).read().strip()


def remote_backend(qc_name, use_metrics=True):
    from iqm.qiskit_iqm import IQMProvider
    provider = IQMProvider(SERVER, quantum_computer=qc_name, token=read_token())
    return provider.get_backend(use_metrics=use_metrics)


def fake_backend(qc_name):
    from iqm.qiskit_iqm import IQMFakeAphrodite, IQMFakeGarnet
    return IQMFakeGarnet() if qc_name.startswith("garnet") else IQMFakeAphrodite()


def compile_jobs(jobs, backend, layout):
    """Transpile every circuit onto the pinned physical qubits; refuse any SWAP or stray qubit."""
    idx = [backend.qubit_name_to_index(q) for q in layout]
    out = []
    for j in jobs:
        qc = j["circuit"]
        lay = idx[:qc.num_qubits]
        tq = transpile(qc, backend, initial_layout=lay, optimization_level=3, seed_transpiler=1)
        ops = Counter(i.operation.name for i in tq.data)
        used = {tq.find_bit(q).index for i in tq.data for q in i.qubits if i.operation.name != "barrier"}
        ref = transpile(qc, basis_gates=NATIVE, optimization_level=3, seed_transpiler=1)
        n2_ref = sum(1 for i in ref.data if i.operation.num_qubits == 2)
        if "swap" in ops or "move" in ops or not used <= set(lay):
            raise RuntimeError(f"{j['name']}: routing left the pinned qubits ({dict(ops)}, {used})")
        j["compiled"] = tq
        j["backend"] = backend
        j["cz"] = ops.get("cz", 0)
        j["cz_all_to_all"] = n2_ref
        j["depth"] = tq.depth()
        out.append(tq)
    return out


def counts_to_ints(counts):
    out = {}
    for k, v in counts.items():
        i = int(k.replace(" ", ""), 2)
        out[i] = out.get(i, 0) + int(v)
    return out


def compact(tq):
    """Drop idle qubits: (small circuit, backend index of each of its qubits)."""
    act = sorted({tq.find_bit(q).index for i in tq.data for q in i.qubits if i.operation.name != "barrier"})
    pos = {p: k for k, p in enumerate(act)}
    qc = QuantumCircuit(len(act), tq.num_clbits)
    for i in tq.data:
        if i.operation.name != "barrier":
            qc.append(i.operation, [pos[tq.find_bit(q).index] for q in i.qubits],
                      [tq.find_bit(c).index for c in i.clbits])
    return qc, act


def readout_errors(path):
    e = {}
    for o in json.load(open(path))["observations"]:
        m = re.fullmatch(r"metrics\.ssro\.measure\.constant\.QB(\d+)\.error_(0_to_1|1_to_0)", o["dut_field"])
        if m and not o.get("invalid"):
            e.setdefault(int(m.group(1)), {})[m.group(2)] = o["value"]
    return e


def noise_model(names, cal, ro):
    """Depolarizing gate errors from the benchmarked fidelities plus per-qubit readout errors, on the
    compacted qubits; names[k] is the QB name of qubit k."""
    from qiskit_aer.noise import NoiseModel, ReadoutError, depolarizing_error
    qb = [_qb(q) for q in names]
    nm = NoiseModel(basis_gates=NATIVE)
    for k, q in enumerate(qb):
        nm.add_quantum_error(depolarizing_error(min(2 * (1 - cal.f1q.get(q, 0.999)), 1), 1), "r", [k])
        e = ro.get(q, {"0_to_1": 0.02, "1_to_0": 0.03})
        nm.add_readout_error(ReadoutError([[1 - e["0_to_1"], e["0_to_1"]], [e["1_to_0"], 1 - e["1_to_0"]]]), [k])
    for a, qa in enumerate(qb):
        for b, qb_ in enumerate(qb):
            f = cal.f2q.get(frozenset((qa, qb_)))
            if a != b and f:
                nm.add_quantum_error(depolarizing_error(min(4 / 3 * (1 - f), 1), 2), "cz", [a, b])
    return nm


# ----------------------------------------------------------------------------- observables

def value(job, counts, shots):
    """(value, sigma) of a job from integer counts."""
    shots = sum(counts.values()) or shots          # heralding returns fewer shots than requested
    if job["kind"] == "alpha":
        p1 = counts.get(1, 0) / shots
        v = 2 * p1 - 1
        return v, math.sqrt(max(1 - v * v, 1e-12) / shots)
    if job["kind"] == "density":
        n = len(job["exact_rho"])
        rho = np.zeros(n)
        for i, c in counts.items():
            rho[i >> 2] += c / shots
        xs = np.arange(n)
        mx = float(rho @ xs)
        return mx, math.sqrt(max(float(rho @ xs ** 2) - mx * mx, 0.0) / shots)
    if job["kind"] == "bell":
        return (counts.get(0, 0) + counts.get(3, 0)) / shots, None
    if job["kind"] == "cube":
        p1 = sum(c for i, c in counts.items() if (i >> 1) & 1) / shots
        v = 2 * p1 - 1
        return v, math.sqrt(max(1 - v * v, 1e-12) / shots)
    return counts.get(job["prepared"], 0) / shots, None


def report(jobs, key, shots, label):
    print(f"\n  {'job':10s}  {'exact':>8s}  {label:>8s}  {'dev/sigma':>9s}  cz")
    for j in jobs:
        v, s = value(j, j[key], shots)
        z = f"{(v - j['exact']) / s:+9.2f}" if s else " " * 9
        print(f"  {j['name']:10s}  {j['exact']:+8.4f}  {v:+8.4f}  {z}  {j.get('cz', '')}")


def simulate(jobs, shots, cal=None, ro=None, seed=7):
    """Sample the compiled circuits on their active qubits only: noiseless, or with the calibration
    noise model when cal is given."""
    from qiskit_aer import AerSimulator
    out = []
    for j in jobs:
        small, act = compact(j["compiled"])
        if cal is None:
            sim = AerSimulator(seed_simulator=seed)
        else:
            names = [j["backend"].index_to_qubit_name(p) for p in act]
            sim = AerSimulator(method="density_matrix", noise_model=noise_model(names, cal, ro),
                               seed_simulator=seed)
        out.append(counts_to_ints(sim.run(small, shots=shots).result().get_counts()))
    return out


# ----------------------------------------------------------------------------- results file

def save(path, meta, jobs):
    rec = dict(meta)
    rec["jobs"] = [{k: v for k, v in j.items() if k not in ("circuit", "compiled", "backend")} for j in jobs]
    for j in rec["jobs"]:
        if "counts" in j:
            j["counts"] = {str(k): v for k, v in j["counts"].items()}
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path + ".tmp", "w") as fh:
        json.dump(rec, fh, indent=2)
    os.replace(path + ".tmp", path)


def collect(job, jobs, meta, out):
    t0 = time.time()
    res = job.result()
    for i, j in enumerate(jobs):
        j["counts"] = counts_to_ints(res.get_counts(i))
    meta["wait_s"] = round(time.time() - t0, 1)
    for attr in ("calibration_set_id",):
        v = getattr(getattr(res, "parameters", None), attr, None) if hasattr(res, "parameters") else None
        if v is not None:
            meta[attr] = str(v)
    tl = getattr(res, "timeline", None)
    if tl:
        meta["timeline"] = [{"status": str(getattr(e, "status", "")), "timestamp": str(getattr(e, "timestamp", ""))}
                            for e in tl]
    save(out, meta, jobs)


# ----------------------------------------------------------------------------- analysis

def analyze_cube(R, png):
    """Velocity and x, y, z position marginals of the 3D packet, with per-qubit readout correction."""
    from scipy.optimize import nnls
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    shots, n, npos = R["shots"], R["n_qubits"], R["npos"]
    J = {j["name"]: j for j in R["jobs"]}
    for j in J.values():
        j["counts"] = {int(k): v for k, v in j["counts"].items()}
    bit = lambda c, k: sum(v for i, v in c.items() if (i >> k) & 1) / sum(c.values())
    e01 = [bit(J["cal_0"]["counts"], k) for k in range(n)]
    e10 = [1 - bit(J["cal_1"]["counts"], k) for k in range(n)]
    M = [np.array([[1 - e01[k], e10[k]], [e01[k], 1 - e10[k]]]) for k in range(n)]
    print(f"{R['device']}  qubits {','.join(R['layout'])}  shots {shots}  job {R.get('job_id')}")
    print("readout P(1|0):", np.round(e01, 4).tolist())
    print("readout P(0|1):", np.round(e10, 4).tolist())

    rng = np.random.default_rng(3)
    ts = np.array(R["ts"])
    xs = np.arange(2 ** npos)
    rows = []
    print("\n   t   v exact    raw   corrected  sigma   CZ   axis: TVD raw / corrected / ref   <.> exact / raw")
    for t in ts:
        j = J[f"cube_t{t}"]
        c = j["counts"]
        nshot = sum(c.values())
        vr = 2 * bit(c, 1) - 1
        vc = (vr - e01[1] + e10[1]) / (1 - e01[1] - e10[1])
        s = math.sqrt(max(1 - vr * vr, 1e-12) / nshot)
        line = f"  {t:2d}  {j['exact']:+.3f}  {vr:+.3f}  {vc:+.3f}   {s:.3f}  {j.get('cz', ''):>3} {nshot:5d}"
        tv = []
        for a, ax_name in enumerate("xyz"):
            ks = [2 + a * npos + b for b in range(npos)]
            raw = np.zeros(2 ** npos)
            for i, v in c.items():
                raw[(i >> ks[0]) & (2 ** npos - 1)] += v / nshot
            A = np.ones((1, 1))
            for k in reversed(ks):
                A = np.kron(A, M[k])
            q, _ = nnls(A, raw)
            q /= q.sum()
            ex = np.array(j["exact_rho"][a])
            ref = np.mean([0.5 * np.abs(rng.multinomial(nshot, ex) / nshot - ex).sum() for _ in range(500)])
            tv.append((0.5 * np.abs(raw - ex).sum(), 0.5 * np.abs(q - ex).sum(), ref, ex @ xs, raw @ xs, ex, q))
            line += f"   {ax_name}: {tv[-1][0]:.3f}/{tv[-1][1]:.3f}/{ref:.3f}  {ex @ xs:.2f}/{raw @ xs:.2f}"
        print(line)
        rows.append((j["exact"], vr, vc, s, tv))

    fig = plt.figure(figsize=(11, 9))
    gt = fig.add_gridspec(1, 3, top=0.97, bottom=0.75, wspace=0.32)
    gb = fig.add_gridspec(3, len(ts), top=0.63, bottom=0.05, hspace=0.45, wspace=0.12)
    top = [fig.add_subplot(gt[0, k]) for k in range(3)]
    cols = ("C0", "C2", "C4")
    ex = np.array([r[0] for r in rows])
    top[0].plot(ts, ex, "k-o", label="exact")
    top[0].errorbar(ts, [r[1] for r in rows], [r[3] for r in rows], fmt="s", color="C0", capsize=3, label="raw")
    top[0].errorbar(ts + 0.06, [r[2] for r in rows], [r[3] for r in rows], fmt="^", color="C3", capsize=3,
                    label="readout-corrected")
    top[0].set_ylabel(r"$\langle\alpha_x\rangle$"); top[0].set_ylim(min(ex.min(), 0) - 0.2, 1.25)
    top[0].legend(loc="upper right", fontsize=7); top[0].set_title("(a) velocity")
    for a, (nm, col) in enumerate(zip("xyz", cols)):
        top[1].plot(ts, [r[4][a][3] for r in rows], "-", color=col, label=f"$\\langle {nm}\\rangle$ exact")
        top[1].plot(ts + 0.05 * (a - 1), [r[4][a][6] @ xs for r in rows], "o", color=col, mfc="none")
    top[1].plot([], [], "ko", mfc="none", label="device (corrected)")
    top[1].set_ylabel("mean position (sites)"); top[1].set_ylim(0, 3.2)
    top[1].legend(loc="upper left", fontsize=7, ncol=2); top[1].set_title("(b) mean position")
    for a, (nm, col) in enumerate(zip("xyz", cols)):
        top[2].plot(ts + 0.05 * (a - 1), [r[4][a][1] for r in rows], "o-", color=col, label=f"${nm}$")
    top[2].plot(ts, [np.mean([r[4][a][2] for a in range(3)]) for r in rows], "k--", label="shot noise")
    hi = max(r[4][a][1] for r in rows for a in range(3))
    top[2].set_ylabel("TVD from exact"); top[2].set_ylim(0, 1.6 * hi)
    top[2].legend(loc="upper left", fontsize=7, ncol=2); top[2].set_title("(c) marginal error")
    for x in top:
        x.set_xticks(ts); x.set_xlabel("step $t$")
    for a, nm in enumerate("xyz"):
        for k, t in enumerate(ts):
            x = fig.add_subplot(gb[a, k])
            x.bar(xs, rows[k][4][a][5], color="0.75", width=0.8)
            x.plot(xs, rows[k][4][a][6], "o", color="C3", ms=4)
            x.set_ylim(0, 1.05); x.set_xticks(xs)
            x.tick_params(labelsize=7)
            if a == 0:
                x.set_title(f"$t={t}$", fontsize=9)
            if k == 0:
                x.set_ylabel(f"$\\rho_{nm}$", fontsize=9)
            else:
                x.set_yticklabels([])
            if a == 2:
                x.set_xlabel("site", fontsize=8)
    fig.text(0.5, 0.675, "(d) marginal densities: exact (grey bars), device after readout correction (red)",
             ha="center", fontsize=9)
    fig.savefig(png, dpi=150, bbox_inches="tight")
    print(f"\nwrote {png}")


def analyze(path, png):
    from scipy.optimize import nnls
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    R = json.load(open(path))
    if R.get("instance") == "cube":
        return analyze_cube(R, png)
    shots = R["shots"]
    J = {j["name"]: j for j in R["jobs"]}
    for j in J.values():
        j["counts"] = {int(k): v for k, v in j["counts"].items()}
    n = R["n_qubits"]
    A = np.zeros((2 ** n, 2 ** n))
    for b in range(2 ** n):
        for i, v in J[f"cal_{b:0{n}b}"]["counts"].items():
            A[i, b] = v / shots
    print(f"{R['device']}  qubits {','.join(R['layout'])}  shots {shots}  job {R.get('job_id')}")
    print("readout P(read b | prepared b):", np.round(np.diag(A), 3).tolist())
    M = np.zeros((2, 2))                                # 2x2 confusion of q1, averaged over the others
    for a in (0, 1):
        cols = [b for b in range(2 ** n) if (b >> 1) & 1 == a]
        for r in (0, 1):
            M[r, a] = np.mean([A[[i for i in range(2 ** n) if (i >> 1) & 1 == r], b].sum() for b in cols])
    print(f"q1: P(1|0)={M[1, 0]:.4f}  P(0|1)={M[0, 1]:.4f}")

    ts = np.arange(R["tmax"] + 1)
    ex, raw, mit, sig = [], [], [], []
    for t in ts:
        j = J[f"alpha_t{t}"]
        p = np.array([j["counts"].get(0, 0), j["counts"].get(1, 0)]) / shots
        q = np.clip(np.linalg.solve(M, p), 0, None)
        q /= q.sum()
        ex.append(j["exact"]); raw.append(p[1] - p[0]); mit.append(q[1] - q[0])
        sig.append(math.sqrt(max(1 - (p[1] - p[0]) ** 2, 1e-12) / shots))
    ex, raw, mit, sig = map(np.array, (ex, raw, mit, sig))
    print("\nvelocity <alpha_x>(t)")
    print("   t   exact     raw    mitig    sigma   cz")
    for k, t in enumerate(ts):
        print(f"  {t:2d}  {ex[k]:+.4f}  {raw[k]:+.4f}  {mit[k]:+.4f}  {sig[k]:.4f}  {J[f'alpha_t{t}'].get('cz')}")
    print(f"  mean |raw - exact| {np.abs(raw - ex).mean():.4f}   mean |mitig - exact| {np.abs(mit - ex).mean():.4f}")

    xs = np.arange(2 ** R["npos"])
    rex, rraw, rmit = [], [], []
    for t in ts:
        j = J[f"dens_t{t}"]
        p = np.zeros(2 ** n)
        for i, v in j["counts"].items():
            p[i] = v / shots
        q, _ = nnls(A, p)
        q /= q.sum()
        rex.append(j["exact_rho"]); rraw.append(p.reshape(-1, 4).sum(1)); rmit.append(q.reshape(-1, 4).sum(1))
    rex, rraw, rmit = map(np.array, (rex, rraw, rmit))
    tv = lambda a, b: 0.5 * np.abs(a - b).sum(1)
    print("\ndensity rho(x,t)")
    print("   t  <x>exact  <x>raw  <x>mitig   TVD raw  TVD mitig   cz")
    for k, t in enumerate(ts):
        print(f"  {t:2d}   {rex[k] @ xs:.4f}  {rraw[k] @ xs:.4f}  {rmit[k] @ xs:.4f}    "
              f"{tv(rraw, rex)[k]:.4f}    {tv(rmit, rex)[k]:.4f}   {J[f'dens_t{t}'].get('cz')}")

    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    ax[0].plot(ts, ex, "k-o", label="exact")
    ax[0].errorbar(ts, raw, sig, fmt="s", color="C0", capsize=3, label="raw")
    ax[0].errorbar(ts + 0.08, mit, sig, fmt="^", color="C3", capsize=3, label="readout-mitigated")
    ax[0].set_xlabel("step $t$"); ax[0].set_ylabel(r"$\langle\alpha_x\rangle$")
    ax[0].set_ylim(-1.15, 1.35); ax[0].legend(loc="upper right", fontsize=8)
    ax[0].set_title("(a) velocity")
    ax[1].plot(ts, rex @ xs, "k-o", label="exact")
    ax[1].plot(ts, rraw @ xs, "s", color="C0", label="raw")
    ax[1].plot(ts + 0.08, rmit @ xs, "^", color="C3", label="readout-mitigated")
    ax[1].set_xlabel("step $t$"); ax[1].set_ylabel(r"$\langle x\rangle$")
    ax[1].set_ylim(0, 3.3); ax[1].legend(loc="upper right", fontsize=8)
    ax[1].set_title("(b) mean position")
    fig.tight_layout()
    fig.savefig(png, dpi=150)
    print(f"\nwrote {png}")


# ----------------------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--plan", action="store_true")
    mode.add_argument("--bell", action="store_true")
    mode.add_argument("--submit", action="store_true")
    mode.add_argument("--retrieve", metavar="JOB_ID")
    mode.add_argument("--analyze", action="store_true")
    ap.add_argument("--qc", default="garnet", help="garnet, emerald, or garnet:mock / emerald:mock")
    ap.add_argument("--instance", choices=["four", "long", "cube"], default="four",
                    help="four: 4 sites t=0..4; long: 4 sites t=0..12; cube: 4^3 packet t=0..4")
    ap.add_argument("--qubits", help="physical qubits in logical order, e.g. QB4,QB5,QB9,QB8")
    ap.add_argument("--calibration", choices=["file", "live"], default="live",
                    help="qubit choice for --submit: live metrics (default) or the school file")
    ap.add_argument("--exclude", default="", help="QB names to avoid, comma-separated")
    ap.add_argument("--shots", type=int, default=2000)
    ap.add_argument("--out", default=None, help="results JSON (default qlb_port/iqm_<qc>/results.json)")
    ap.add_argument("--png", default=None)
    ap.add_argument("--dd", action="store_true", help="server-side dynamical decoupling")
    ap.add_argument("--herald", action="store_true", help="heralding: keep shots whose qubits start in 0")
    ap.add_argument("--tag", default="", help="suffix for the results file, e.g. dd")
    a = ap.parse_args()

    base = a.qc.split(":")[0]
    suffix = {"four": "", "long": "_long", "cube": "_cube"}[a.instance] + (f"_{a.tag}" if a.tag else "")
    out = a.out or f"qlb_port/iqm_{a.qc.replace(':', '_')}/results{suffix}.json"
    if a.analyze:
        analyze(out, a.png or os.path.join(os.path.dirname(out), f"hw_iqm_{a.instance}.png"))
        return

    if a.instance == "cube":
        jobs, meta = build_cube_jobs()
    else:
        jobs, meta = build_jobs(tmax=12 if a.instance == "long" else 4)
    meta["instance"] = a.instance
    qlb = [j for j in jobs if j["kind"] != "cal"]
    inter = interaction(jobs)
    exclude = [_qb(q) for q in a.exclude.split(",") if q]
    print(f"{len(jobs)} circuits; interaction graph "
          f"{sorted(tuple(sorted(e)) + (c,) for e, c in inter.edges.items())} (pair, cz count summed)")

    if a.plan:
        # the mock environment gives the real topology of devices that have no local fake backend
        backend = remote_backend(a.qc, use_metrics=False) if a.qc.endswith(":mock") else fake_backend(base)
        cal = calibration_from_exa(os.path.join(SCHOOL, CAL_FILES[base]))
        print(f"school calibration {CAL_FILES[base]}: {len(cal.fro)} qubits, {len(cal.f2q)} couplers")
        layout = a.qubits.split(",") if a.qubits else choose_layout(inter, cal, exclude=exclude)
        compile_jobs(jobs, backend, layout)
        print(f"\ncompiled onto {layout} for {backend.name}: cz per circuit "
              f"{[j['cz'] for j in qlb]} (all-to-all {[j['cz_all_to_all'] for j in qlb]})")
        for j, c in zip(qlb, simulate(qlb, a.shots)):
            j["sim"] = c
        report(qlb, "sim", a.shots, "noiseless")
        for j, c in zip(qlb, simulate(qlb, a.shots, cal=cal, ro=readout_errors(os.path.join(SCHOOL, CAL_FILES[base])))):
            j["noisy"] = c
        report(qlb, "noisy", a.shots, "cal. model")
        return

    if a.bell:
        jobs = [bell_job()]
    backend = remote_backend(a.qc, use_metrics=True)
    print(f"backend {backend.name}: {backend.num_qubits} qubits")
    if a.qubits:
        layout = a.qubits.split(",")
    elif a.calibration == "live" and not a.qc.endswith(":mock"):
        cal = calibration_from_backend(backend)
        print(f"live metrics: {len(cal.fro)} qubits, {len(cal.f2q)} couplers")
        layout = choose_layout(inter if not a.bell else S.interaction_from_edges("0-1"), cal, exclude=exclude)
    else:
        cal = calibration_from_exa(os.path.join(SCHOOL, CAL_FILES[base]))
        layout = choose_layout(inter if not a.bell else S.interaction_from_edges("0-1"), cal, exclude=exclude)
    compile_jobs(jobs, backend, layout)
    meta.update({"device": a.qc, "layout": layout, "shots": a.shots, "server": SERVER,
                 "dd": a.dd, "herald": a.herald})

    if a.retrieve:
        job = backend.retrieve_job(a.retrieve)
        meta["job_id"] = a.retrieve
    else:
        if a.bell:
            out = os.path.join(os.path.dirname(out), "bell.json")
        print(f"submitting {len(jobs)} circuits x {a.shots} shots to {a.qc} on {layout}")
        from iqm.iqm_client import CircuitCompilationOptions, DDMode, HeraldingMode
        opts = CircuitCompilationOptions(dd_mode=DDMode.ENABLED if a.dd else DDMode.DISABLED,
                                         heralding_mode=HeraldingMode.ZEROS if a.herald else HeraldingMode.NONE)
        job = backend.run([j["compiled"] for j in jobs], shots=a.shots, circuit_compilation_options=opts)
        meta["job_id"] = str(job.job_id())
        meta["submitted"] = time.strftime("%Y-%m-%dT%H:%M:%S%z")
        save(out, meta, jobs)
        print(f"job {meta['job_id']} saved to {out}; waiting for results")
    collect(job, jobs, meta, out)
    report(jobs if a.bell else qlb, "counts", a.shots, "QPU")
    print(f"\nresults written to {out}")


if __name__ == "__main__":
    main()
