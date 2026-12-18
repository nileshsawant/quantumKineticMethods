"""
Feasibility of larger QLB runs on IQM Garnet, estimated offline (no server contact).
===================================================================================

Each candidate circuit is compiled for Garnet (fake backend with the real coupling map) on qubits chosen
from the school calibration: a SWAP-free chain if one exists, otherwise the cheapest of several SABRE
routings. It is then simulated with a noise model built from the same calibration (depolarizing errors
from the randomized-benchmarking fidelities of every single-qubit gate and CZ, plus each qubit's
measured readout errors). The model is first checked against the four-site hardware run of
qlb_port/iqm_garnet/results.json.

Usage:
    PYTHONPATH=. /projects/hpcapps/nsawant/qcBac/lbmQC/envs/iqm/bin/python -m qlb_port.iqm_feasibility
"""

import json
import math
import re

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import StatePreparation, UnitaryGate
from qiskit.quantum_info import Statevector
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, ReadoutError, depolarizing_error

from . import operators as ops
from . import run_hardware_zitterbewegung as H
from . import run_iqm as R
from . import select_qubits as S
from . import sweep, threed

CAL = "iqmErrorCorrectionSchool/calibration_winter_school_2026_12_17_Garnet.json"
SHOTS = 2000


def readout_errors(path):
    e = {}
    for o in json.load(open(path))["observations"]:
        m = re.fullmatch(r"metrics\.ssro\.measure\.constant\.QB(\d+)\.error_(0_to_1|1_to_0)", o["dut_field"])
        if m and not o.get("invalid"):
            e.setdefault(int(m.group(1)), {})[m.group(2)] = o["value"]
    return e


def compact(tq):
    """Drop idle qubits: (small circuit, physical index of each of its qubits)."""
    act = sorted({tq.find_bit(q).index for i in tq.data for q in i.qubits if i.operation.name != "barrier"})
    pos = {p: k for k, p in enumerate(act)}
    qc = QuantumCircuit(len(act), tq.num_clbits)
    for i in tq.data:
        if i.operation.name == "barrier":
            continue
        qc.append(i.operation, [pos[tq.find_bit(q).index] for q in i.qubits],
                  [tq.find_bit(c).index for c in i.clbits])
    return qc, act


def noise_model(phys, cal, ro):
    """Noise model on the compacted qubits; phys[k] is the backend index (QB number - 1) of qubit k."""
    nm = NoiseModel(basis_gates=["r", "cz"])
    for k, p in enumerate(phys):
        qb = p + 1
        nm.add_quantum_error(depolarizing_error(min(2 * (1 - cal.f1q.get(qb, 0.999)), 1), 1), "r", [k])
        e = ro.get(qb, {"0_to_1": 0.02, "1_to_0": 0.03})
        nm.add_readout_error(ReadoutError([[1 - e["0_to_1"], e["0_to_1"]], [e["1_to_0"], 1 - e["1_to_0"]]]), [k])
    for a, pa in enumerate(phys):
        for b, pb in enumerate(phys):
            f = cal.f2q.get(frozenset((pa + 1, pb + 1)))
            if a != b and f:
                nm.add_quantum_error(depolarizing_error(min(4 / 3 * (1 - f), 1), 2), "cz", [a, b])
    return nm


def compile_best(qc, backend, cal, seeds=8):
    """SWAP-free pinned layout if one exists, otherwise the SABRE routing with the fewest CZ."""
    logical = transpile(qc, basis_gates=R.NATIVE, optimization_level=3, seed_transpiler=1)
    inter = S.interaction_from_qiskit(logical)
    inter.measured = set(range(qc.num_qubits))
    res = S.select_layouts(inter, cal, top=1)
    cands = []
    if res:
        lay = [p - 1 for p in res[0][1]]
        cands.append(transpile(qc, backend, initial_layout=lay, optimization_level=3, seed_transpiler=1))
    else:
        for s in range(seeds):
            cands.append(transpile(qc, backend, layout_method="sabre", routing_method="sabre",
                                   optimization_level=3, seed_transpiler=s))
    best = min(cands, key=lambda t: sum(1 for i in t.data if i.operation.name == "cz"))
    n_all = sum(1 for i in logical.data if i.operation.num_qubits == 2)
    return best, n_all, bool(res)


def run(qc_meas, backend, cal, ro, seed=11):
    tq, n_all, swapfree = compile_best(qc_meas, backend, cal)
    small, phys = compact(tq)
    nm = noise_model(phys, cal, ro)
    sim = AerSimulator(method="density_matrix", noise_model=nm, seed_simulator=seed)
    counts = R.counts_to_ints(sim.run(small, shots=SHOTS).result().get_counts())
    ncz = sum(1 for i in tq.data if i.operation.name == "cz")
    succ = math.prod((cal.f2q[frozenset((phys[small.find_bit(i.qubits[0]).index] + 1,
                                         phys[small.find_bit(i.qubits[1]).index] + 1))])
                     for i in small.data if i.operation.name == "cz")
    return counts, ncz, n_all, swapfree, succ, [f"QB{p + 1}" for p in phys]


def measured(qc):
    m = QuantumCircuit(qc.num_qubits, qc.num_qubits)
    m.compose(qc, inplace=True)
    m.measure(range(qc.num_qubits), range(qc.num_qubits))
    return m


def velocity_from(counts):
    tot = sum(counts.values())
    return sum(c * (1 if (i >> 1) & 1 else -1) for i, c in counts.items()) / tot


def x_marginal_from(counts, n_pos, n):
    rho = np.zeros(2 ** n_pos)
    for i, c in counts.items():
        rho[(i >> 2) & (2 ** n_pos - 1)] += c
    return rho / rho.sum()


def tvd_ref(p, rng, reps=400):
    return float(np.mean([0.5 * np.abs(rng.multinomial(SHOTS, p) / SHOTS - p).sum() for _ in range(reps)]))


# ----------------------------------------------------------------------------- candidates

def gaussian(n_pos, k0=0.5):
    N = 2 ** n_pos
    x = np.arange(N)
    env = np.exp(-(x - N / 4) ** 2 / (2 * (N / 8) ** 2) + 1j * k0 * x)
    return env / np.linalg.norm(env)


def packet(dim, n_pos, steps, m_tilde, velocity):
    """The packet of the Guppy study (guppy_port.instance), without importing guppylang."""
    w, v = np.linalg.eigh(ops.ALPHA_X)
    spinor = v[:, np.argmax(w)]
    step = (sweep.sweep_circuit("x", n_pos, m_tilde=m_tilde, streaming_method="fourier") if dim == 1
            else threed.sweep3d_circuit(n_pos, n_pos, n_pos, m_tilde=m_tilde, streaming_method="fourier"))
    qc = QuantumCircuit(step.num_qubits)
    qc.append(StatePreparation(spinor), [0, 1])
    for a in range(dim):
        qc.append(StatePreparation(gaussian(n_pos)), list(range(2 + a * n_pos, 2 + (a + 1) * n_pos)))
    for _ in range(steps):
        qc.compose(step, inplace=True)
    if velocity:
        qc.append(UnitaryGate(np.linalg.inv(ops.X_ROTATION)), [0, 1])
    return qc


def mode_velocity(n_pos, steps, m=0.8):
    """Plane-wave Zitterbewegung state of Section 4 (exact amplitude 1) with readout rotation, unmeasured."""
    psi, _ = H.mode_state(n_pos, 0.0, m)
    qc = H._prep(n_pos, psi)
    step = sweep.sweep_circuit("x", n_pos, m_tilde=m, streaming_method="fourier")
    for _ in range(steps):
        qc.compose(step, inplace=True)
    qc.append(UnitaryGate(H._RINV), [0, 1])
    return qc


def main():
    backend = R.fake_backend("garnet")
    cal = R.calibration_from_exa(CAL)
    ro = readout_errors(CAL)
    rng = np.random.default_rng(3)

    print("== model check against the four-site hardware run (same qubits, same circuits)")
    hw = json.load(open("qlb_port/iqm_garnet/results.json"))
    jobs, _ = R.build_jobs(readout_cal=False)
    R.compile_jobs(jobs, backend, hw["layout"])
    hwj = {j["name"]: j for j in hw["jobs"]}
    for j in jobs:
        small, phys = compact(j["compiled"])
        sim = AerSimulator(method="density_matrix", noise_model=noise_model(phys, cal, ro), seed_simulator=5)
        c = R.counts_to_ints(sim.run(small, shots=SHOTS).result().get_counts())
        v_model, _ = R.value(j, c, SHOTS)
        v_hw, s = R.value(j, {int(k): n for k, n in hwj[j["name"]]["counts"].items()}, SHOTS)
        print(f"  {j['name']:9s} exact {j['exact']:+.3f}  model {v_model:+.3f}  hardware {v_hw:+.3f}  (sigma {s:.3f})")

    print("\n== candidates (2000 shots, noise model from the school calibration)")
    print(f"  {'case':34s} {'qubits':>6s} {'CZ':>4s} {'CZ a2a':>6s} {'no-swap':>7s} {'P(no CZ err)':>12s}  result")
    cases = []
    for t in (4, 6, 8, 10, 12):
        cases.append((f"4 sites, velocity, t={t}", 2, mode_velocity(2, t), "vel_mode"))
    for t in (1, 2, 4, 6, 8):
        cases.append((f"8 sites, velocity, t={t}", 3, mode_velocity(3, t), "vel_mode"))
    for t in (1, 2, 4, 6, 8, 10):
        cases.append((f"16 sites packet, velocity, t={t}", 4, packet(1, 4, t, 0.3, True), "vel"))
    for t in (2, 4, 8):
        cases.append((f"16 sites packet, density, t={t}", 4, packet(1, 4, t, 0.3, False), "dens"))
    for t in (1, 2, 4):
        cases.append((f"4^3 packet, x-marginal, t={t}", 2, packet(3, 2, t, 0.3, False), "dens"))
    for name, n_pos, qc, kind in cases:
        p = np.abs(Statevector(qc).data) ** 2
        counts, ncz, n_all, swapfree, succ, phys = run(measured(qc), backend, cal, ro)
        if kind.startswith("vel"):
            ex = float(sum(pi * (1 if (i >> 1) & 1 else -1) for i, pi in enumerate(p)))
            v = velocity_from(counts)
            s = math.sqrt(max(1 - v * v, 1e-12) / SHOTS)
            out = f"v exact {ex:+.3f} model {v:+.3f} ({(v - ex) / s:+.1f} sigma)"
        else:
            rx = x_marginal_from({i: c for i, c in enumerate(p)}, n_pos, qc.num_qubits)
            mx = x_marginal_from(counts, n_pos, qc.num_qubits)
            xs = np.arange(len(rx))
            out = (f"TVD {0.5 * np.abs(mx - rx).sum():.3f} (ref {tvd_ref(rx, rng):.3f}), "
                   f"<x> exact {rx @ xs:.2f} model {mx @ xs:.2f}, uniform-TVD {0.5 * np.abs(rx - 1 / len(rx)).sum():.2f}")
        print(f"  {name:34s} {qc.num_qubits:6d} {ncz:4d} {n_all:6d} {str(swapfree):>7s} {succ:12.3f}  {out}",
              flush=True)


if __name__ == "__main__":
    main()
