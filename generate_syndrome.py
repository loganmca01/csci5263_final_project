#!/usr/bin/env python3
"""Generate surface-code syndromes for the Promatch / Astrea-G / PyMatching study.

Usage:
    python generate_syndrome.py DISTANCE NUM_SYNDROMES OUTPUT_FILE [options]

Output format (identical to Promatch's qpd::write_vector_of_vectors, read back
by qpd::read_vector_of_vectors + qpd::syndrome_decompressed): one syndrome per
line, the indices of the flipped detectors in ascending order, each followed by
a space. If the injected error flips the logical observable, index
n_detectors = (d+1)(d^2-1)/2 is appended, which is the observable bit that
Promatch's decoders compare their correction against.

A sidecar CSV (OUTPUT_FILE + ".meta.csv") records, per line: id, injected k,
Hamming weight, observable flip.

Circuit: this reproduces what Promatch's experiments build with
    qrc::build_circuit(d, 0, 0, true, true, false, 0, d, p, 0, 0, 0, -1, -1, -1, meas_er)
using its modified Stim: rotated memory-Z, d rounds, uniform circuit-level noise
p (reset flips use meas_er), detectors on Z stabilizers only, and the logical
observable defined as the parity of *all* d^2 data-qubit measurements. Pip Stim's
stim.Circuit.generated differs in layout, detectors and observable, so the repo's
generator is ported here instead. Its DEM was checked to be identical to the
vendored Stim's at d = 5, 9 and 13.

Sampling: Promatch's rare-event method (bbsim::BucketBasedSim). The DEM is
turned into the repo's decoding graph (qrc::to_decoding_graph). Each syndrome
comes from k distinct graph edges, drawn without replacement with probability
proportional to edge error probability. Only syndromes with Hamming weight
>= --min-hw are kept (the decoders are all exact below 11). The requested count
is split evenly across the chosen k values.

To decode the same syndromes with PyMatching:
    from generate_syndrome import build_promatch_circuit, load_syndromes
    circ = build_promatch_circuit(d, p)
    m = pymatching.Matching.from_detector_error_model(circ.detector_error_model(decompose_errors=True))
    dets, obs = load_syndromes(path, circ.num_detectors)
    fails = (m.decode_batch(dets)[:, 0] != obs)
"""

import argparse
import math
import sys

import numpy as np
import stim

BOUNDARY = -1


# --------------------------------------------------------------------------- circuit

def build_promatch_circuit(distance: int, p: float = 1e-4, meas_er: float | None = None) -> stim.Circuit:
    """Port of the repo's modified generator (quarch/stim/src/stim/gen/gen_surface_code.cc,
    rotated memory-Z, no SWAP-LRU, both_stabilizers=false) with build_circuit's noise.

    Same qubit layout, gate order, noise and detector order as the repo, so the DEM
    is identical. Only detector coordinates differ: the third coordinate here is the
    round index (0..d) rather than the repo's 0/1.
    """
    if meas_er is None:
        meas_er = p
    d = distance
    data = sorted((2 * x + 1, 2 * y + 1) for x in range(d) for y in range(d))
    x_meas, z_meas = [], []
    for x in range(d + 1):
        for y in range(d + 1):
            parity = x % 2 != y % 2
            if (x in (0, d) and parity) or (y in (0, d) and not parity):
                continue
            (x_meas if parity else z_meas).append((2 * x, 2 * y))

    def index(q):
        qx, qy = q
        return int(qx + (qy - qx % 2) * (d + 0.5))

    q2p = {index(q): q for q in data + x_meas + z_meas}
    data_q = sorted(index(q) for q in data)
    xm_q = sorted(index(q) for q in x_meas)
    zm_q = sorted(index(q) for q in z_meas)
    meas_q = xm_q + zm_q
    D, M = len(data_q), len(meas_q)
    data_order = {q2p[q]: i for i, q in enumerate(data_q)}
    meas_order = {q2p[q]: i for i, q in enumerate(meas_q)}

    z_order = [(1, 1), (1, -1), (-1, 1), (-1, -1)]
    x_order = [(1, 1), (-1, 1), (1, -1), (-1, -1)]
    data_set = set(data)
    cnots = []
    for k in range(4):
        t = []
        for m in x_meas:
            dq = (m[0] + x_order[k][0], m[1] + x_order[k][1])
            if dq in data_set:
                t += [index(m), index(dq)]
        for m in z_meas:
            dq = (m[0] + z_order[k][0], m[1] + z_order[k][1])
            if dq in data_set:
                t += [index(dq), index(m)]
        cnots.append(t)

    def noisy(c, name, targets, prob):
        if prob > 0:
            c.append(name, targets, prob)

    cycle = stim.Circuit()
    cycle.append("TICK")
    noisy(cycle, "DEPOLARIZE1", data_q, p)          # before_round_data_depolarization
    cycle.append("H", xm_q)
    noisy(cycle, "DEPOLARIZE1", xm_q, p)            # after_clifford_sq_depolarization
    for t in cnots:
        cycle.append("TICK")
        cycle.append("CNOT", t)
        noisy(cycle, "DEPOLARIZE2", t, p)           # after_clifford_depolarization
    cycle.append("TICK")
    cycle.append("H", xm_q)
    noisy(cycle, "DEPOLARIZE1", xm_q, p)
    cycle.append("TICK")
    noisy(cycle, "X_ERROR", meas_q, p)              # before_measure_flip_probability
    cycle.append("MR", meas_q)
    noisy(cycle, "X_ERROR", meas_q, meas_er)        # after_reset_flip_probability

    c = stim.Circuit()
    for q in sorted(q2p):
        c.append("QUBIT_COORDS", [q], list(q2p[q]))
    c.append("R", data_q)
    noisy(c, "X_ERROR", data_q, meas_er)
    c.append("R", meas_q)
    noisy(c, "X_ERROR", meas_q, meas_er)
    c += cycle
    for q in zm_q:
        x, y = q2p[q]
        c.append("DETECTOR", [stim.target_rec(-(M - meas_order[(x, y)]))], [x, y, 0])
    # Rounds 2..d as a REPEAT block, as in the repo: Stim's loop folding splits and
    # merges DEM errors differently from an unrolled circuit, which would change
    # the decoding graph.
    body = cycle.copy()
    body.append("SHIFT_COORDS", [], [0, 0, 1])
    for q in zm_q:
        x, y = q2p[q]
        k = M - meas_order[(x, y)]
        body.append("DETECTOR", [stim.target_rec(-k), stim.target_rec(-(k + M))], [x, y, 0])
    if d > 1:
        c += body * (d - 1)
        c.append("SHIFT_COORDS", [], [0, 0, 1])

    noisy(c, "X_ERROR", data_q, p)
    c.append("M", data_q)
    for q in zm_q:
        x, y = q2p[q]
        recs = [D - data_order[(x + dx, y + dy)] for dx, dy in z_order if (x + dx, y + dy) in data_set]
        recs.append(D + M - meas_order[(x, y)])
        c.append("DETECTOR", [stim.target_rec(-k) for k in sorted(recs)], [x, y, 0])  # t = d after shifts
    c.append("OBSERVABLE_INCLUDE", [stim.target_rec(-k) for k in range(1, D + 1)], 0)

    expected = (d + 1) * (d * d - 1) // 2
    if c.num_detectors != expected:
        raise RuntimeError(f"built {c.num_detectors} detectors, Promatch expects {expected}")
    return c


# --------------------------------------------------------------------------- decoding graph

def decoding_graph_edges(circuit: stim.Circuit):
    """Edges as built by qrc::to_decoding_graph.

    Returns arrays (d1, d2, prob, obs); d2 == BOUNDARY for boundary edges.
    Each decomposed component of a DEM error is its own edge with the error's full
    probability. Parallel edges with equal observable frames are combined
    p = p1(1-p2) + p2(1-p1); with different frames the later one replaces the
    earlier, as the repo's graph does.
    """
    dem = circuit.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
    edges: dict[tuple[int, int], tuple[float, frozenset]] = {}

    def add(prob, dets, frames):
        if prob == 0 or len(dets) == 0 or len(dets) > 2:
            return
        key = (dets[0], BOUNDARY) if len(dets) == 1 else (min(dets), max(dets))
        frames = frozenset(frames)
        old = edges.get(key)
        if old is not None and old[1] == frames:
            prob = prob * (1 - old[0]) + old[0] * (1 - prob)
        edges[key] = (prob, frames)

    for inst in dem.flattened():
        if inst.type != "error":
            continue
        prob = inst.args_copy()[0]
        dets, frames = [], set()
        for t in inst.targets_copy():
            if t.is_separator():
                add(prob, dets, frames)
                dets, frames = [], set()
            elif t.is_relative_detector_id():
                dets.append(t.val)
            elif t.is_logical_observable_id():
                frames.add(t.val)
        add(prob, dets, frames)

    keys = list(edges)
    d1 = np.array([k[0] for k in keys], dtype=np.int64)
    d2 = np.array([k[1] for k in keys], dtype=np.int64)
    prob = np.array([edges[k][0] for k in keys])
    obs = np.array([0 in edges[k][1] for k in keys], dtype=bool)
    return d1, d2, prob, obs


def prob_k(prob: np.ndarray, k_max: int) -> np.ndarray:
    """P(exactly k edges fire), same recurrence as BucketBasedSim."""
    pk = np.zeros(k_max + 1)
    pk[0] = 1.0
    for pj in prob:
        pk[1:] = pk[:-1] * pj + pk[1:] * (1 - pj)
        pk[0] *= 1 - pj
    return pk


# --------------------------------------------------------------------------- sampling

def sample_batch(k, batch, d1, d2, prob, eobs, n_det, rng):
    """Draw `batch` syndromes of k distinct edges each (weighted, no replacement)."""
    # Gumbel top-k == successive weighted sampling without replacement,
    # the same distribution as BucketBasedSim's draw-and-reject loop.
    keys = np.log(prob)[None, :] + rng.gumbel(size=(batch, len(prob)))
    chosen = np.argpartition(-keys, k - 1, axis=1)[:, :k]

    rows = np.repeat(np.arange(batch), k)
    a, b = d1[chosen].ravel(), d2[chosen].ravel()
    b = np.where(b == BOUNDARY, n_det, b)         # column n_det = scratch for boundary
    width = n_det + 1
    counts = np.bincount(rows * width + a, minlength=batch * width)
    counts += np.bincount(rows * width + b, minlength=batch * width)
    det = (counts.reshape(batch, width)[:, :n_det] & 1).astype(bool)
    obs = (eobs[chosen].sum(axis=1) & 1).astype(bool)
    return det, obs


def choose_k_values(pk, min_hw, expected_ler, rel_cutoff):
    """k values able to reach min_hw whose bucket probability is not negligible
    next to the target LER (P(k) >= rel_cutoff * expected_ler)."""
    k_lo = max(1, math.ceil(min_hw / 2))          # each edge flips at most 2 detectors
    ks = [k for k in range(k_lo, len(pk)) if pk[k] >= rel_cutoff * expected_ler]
    if not ks:
        raise SystemExit("no k passes the probability cutoff; pass --k explicitly")
    return ks


def load_syndromes(path: str, n_detectors: int):
    """Read a syndrome file back as (bool[n, n_detectors], bool[n]) for PyMatching."""
    with open(path) as fh:
        lines = [line.split() for line in fh if line.strip()]
    det = np.zeros((len(lines), n_detectors), dtype=bool)
    obs = np.zeros(len(lines), dtype=bool)
    for i, toks in enumerate(lines):
        for t in map(int, toks):
            if t == n_detectors:
                obs[i] = True
            else:
                det[i, t] = True
    return det, obs


# --------------------------------------------------------------------------- main

def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("distance", type=int, help="code distance (odd); rounds = distance")
    ap.add_argument("num_syndromes", type=int, help="number of syndromes to write")
    ap.add_argument("output", help="syndrome file to write (Promatch format)")
    ap.add_argument("--p", type=float, default=1e-4, help="physical error rate (default 1e-4)")
    ap.add_argument("--meas-er", type=float, default=None,
                    help="reset-flip rate passed as Promatch's meas_er (default = p)")
    ap.add_argument("--min-hw", type=int, default=11,
                    help="keep only syndromes with Hamming weight >= this (default 11; 0 keeps all)")
    ap.add_argument("--k", type=int, nargs="+", default=None,
                    help="injected error counts to stratify over (default: chosen automatically)")
    ap.add_argument("--k-cutoff", type=float, default=1e-3,
                    help="auto-k keeps k with P(k) >= this * expected LER (default 1e-3)")
    ap.add_argument("--seed", type=int, default=None, help="RNG seed")
    ap.add_argument("--save-circuit", metavar="PATH", help="also write the circuit as a .stim file")
    args = ap.parse_args(argv)

    d, p = args.distance, args.p
    if d < 3 or d % 2 == 0:
        ap.error("distance must be odd and >= 3")

    circuit = build_promatch_circuit(d, p, args.meas_er)
    n_det = circuit.num_detectors
    d1, d2, prob, eobs = decoding_graph_edges(circuit)

    # Same target-LER formula the repo uses to size its k buckets.
    expected_ler = 0.03 * (p / 0.0054) ** ((d + 1) // 2)
    pk = prob_k(prob, 60)
    ks = args.k or choose_k_values(pk, args.min_hw, expected_ler, args.k_cutoff)
    if min(ks) < 1:
        ap.error("k must be >= 1")

    rng = np.random.default_rng(args.seed)
    per_k = [args.num_syndromes // len(ks) + (i < args.num_syndromes % len(ks)) for i in range(len(ks))]
    batch = max(64, int(4e6 // len(prob)))

    log = lambda *a: print(*a, file=sys.stderr)
    log(f"d={d} p={p:g} detectors={n_det} edges={len(prob)} expected_LER={expected_ler:.2e} "
        f"min_hw={args.min_hw}")
    log(f"{'k':>4} {'P(k)':>10} {'P(hw>=min|k)':>13} {'kept':>7} {'mean_hw':>8} {'obs_flip':>8}")

    rows = []                                     # (k, sorted flipped dets, obs)
    for k, want in zip(ks, per_k):
        kept, tried, passed, hw_sum, n_obs = 0, 0, 0, 0, 0
        while kept < want:
            det, obs = sample_batch(k, batch, d1, d2, prob, eobs, n_det, rng)
            hw = det.sum(axis=1)
            ok = np.flatnonzero(hw >= args.min_hw)
            tried += batch; passed += len(ok)
            for i in ok[: want - kept]:
                rows.append((k, np.flatnonzero(det[i]), bool(obs[i])))
                kept += 1; hw_sum += hw[i]; n_obs += obs[i]
            if kept == 0 and tried >= 200 * batch:
                raise SystemExit(f"k={k}: no syndrome with hw >= {args.min_hw} in {tried} tries")
        log(f"{k:>4} {pk[k]:>10.2e} {passed / tried if tried else float('nan'):>13.3f} {kept:>7} "
            f"{hw_sum / max(kept, 1):>8.1f} {n_obs / max(kept, 1):>8.3f}")

    with open(args.output, "w") as fh:
        for _, dets, obs in rows:
            fh.write("".join(f"{x} " for x in dets) + (f"{n_det} " if obs else "") + "\n")
    with open(args.output + ".meta.csv", "w") as fh:
        fh.write("id,k,hw,obs_flip\n")
        for i, (k, dets, obs) in enumerate(rows):
            fh.write(f"{i},{k},{len(dets)},{int(obs)}\n")
    if args.save_circuit:
        circuit.to_file(args.save_circuit)
    log(f"wrote {len(rows)} syndromes to {args.output} (+ .meta.csv)")


if __name__ == "__main__":
    main()
