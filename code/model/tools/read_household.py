#!/usr/bin/env python3
"""Read one pinned saved household state; this never imports or solves the model."""
import argparse
import hashlib
import json
import os
from pathlib import Path

os.environ.update({k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                                     "MKL_NUM_THREADS", "NUMBA_NUM_THREADS",
                                     "VECLIB_MAXIMUM_THREADS")})
import numpy as np

CASE = (Path(__file__).resolve().parents[3] / "output/model/review_bundle_estate_a"
        / "Estate_A_Overnight_Chain11_Review/output/model/local_solution/cases"
        / "20261005T182914056402Z_a150bbb2")
SHA256 = "e5d1a7a2680958b172cd9375d194e898b9d726d54f75c1b4432da0368d3f4a52"


def load_case():
    """Return checked metadata and the native NumPy archive path."""
    archive, metadata, contract = CASE / "native_result.npz", CASE / "metadata.json", CASE / "input_contract.json"
    if not all(x.is_file() for x in (archive, metadata, contract)):
        raise FileNotFoundError(f"Pinned case is incomplete: {CASE}")
    with archive.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    metadata_digest = hashlib.sha256(metadata.read_bytes()).hexdigest()
    meta, con = json.loads(metadata.read_text()), json.loads(contract.read_text())
    if digest != SHA256 or meta.get("native_result_sha256") != SHA256:
        raise RuntimeError("native_result.npz changed: SHA256 pin does not match")
    if metadata_digest != "b8da08b4b475d4792a94e46cb61551e9c8295af475b1d2dd7bedfedce4e031d6":
        raise RuntimeError("metadata.json changed: SHA256 pin does not match")
    p = meta["serialized"]["P"]["__namespace__"]
    source = con.get("parameter_file", {}).get("provenance", {}).get("source", "")
    if "chain11" not in source or con.get("closure") != "population_one" or p.get("birth_count_choice_cap") != 1:
        raise RuntimeError("Pinned case is not chain 11, population_one, one-intended-birth")
    return meta, archive


def read_array(meta, archive, section, name):
    """Read one serialized field (not the whole solution) for interactive use."""
    key = meta["serialized"][section]["__namespace__"][name]["__array__"]
    with np.load(archive, allow_pickle=False) as saved:
        return saved[key]


def fecundity(p, j):
    """Copy engine/parameters.py's age-index conception-probability formula."""
    age = p["age_start"] + j * p["da"]
    w1, w2 = p.get("fecundity_omega1", 0.0), p.get("fecundity_omega2", 0.0)
    if w1 == 0:
        return 1.0
    pi = np.clip(1.0 - w1 * np.exp(w2 * (age - p["age_start"])), 0.0, 1.0)
    decay = p.get("fecundity_terminal_decay", 0.0)
    if decay < 0 or not np.isfinite(decay):
        raise ValueError("Invalid fecundity_terminal_decay in metadata")
    if decay:
        pi *= np.exp(-decay * max(age - p.get("fecundity_tail_start_age", 40.0), 0.0))
    return 0.0 if age >= p.get("fecundity_terminal_age", 45.0) else float(pi)


def read_two_rows(meta, archive, name, wealth_index, age_index):
    """Read one policy field at childless and first-birth states."""
    values = read_array(meta, archive, "solution", name)
    return [float(values[wealth_index, 0, 0, age_index, 4, n, m])
            for n, m in ((0, 0), (1, 1))]


def main(age_index, wealth_index):
    meta, archive = load_case()
    p = meta["serialized"]["P"]["__namespace__"]
    if not 1 <= age_index <= 5:
        raise ValueError("--age-index must be in 1..5")
    bg, zg = read_array(meta, archive, "solution", "b_grid"), read_array(meta, archive, "P", "z_grid")
    if not 0 <= wealth_index < len(bg):
        raise ValueError(f"--wealth-index must be in 0..{len(bg)-1}")
    j, b, z = age_index, float(bg[wealth_index]), float(zg[4])
    pre = read_array(meta, archive, "solution", "birth_count_pre_distribution")
    source_mass = float(pre[wealth_index, 0, 0, j, 4, 0, 0])
    risk = float(pre[:, :, 0, j, :, 0, 0].sum())
    pre_slice = pre[:, :, 0, j, :, 0, 0].copy()
    del pre
    if source_mass <= 0:
        raise ValueError("Requested childless renter state is unoccupied")
    action = read_array(meta, archive, "solution", "birth_count_action_probs")
    p_try = float(action[wealth_index, 0, 0, j, 4, 0, 0, 1])
    del action
    realized = read_array(meta, archive, "solution", "birth_count_realized_probs")
    p_birth = float(realized[wealth_index, 0, 0, j, 4, 0, 0, 1])
    births = float(np.sum(pre_slice * realized[:, :, 0, j, :, 0, 0, 1]))
    del realized
    tagged = read_array(meta, archive, "solution", "birth_count_first_birth_tagged_distribution")
    tagged_mass = float(tagged[wealth_index, 0, 0, j, 4, 1, 1])
    del tagged
    reported = read_array(meta, archive, "solution", "birth_count_births_by_order_by_age")
    reported_births = float(reported[0, j])
    del reported
    for name, probability in (("P(try)", p_try), ("P(birth)", p_birth)):
        if not np.isfinite(probability) or not 0.0 <= probability <= 1.0:
            raise RuntimeError(f"{name} must be finite and in [0, 1], got {probability}")
    if not np.isclose(p_birth, p_try * fecundity(p, j), rtol=0, atol=2e-12):
        raise RuntimeError("P(birth) != P(try) * pi")
    if not np.isclose(tagged_mass, source_mass * p_birth, rtol=0, atol=2e-12):
        raise RuntimeError("First-birth tagged mass does not match source mass times P(birth)")
    if not np.isclose(births, reported_births, rtol=0, atol=2e-12):
        raise RuntimeError("Reconstructed first births do not match the saved count")
    tp = read_array(meta, archive, "solution", "tenure_probs")
    rows = [tp[wealth_index, 0, 0, j, 4, n, m].copy() for n, m in ((0, 0), (1, 1))]
    del tp
    for index, row in enumerate(rows):
        if not np.all(np.isfinite(row)) or np.any((row < 0.0) | (row > 1.0)):
            raise RuntimeError(f"Tenure probabilities in row {index} must be finite and in [0, 1]")
    buy = [float(row[1:].sum()) for row in rows]
    if any(not np.isclose(row.sum(), 1.0, rtol=0, atol=2e-6) for row in rows):
        raise RuntimeError("An occupied tenure-probability row is not normalized")
    c = read_two_rows(meta, archive, "c_pol", wealth_index, j)
    h = read_two_rows(meta, archive, "hR_pol", wealth_index, j)
    bp = read_two_rows(meta, archive, "bp_pol", wealth_index, j)
    income = float(read_array(meta, archive, "P", "income")[0, j]) * z + float(p.get("property_tax_lump_sum_transfer", 0.0))
    r, resources = p["user_cost_rate"] * meta["price"], p["R_gross"] * b + income
    residuals = [resources - (cc + r * hh + bb) for cc, hh, bb in zip(c, h, bp)]
    if any(not np.isfinite(residual) or abs(residual) > 1e-10 for residual in residuals):
        raise RuntimeError(f"Budget residuals must be finite and within 1e-10: {residuals}")
    own_rooms = read_array(meta, archive, "P", "H_own")
    avg_occupied_rooms = [float(np.dot(row[1:], own_rooms) + row[0] * hh)
                          for row, hh in zip(rows, h)]
    print(f"b={b:.6g}, z={z:.6g}, age={p['age_start'] + j*p['da']:g}, source mass={source_mass:.6g}")
    print(f"P(try)={p_try:.6g}, pi={fecundity(p,j):.6g}, P(birth)={p_birth:.6g}; tagged={tagged_mass:.6g} vs mass*P={source_mass*p_birth:.6g}")
    for label, row, pb, cc, hh, bb, res, occupied_rooms in zip(("no birth", "first birth"), rows, buy, c, h, bp, residuals, avg_occupied_rooms):
        print(f"{label} (c, h, b' conditional on renting): tenure_probs={np.array2string(row, precision=5)}, P(buy)={pb:.6g}; c={cc:.6g}, h={hh:.6g}, b'={bb:.6g}, probability-weighted occupied rooms={occupied_rooms:.6g}, budget residual={res:.2e}")
    print(f"Ex ante P(buy)={(1-p_birth)*buy[0] + p_birth*buy[1]:.6g}")
    print(f"age-j first births={births:.6g} (saved {reported_births:.6g}); childless risk={risk:.6g}; conditional hazard={births/risk:.6g}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--age-index", type=int, default=2)
    ap.add_argument("--wealth-index", type=int, default=46)
    args = ap.parse_args()
    main(args.age_index, args.wealth_index)
