#!/usr/bin/env python3
"""Randomized round-trip replay of the ChEMBL 10K pilot (SCRIPT V4.8).

Draws fresh uniform random samples from the full 10,000-record benchmark
population (results/chembl_pilot_v1_script.jsonl) and replays each record
through the exact benchmark pipeline:

    RDKit MolFromSmiles -> SCRIPTFromMol -> MolFromSCRIPT -> InChIKey

Several independent randomized runs (different seeds) demonstrate that the
result reproduces. Per run it measures:

  exact_roundtrip       decoded InChIKey == source InChIKey
  canonical_idempotent  SCRIPTFromMol(decode(SCRIPTFromMol(m))) == first string

Usage:
    python3 randomized_replay.py [N_PER_RUN]

Results print to stdout; pass --json PATH to also dump machine-readable JSON.
"""
import json
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))          # <repo>/
sys.path.insert(0, REPO)

from rdkit import Chem
from rdkit.Chem import inchi as rd_inchi                              # noqa: E402
from script.rdkit_bridge import SCRIPTFromMol, MolFromSCRIPT           # noqa: E402

RECS = os.path.join(HERE, "results", "chembl_pilot_v1_script.jsonl")
SEEDS = [20260705, 42, 7]          # three independent randomized runs
N_PER_RUN = int(sys.argv[1]) if len(sys.argv) > 1 else 500


def run_case(rec):
    """Return (status, rt_ok, idem_ok) for one benchmark record."""
    try:
        m = Chem.MolFromSmiles(rec["input_smiles"])
    except Exception:
        m = None
    if m is None:
        return "input_invalid", False, False
    src_ik = rd_inchi.MolToInchiKey(m)
    try:
        s1 = SCRIPTFromMol(m)
        if not s1:
            return "encode_empty", False, False
        m2 = MolFromSCRIPT(s1)
        if m2 is None:
            return "decode_none", False, False
        rt_ok = rd_inchi.MolToInchiKey(m2) == src_ik
        s2 = SCRIPTFromMol(m2)
        return "ok", rt_ok, (s2 == s1)
    except Exception as e:
        return f"exception:{type(e).__name__}", False, False


def main():
    with open(RECS) as f:
        records = [json.loads(l) for l in f]
    print(f"population: {len(records)} records")
    print(f"runs: {len(SEEDS)} independent seeds x {N_PER_RUN} molecules\n")

    runs = []
    for seed in SEEDS:
        sample = random.Random(seed).sample(records, N_PER_RUN)
        t0 = time.time()
        rt = idem = inv = fail = 0
        prev_fail = 0
        failures = []
        for rec in sample:
            if rec.get("failure_reason"):
                prev_fail += 1
            status, rt_ok, idem_ok = run_case(rec)
            if status == "input_invalid":
                inv += 1
                continue
            if status != "ok":
                fail += 1
                failures.append((rec["record_id"], status))
                continue
            rt += int(rt_ok)
            idem += int(idem_ok)
            if not rt_ok:
                failures.append((rec["record_id"], "rt_mismatch"))
        n = N_PER_RUN - inv
        run = {"seed": seed, "n_evaluated": n, "input_invalid": inv,
               "engine_fail": fail, "exact_roundtrip": rt,
               "roundtrip_pct": round(100.0 * rt / n, 3),
               "canonical_idempotent": idem,
               "idempotent_pct": round(100.0 * idem / n, 3),
               "previously_failing_in_sample": prev_fail,
               "time_s": round(time.time() - t0, 1), "failures": failures}
        runs.append(run)
        print(f"seed {seed}: round-trip {rt}/{n} ({run['roundtrip_pct']}%) | "
              f"idempotent {idem}/{n} ({run['idempotent_pct']}%) | "
              f"previously-failing in sample: {prev_fail} | {run['time_s']}s")
        for rid, st in failures:
            print(f"    [{st}] {rid}")

    n_tot = sum(r["n_evaluated"] for r in runs)
    rt_tot = sum(r["exact_roundtrip"] for r in runs)
    idem_tot = sum(r["canonical_idempotent"] for r in runs)
    fail_tot = sum(r["engine_fail"] for r in runs)
    print(f"\npooled: round-trip {rt_tot}/{n_tot} "
          f"({100.0 * rt_tot / n_tot:.2f}%) | idempotent {idem_tot}/{n_tot} "
          f"({100.0 * idem_tot / n_tot:.2f}%) | engine failures: {fail_tot}")

    if "--json" in sys.argv:
        path = sys.argv[sys.argv.index("--json") + 1]
        with open(path, "w") as f:
            json.dump({"experiment": "randomized_replay", "seeds": SEEDS,
                       "n_per_run": N_PER_RUN, "runs": runs}, f, indent=2)
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
