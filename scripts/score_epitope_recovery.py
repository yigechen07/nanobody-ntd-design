#!/usr/bin/env python
"""Score a predicted nanobody-NTD complex against the Phase 2 pre-registered endpoints.

Primary endpoint: epitope recovery - fraction of the 6 cluster-1 hotspot residues on the
target contacted by the binder. Decoy (cluster-2) contact is reported separately and is
never summed into the primary number.

NUMBERING. The thresholds file defines hotspots in Phase-1 LOCAL numbering (target 4-131).
Structure predictors frequently renumber the target (Boltz-2 emits 1-128), which shifts
every residue and would silently report ~0 recovery for a design that is in fact on target.
This script therefore refuses to guess: it infers the offset by requiring the six hotspot
residue IDENTITIES (W,I,T,N,I,Q) to match, and aborts if they cannot be matched uniquely.
Override with --target-offset if you know it.

Usage:
    python score_epitope_recovery.py COMPLEX.pdb [...] \
        --target-chain A --binder-chain H \
        --thresholds phase2_thresholds.json --out scores.csv
"""
import argparse, json, csv, os
import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa, three_to_index, index_to_one


def one(res):
    return index_to_one(three_to_index(res.get_resname()))


def resolve_offset(tres_by_num, hotspots, expect_aa, forced=None):
    """Return offset o such that local_number == pdb_number + o, verified by residue identity.

    Returns (offset, how). Raises SystemExit if it cannot be established unambiguously.
    """
    def matches(o):
        for loc, aa in zip(hotspots, expect_aa):
            r = tres_by_num.get(loc - o)
            if r is None or one(r) != aa:
                return False
        return True

    if forced is not None:
        if not matches(forced):
            got = [(one(tres_by_num[h - forced]) if (h - forced) in tres_by_num else "-")
                   for h in hotspots]
            raise SystemExit(
                f"--target-offset {forced} rejected: hotspot identities are {got}, expected {expect_aa}. "
                "Wrong chain, wrong offset, or wrong target.")
        return forced, "forced"

    hits = [o for o in range(-200, 201) if matches(o)]
    if len(hits) == 1:
        return hits[0], "inferred"
    if not hits:
        raise SystemExit(
            "Could not align the target numbering: no offset makes the 6 hotspot residues read "
            f"{expect_aa}. Check --target-chain, or that this really is the NTD target.")
    raise SystemExit(f"Ambiguous target numbering - offsets {hits} all fit. Pass --target-offset explicitly.")


def score_one(pdb, target_chain, binder_chain, cutoff, hotspots, decoy, expect_aa, forced_offset):
    model = PDBParser(QUIET=True).get_structure("c", pdb)[0]
    present = [ch.id for ch in model]
    for want, nm in ((target_chain, "target"), (binder_chain, "binder")):
        if want not in present:
            raise SystemExit(f"{pdb}: {nm} chain {want!r} not found; chains present: {present}")

    tres = [r for r in model[target_chain] if is_aa(r, standard=True)]
    bres = [r for r in model[binder_chain] if is_aa(r, standard=True)]
    if not tres or not bres:
        raise SystemExit(f"{pdb}: empty target or binder chain")
    by_num = {r.id[1]: r for r in tres}

    offset, how = resolve_offset(by_num, hotspots, expect_aa, forced_offset)

    bxyz = np.array([a.coord for r in bres for a in r if a.element != "H"])
    contacted_local = set()
    for r in tres:
        rxyz = np.array([a.coord for a in r if a.element != "H"])
        if rxyz.size == 0:
            continue
        d = np.linalg.norm(rxyz[:, None, :] - bxyz[None, :, :], axis=-1)
        if d.min() < cutoff:
            contacted_local.add(r.id[1] + offset)

    hit = sorted(set(hotspots) & contacted_local)
    dhit = sorted(set(decoy) & contacted_local)
    return dict(
        design=os.path.basename(pdb), target_offset=offset, offset_source=how,
        n_target_res=len(tres), n_binder_res=len(bres),
        n_contacted_target_res=len(contacted_local),
        epitope_recovery=round(len(hit) / len(hotspots), 4),
        n_hotspots_hit=len(hit),
        hotspots_hit="|".join(map(str, hit)),
        hotspots_missed="|".join(str(x) for x in hotspots if x not in hit),
        decoy_contact_fraction=round(len(dhit) / len(decoy), 4),
        decoy_hit="|".join(map(str, dhit)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pdbs", nargs="+")
    ap.add_argument("--target-chain", default="A")
    ap.add_argument("--binder-chain", default="H")
    ap.add_argument("--thresholds", default="phase2_thresholds.json")
    ap.add_argument("--target-offset", type=int, default=None,
                    help="local_number = pdb_number + OFFSET. Omit to infer from residue identity.")
    ap.add_argument("--out", default="epitope_recovery_scores.csv")
    a = ap.parse_args()

    T = json.load(open(a.thresholds))
    cutoff = T["contact_definition"]["cutoff_angstrom"]
    site = T["epitope"]["target_site"]
    hot, expect_aa = site["hotspots_local"], site["residues_aa"]
    decoy = T["epitope"]["decoy_site"]["core_local"]
    rec_min = T["primary_endpoint"]["pass_min"]
    dec_max = T["selectivity_endpoint"]["pass_max"]

    overlap = set(hot) & set(decoy)
    if overlap:
        raise SystemExit(f"hotspot/decoy overlap {sorted(overlap)} - endpoints not separable")

    # The pre-registered pass_min (0.667) is a 3-dp rounding of 2/3, so a design hitting
    # exactly 4 of 6 scores 0.6667 and would fail on a float comparison - contradicting the
    # thresholds file's own pass_min_rationale ("at least 4 of 6 hotspots"). Compare COUNTS,
    # which implements the documented intent exactly.
    min_hits = round(rec_min * len(hot))
    rows = []
    for pdb in a.pdbs:
        r = score_one(pdb, a.target_chain, a.binder_chain, cutoff, hot, decoy, expect_aa, a.target_offset)
        r["min_hits_required"] = min_hits
        r["pass_primary"] = r["n_hotspots_hit"] >= min_hits
        r["pass_selectivity"] = r["decoy_contact_fraction"] <= dec_max
        r["pass_both"] = r["pass_primary"] and r["pass_selectivity"]
        rows.append(r)

    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

    for r in rows:
        print(f"{r['design']}: recovery {r['epitope_recovery']:.3f} ({r['n_hotspots_hit']}/{len(hot)}) "
              f"offset {r['target_offset']:+d} ({r['offset_source']}) "
              f"hit=[{r['hotspots_hit']}] missed=[{r['hotspots_missed']}] | "
              f"decoy {r['decoy_contact_fraction']:.3f} | "
              f"primary {'PASS' if r['pass_primary'] else 'FAIL'}, "
              f"selectivity {'PASS' if r['pass_selectivity'] else 'FAIL'}")
    print(f"\n{sum(r['pass_both'] for r in rows)}/{len(rows)} design(s) pass both criteria -> {a.out}")


if __name__ == "__main__":
    main()
