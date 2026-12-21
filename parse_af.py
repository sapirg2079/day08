"""
parse_af.py - reads AlphaFold 3 output. Written against real AlphaFold Server files:

    <job>_summary_confidences.json   tiny  - all the scores we need for the table
    <job>_confidences.json           ~2 MB - the full PAE matrix, read only on demand
    <job>_model.cif                        - the structure, not used by this app
    <job>.json                       ~3 MB - input + MSA, not used by this app

This is the only file to edit if your output format differs.
"""
import json, glob, os
import numpy as np

SUMMARY_SUFFIXES = ("_summary_confidences.json",)
FULL_SUFFIXES = ("_confidences.json",)


def _load(path):
    with open(path) as f:
        d = json.load(f)
    return d[0] if isinstance(d, list) else d


def find_jobs(root):
    """Walk a directory tree and return {job_name: {'summary': path, 'full': path}}."""
    jobs = {}
    for dirpath, _, filenames in os.walk(root):
        for fn in filenames:
            if not fn.endswith(".json"):
                continue
            path = os.path.join(dirpath, fn)
            if "summary_confidences" in fn:
                job = fn.split("_summary_confidences")[0]
                jobs.setdefault(job, {})["summary"] = path
            elif fn.endswith("_confidences.json") or "_confidences_" in fn:
                job = fn.split("_confidences")[0]
                jobs.setdefault(job, {})["full"] = path
    return jobs


def get_scores(summary_path):
    """
    AlphaFold 3 gives a chain x chain matrix. For a 2-chain prediction the
    off-diagonal entry is the interface score - that is the number that matters.
    """
    d = _load(summary_path)
    out = {"iptm": d.get("iptm"), "ptm": d.get("ptm"),
           "min_interchain_pae": None, "ranking_score": d.get("ranking_score"),
           "has_clash": d.get("has_clash"), "fraction_disordered": d.get("fraction_disordered")}

    cp_iptm = d.get("chain_pair_iptm")
    if cp_iptm and len(cp_iptm) == 2:
        out["iptm"] = float(cp_iptm[0][1])          # A-vs-B, not the within-chain values

    cp_pae = d.get("chain_pair_pae_min")
    if cp_pae and len(cp_pae) == 2:
        out["min_interchain_pae"] = float(min(cp_pae[0][1], cp_pae[1][0]))

    return out


def get_pae(full_path):
    """-> (pae 2D array, chain_ids). Only called when a single pair is opened."""
    d = _load(full_path)
    pae = d.get("pae") or d.get("predicted_aligned_error")
    if pae is None:
        return None, None
    pae = np.asarray(pae, dtype=float)
    if pae.ndim == 1:
        n = int(np.sqrt(pae.size))
        pae = pae.reshape(n, n)
    return pae, d.get("token_chain_ids") or d.get("atom_chain_ids")


def chain_boundary(chains, n):
    """Index where chain B starts, or None."""
    if not chains or len(chains) != n:
        return None
    first = chains[0]
    for i, c in enumerate(chains):
        if c != first:
            return i
    return None
