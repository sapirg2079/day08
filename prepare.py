"""
prepare.py - run ONCE over all your AlphaFold jobs.
    python prepare.py /path/to/alphafold_runs

Walks the tree, reads only the tiny *_summary_confidences.json of each job,
and writes summary.csv. Never opens the big files - so 150 jobs take seconds.
"""
import sys, os, csv, re
import parse_af


def split_pair(job):
    """
    'dfr1_2698162308_2698162309' -> ('dfr1', '2698162308', '2698162309')
    Two trailing numbers are read as the two IMG gene IDs; anything before is
    the system/operon label. Falls back to a '__' separator.
    """
    m = re.match(r"^(.*?)_?(\d{6,})_(\d{6,})$", job)
    if m:
        return (m.group(1) or "operon"), m.group(2), m.group(3)
    for sep in ("__", "--", "_vs_"):
        if sep in job:
            a, b = job.split(sep, 1)
            return "operon", a, b
    return "operon", job, job


def main(root):
    jobs = parse_af.find_jobs(root)
    if not jobs:
        sys.exit(f"no *_summary_confidences.json found under {root}")

    rows = []
    for job in sorted(jobs):
        files = jobs[job]
        if "summary" not in files:
            print(f"  skip {job}: no summary file")
            continue
        s = parse_af.get_scores(files["summary"])
        system, a, b = split_pair(job)
        rows.append({
            "job": job, "system": system, "protein_a": a, "protein_b": b,
            "iptm": s["iptm"], "ptm": s["ptm"],
            "min_interchain_pae": s["min_interchain_pae"],
            "ranking_score": s["ranking_score"], "has_clash": s["has_clash"],
            "pae_path": os.path.abspath(files.get("full", "")) if files.get("full") else "",
        })
        print(f"  {job}: ipTM={s['iptm']}  minPAE={s['min_interchain_pae']}")

    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "summary.csv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\n{len(rows)} jobs -> {out}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("usage: python prepare.py /path/to/alphafold_runs")
    main(sys.argv[1])
