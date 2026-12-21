"""
app.py - the Flask site. Run:  python app.py   then open http://127.0.0.1:5000
Reads summary.csv (made by prepare.py). Loads a heavy PAE file only when you
click a pair - that is what keeps it fast with 150 jobs.
"""
import io, csv, os
import matplotlib
matplotlib.use("Agg")                 # no GUI, required on a server
import matplotlib.pyplot as plt
import numpy as np
from flask import Flask, render_template, send_file, abort

import parse_af

app = Flask(__name__)
HERE = os.path.dirname(os.path.abspath(__file__))
IPTM_CUTOFF = 0.6                     # pairs above this are flagged as promising


def load_summary():
    path = os.path.join(HERE, "summary.csv")
    if not os.path.exists(path):
        return []
    with open(path) as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        for k in ("iptm", "ptm", "min_interchain_pae", "ranking_score"):
            r[k] = float(r[k]) if r[k] not in ("", "None", None) else None
    rows.sort(key=lambda r: (r["iptm"] is None, -(r["iptm"] or 0)))
    return rows


@app.route("/")
def index():
    rows = load_summary()
    return render_template("index.html", rows=rows, cutoff=IPTM_CUTOFF)


@app.route("/pair/<job>")
def pair(job):
    row = next((r for r in load_summary() if r["job"] == job), None)
    if row is None:
        abort(404)
    return render_template("pair.html", row=row)


@app.route("/pae/<job>.png")
def pae_png(job):
    """Draws the PAE plot on demand and streams it back as an image."""
    row = next((r for r in load_summary() if r["job"] == job), None)
    if row is None:
        abort(404)
    if not row["pae_path"]:
        abort(404)
    pae, chains = parse_af.get_pae(row["pae_path"])
    if pae is None:
        abort(404)
    boundary = parse_af.chain_boundary(chains, len(pae))

    fig, ax = plt.subplots(figsize=(5, 5), dpi=130)
    im = ax.imshow(pae, cmap="Greens_r", vmin=0, vmax=31.75)
    if boundary:                       # mark where chain A ends and B begins
        ax.axhline(boundary - 0.5, color="black", lw=1)
        ax.axvline(boundary - 0.5, color="black", lw=1)
    ax.set_xlabel("Scored residue")
    ax.set_ylabel("Aligned residue")
    ax.set_title(f"{row['protein_a']} / {row['protein_b']}", fontsize=10)
    fig.colorbar(im, ax=ax, shrink=0.8, label="Expected position error (Å)")
    fig.tight_layout()

    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    buf.seek(0)
    return send_file(buf, mimetype="image/png")


@app.route("/matrix.png")
def matrix_png():
    """One heatmap of the whole operon: every protein vs every protein, coloured by ipTM."""
    rows = [r for r in load_summary() if r["iptm"] is not None]
    if not rows:
        abort(404)
    names = sorted({r["protein_a"] for r in rows} | {r["protein_b"] for r in rows})
    idx = {n: i for i, n in enumerate(names)}
    m = np.full((len(names), len(names)), np.nan)
    for r in rows:
        i, j = idx[r["protein_a"]], idx[r["protein_b"]]
        m[i, j] = m[j, i] = r["iptm"]

    fig, ax = plt.subplots(figsize=(1 + 0.6 * len(names), 1 + 0.6 * len(names)), dpi=130)
    im = ax.imshow(m, cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(range(len(names)), names, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(names)), names, fontsize=8)
    for i in range(len(names)):
        for j in range(len(names)):
            if not np.isnan(m[i, j]):
                ax.text(j, i, f"{m[i, j]:.2f}", ha="center", va="center",
                        fontsize=7, color="white" if m[i, j] < 0.6 else "black")
    ax.set_title("Pairwise ipTM", fontsize=10)
    fig.tight_layout()

    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    buf.seek(0)
    return send_file(buf, mimetype="image/png")


if __name__ == "__main__":
    app.run(debug=True)
