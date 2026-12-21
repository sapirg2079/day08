"""
upload_app.py - upload AlphaFold 3 output files and inspect them.
Run:  python upload_app.py   then open http://127.0.0.1:5000

Upload (any number of jobs at once, any order):
    <job>_model.cif                  -> 3D structure
    <job>_summary_confidences.json   -> ipTM, pTM, ...
    <job>_confidences.json           -> PAE matrix
Files are grouped into jobs by the name before the suffix.
"""
import io, os, re, sys, base64, tempfile, uuid
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from flask import Flask, render_template, request, redirect, url_for, send_file, abort, flash, jsonify

import parse_af
import interface_analysis as ia
import blast_lookup

app = Flask(__name__)
app.secret_key = "dev-only"
app.config["MAX_CONTENT_LENGTH"] = 500 * 1024 * 1024
UPLOAD_ROOT = tempfile.mkdtemp(prefix="af_uploads_")

KINDS = [  # order matters: summary before the generic _confidences
    ("summary", "_summary_confidences.json"),
    ("pae", "_confidences.json"),
    ("model", "_model.cif"),
    ("model", ".cif"),
    ("model", ".pdb"),
]


def classify(filename):
    for kind, suffix in KINDS:
        if filename.endswith(suffix):
            return kind, filename[: -len(suffix)]
    return None, None


def pae_image(pae_path):
    pae, chains = parse_af.get_pae(pae_path)
    if pae is None:
        return None
    boundary = parse_af.chain_boundary(chains, len(pae))
    fig, ax = plt.subplots(figsize=(8, 8), dpi=150)
    im = ax.imshow(pae, cmap="Greens_r", vmin=0, vmax=31.75)
    if boundary:
        ax.axhline(boundary - 0.5, color="black", lw=1)
        ax.axvline(boundary - 0.5, color="black", lw=1)
    ax.set_xlabel("Scored residue", fontsize=17)
    ax.set_ylabel("Aligned residue", fontsize=17)
    fig.colorbar(im, ax=ax, shrink=0.8, label="Expected position error (Å)")
    ax.tick_params(labelsize=14)
    fig.tight_layout()
    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode()


@app.route("/", methods=["GET", "POST"])
def upload():
    if request.method == "GET":
        return render_template("upload.html")

    files = [f for f in request.files.getlist("files") if f.filename]
    if not files:
        flash("No files selected.")
        return redirect(url_for("upload"))

    upload_id = uuid.uuid4().hex[:10]
    folder = os.path.join(UPLOAD_ROOT, upload_id)
    os.makedirs(folder)
    saved = 0
    for f in files:
        name = os.path.basename(f.filename)
        kind, job = classify(name)
        if kind is None:
            continue                      # ignore data.json, TERMS_OF_USE.md etc.
        f.save(os.path.join(folder, name))
        saved += 1
    if not saved:
        flash("None of the files looked like AlphaFold output "
              "(_model.cif, _summary_confidences.json, _confidences.json).")
        return redirect(url_for("upload"))
    return redirect(url_for("results", upload_id=upload_id))


def collect_jobs(upload_id):
    folder = os.path.join(UPLOAD_ROOT, upload_id)
    if not re.fullmatch(r"[0-9a-f]{10}", upload_id) or not os.path.isdir(folder):
        abort(404)
    jobs = {}
    for name in sorted(os.listdir(folder)):
        kind, job = classify(name)
        if kind:
            jobs.setdefault(job, {})[kind] = os.path.join(folder, name)
    return jobs


@app.route("/results/<upload_id>")
def results(upload_id):
    jobs = collect_jobs(upload_id)
    out = []
    for job, files in jobs.items():
        scores = parse_af.get_scores(files["summary"]) if "summary" in files else None
        out.append({
            "job": job,
            "scores": scores,
            "has_model": "model" in files,
            "fmt": "pdb" if files.get("model", "").endswith(".pdb") else "cif",
            "has_pae": "pae" in files,
            "missing": [k for k in ("model", "summary", "pae") if k not in files],
        })
    return render_template("results.html", jobs=out, upload_id=upload_id, active="results")


@app.route("/paedata/<upload_id>/<job>")
def paedata(upload_id, job):
    """PAE matrix + per-token chain/residue ids, so the browser can draw it and map clicks to residues."""
    files = collect_jobs(upload_id).get(job, {})
    if "pae" not in files:
        abort(404)
    d = parse_af._load(files["pae"])
    pae, chains = parse_af.get_pae(files["pae"])
    if pae is None:
        abort(404)
    n = len(pae)
    res_ids = d.get("token_res_ids") or list(range(1, n + 1))
    if not chains or len(chains) != n:
        chains = ["A"] * n
    return jsonify({"pae": pae.round(1).tolist(), "chains": chains, "res": res_ids})


@app.route("/interface/<upload_id>")
def interface(upload_id):
    jobs = collect_jobs(upload_id)
    out = [{"job": j, "fmt": "pdb" if f.get("model", "").endswith(".pdb") else "cif"}
           for j, f in jobs.items() if "model" in f]
    return render_template("interface.html", jobs=out, upload_id=upload_id, active="interface")


def _pair_args(struct, job_files):
    chains = struct.chain_ids
    pairs = [f"{a}-{b}" for i, a in enumerate(chains) for b in chains[i + 1:]]
    if not pairs:
        abort(404)
    pair = request.args.get("pair", pairs[0])
    if pair not in pairs:
        abort(400)
    return pairs, pair, *pair.split("-")


@app.route("/api/interface/<upload_id>/<job>")
def api_interface(upload_id, job):
    files = collect_jobs(upload_id).get(job, {})
    if "model" not in files:
        abort(404)
    struct = ia.load_structure(files["model"])
    pairs, pair, c1, c2 = _pair_args(struct, files)
    try:
        cutoff = min(max(float(request.args.get("cutoff", 5)), 1.0), 15.0)
    except ValueError:
        abort(400)
    conf = ia.load_confidences(files.get("pae"), struct)
    data = ia.analyze_pair(struct, conf, c1, c2, cutoff, files.get("summary"))
    data["pairs"] = pairs
    return jsonify(data)


@app.route("/api/bsa/<upload_id>/<job>")
def api_bsa(upload_id, job):
    files = collect_jobs(upload_id).get(job, {})
    if "model" not in files:
        abort(404)
    struct = ia.load_structure(files["model"])
    _, _, c1, c2 = _pair_args(struct, files)
    return jsonify(ia.buried_surface(struct, c1, c2))


@app.route("/api/blast/<upload_id>/<job>", methods=["POST"])
def api_blast_start(upload_id, job):
    """Starts an NCBI BLAST lookup for ONE chain. Only called when the user clicks the button."""
    files = collect_jobs(upload_id).get(job, {})
    if "model" not in files:
        abort(404)
    struct = ia.load_structure(files["model"])
    body = request.get_json(silent=True) or {}
    chain = body.get("chain")
    if chain not in struct.chains:
        abort(400)
    seq = "".join(ia.ONE.get(n, "X") for n in struct.chains[chain]["names"])
    return jsonify(id=blast_lookup.start(seq, body.get("db", "swissprot")), length=len(seq))


@app.route("/api/blast/status/<jid>")
def api_blast_status(jid):
    st = blast_lookup.get_status(jid)
    if st is None:
        abort(404)
    return jsonify(st)


@app.route("/model/<upload_id>/<job>")
def model(upload_id, job):
    files = collect_jobs(upload_id).get(job, {})
    if "model" not in files:
        abort(404)
    return send_file(files["model"], mimetype="text/plain")


if __name__ == "__main__":
    app.run(debug=True, port=int(sys.argv[1]) if len(sys.argv) > 1 else 5000)
