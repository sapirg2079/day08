"""
interface_analysis.py - contact / interface analysis of an AlphaFold 3 model.

Pure numpy (no scipy / biopython needed). Everything that is expensive is cached,
so changing the cutoff or switching chain pair in the browser is fast.

Main entry points (used by upload_app.py):
    load_structure(model_path)             -> Structure   (cached)
    load_confidences(conf_path, struct)    -> dict        (cached)
    analyze_pair(struct, conf, c1, c2, cutoff, summary_path) -> dict for the browser
    buried_surface(struct, c1, c2)         -> dict (slower, called separately)
"""
import math, os, shlex
import numpy as np
import parse_af

RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90}
PROBE = 1.4
_STRUCT, _CONF, _PAIR = {}, {}, {}
ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
       "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
       "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


# --------------------------------------------------------------------------- parsing
def _rows_cif(path):
    cols, rows = [], []
    with open(path) as f:
        for line in f:
            if line.startswith("_atom_site."):
                cols.append(line.strip().split(".", 1)[1])
            elif cols:
                if line.startswith(("ATOM", "HETATM")):
                    rows.append(shlex.split(line) if ("'" in line or '"' in line) else line.split())
                elif rows:                       # first non-atom line after the atoms = end of loop
                    break
    ix = {c: i for i, c in enumerate(cols)}

    def pick(*names):
        for n in names:
            if n in ix:
                return ix[n]
        raise KeyError(names)

    g, el, an, rn = pick("group_PDB"), pick("type_symbol"), pick("label_atom_id"), pick("label_comp_id")
    ch = pick("auth_asym_id", "label_asym_id")
    rs = pick("auth_seq_id", "label_seq_id")
    x, y, z, b = pick("Cartn_x"), pick("Cartn_y"), pick("Cartn_z"), pick("B_iso_or_equiv")
    out = []
    for r in rows:
        try:
            resid = int(r[rs])
        except ValueError:
            continue
        out.append((r[g], r[ch], resid, r[rn], r[an], r[el].upper(),
                    float(r[x]), float(r[y]), float(r[z]), float(r[b])))
    return out


def _rows_pdb(path):
    out = []
    with open(path) as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")):
                el = line[76:78].strip().upper() or line[12:16].strip()[:1]
                out.append((line[:6].strip(), line[21], int(line[22:26]), line[17:20].strip(),
                            line[12:16].strip(), el, float(line[30:38]), float(line[38:46]),
                            float(line[46:54]), float(line[60:66] or 0)))
    return out


class Structure:
    """Polymer atoms (ATOM records) grouped into chains and residues."""

    def __init__(self, rows):
        self.all_chain_order = []
        for r in rows:
            if r[1] not in self.all_chain_order:
                self.all_chain_order.append(r[1])
        rows = [r for r in rows if r[0] == "ATOM"]
        self.chain_ids = []
        for r in rows:
            if r[1] not in self.chain_ids:
                self.chain_ids.append(r[1])
        self.xyz = np.array([[r[6], r[7], r[8]] for r in rows], dtype=np.float64)
        self.b = np.array([r[9] for r in rows], dtype=np.float64)
        self.elem = [r[5] for r in rows]
        self.rad = np.array([RADII.get(e, 1.8) for e in self.elem])
        self.chains = {}
        for c in self.chain_ids:
            idx = np.array([i for i, r in enumerate(rows) if r[1] == c])
            starts, ids, names, cb = [], [], [], []
            prev = None
            for k, gi in enumerate(idx):
                r = rows[gi]
                if r[2] != prev:
                    starts.append(k); ids.append(r[2]); names.append(r[3]); cb.append(None)
                    prev = r[2]
                if r[4] == "CB" or (r[4] == "CA" and cb[-1] is None):
                    cb[-1] = gi                 # CB if present, otherwise CA
            starts_a = np.array(starts)
            cbxyz = np.array([self.xyz[c_ if c_ is not None else idx[s]] for c_, s in zip(cb, starts)])
            plddt = np.array([self.b[idx[s:e]].mean() for s, e in
                              zip(starts, starts[1:] + [len(idx)])])
            self.chains[c] = dict(idx=idx, starts=starts_a, ids=ids, names=names,
                                  cb=cbxyz, plddt=plddt)


def load_structure(path):
    key = (path, os.path.getmtime(path))
    if key not in _STRUCT:
        rows = _rows_pdb(path) if path.endswith(".pdb") else _rows_cif(path)
        _STRUCT[key] = Structure(rows)
    return _STRUCT[key]


def load_confidences(path, struct):
    """PAE matrix, contact probabilities and (chain,residue)->token index, from *_confidences.json."""
    if not path:
        return None
    key = (path, os.path.getmtime(path))
    if key not in _CONF:
        d = parse_af._load(path)
        pae = d.get("pae") or d.get("predicted_aligned_error")
        chains, res = d.get("token_chain_ids"), d.get("token_res_ids")
        tok = {}
        if chains and res:
            for i, (c, r) in enumerate(zip(chains, res)):
                tok.setdefault((c, int(r)), i)
        cp = d.get("contact_probs")
        _CONF[key] = dict(pae=np.asarray(pae, float) if pae is not None else None,
                          cp=np.asarray(cp, float) if cp is not None else None, tok=tok)
    return _CONF[key]


# --------------------------------------------------------------------------- geometry
def _dist(a, b):
    """Distance matrix, memory-friendly (float32 on centred coordinates)."""
    m = np.concatenate([a, b]).mean(axis=0)
    a = (a - m).astype(np.float32)
    b = (b - m).astype(np.float32)
    d2 = (a * a).sum(1)[:, None] + (b * b).sum(1)[None, :] - 2 * a @ b.T
    return np.sqrt(np.maximum(d2, 0, out=d2))


def pair_data(struct, c1, c2):
    key = (id(struct), c1, c2)
    if key not in _PAIR:
        A, B = struct.chains[c1], struct.chains[c2]
        D = _dist(struct.xyz[A["idx"]], struct.xyz[B["idx"]])
        R = np.minimum.reduceat(np.minimum.reduceat(D, B["starts"], axis=1), A["starts"], axis=0)
        _PAIR[key] = dict(
            R=R, dcb=_dist(A["cb"], B["cb"]),
            cand1=A["idx"][D.min(axis=1) < 8.0], cand2=B["idx"][D.min(axis=0) < 8.0])
    return _PAIR[key]


_SPHERE = None


def _sphere(n=96):
    global _SPHERE
    if _SPHERE is None:
        i = np.arange(n) + 0.5
        phi = np.arccos(1 - 2 * i / n)
        th = math.pi * (1 + 5 ** 0.5) * i
        _SPHERE = np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], 1)
    return _SPHERE


def _sasa(struct, query, occluders):
    """Shrake-Rupley SASA of the `query` atoms, with `occluders` as the surrounding atoms."""
    pts, out = _sphere(), np.zeros(len(query))
    oxyz, orad = struct.xyz[occluders], struct.rad[occluders] + PROBE
    for k, q in enumerate(query):
        r = struct.rad[q] + PROBE
        d = np.linalg.norm(oxyz - struct.xyz[q], axis=1)
        m = (d < r + orad) & (d > 1e-6)
        frac = 1.0
        if m.any():
            P = struct.xyz[q] + pts * r
            inside = (((P[:, None, :] - oxyz[m][None]) ** 2).sum(-1) < orad[m] ** 2).any(axis=1)
            frac = 1 - inside.mean()
        out[k] = 4 * math.pi * r * r * frac
    return out


def buried_surface(struct, c1, c2):
    """Surface area buried by the contact. Only atoms near the interface can change, so only they are computed."""
    p = pair_data(struct, c1, c2)
    i1, i2 = struct.chains[c1]["idx"], struct.chains[c2]["idx"]
    q1, q2 = p["cand1"], p["cand2"]
    if len(q1) == 0 or len(q2) == 0:
        return dict(bsa_total=0.0, interface_area=0.0, bsa_a=0.0, bsa_b=0.0)
    alone1, alone2 = _sasa(struct, q1, i1), _sasa(struct, q2, i2)
    both = np.concatenate([i1, i2])
    cplx = _sasa(struct, np.concatenate([q1, q2]), both)
    bsa_a = alone1.sum() - cplx[:len(q1)].sum()
    bsa_b = alone2.sum() - cplx[len(q1):].sum()
    return dict(bsa_total=round(bsa_a + bsa_b, 0), interface_area=round((bsa_a + bsa_b) / 2, 0),
                bsa_a=round(bsa_a, 0), bsa_b=round(bsa_b, 0))


# --------------------------------------------------------------------------- analysis
def ipsae_score(pae, tok, c1, c2, ids1, ids2, pae_cutoff=10.0):
    """ipSAE (Dunbrack 2025): ipTM-like score that only counts residue pairs with PAE < cutoff.
    For each residue i of one chain, average 1/(1+(PAE/d0)^2) over the partner residues j that
    AlphaFold aligns confidently to i; d0 depends on how many such j there are. The result is the
    best residue, taken in both directions (A->B and B->A), then the larger of the two."""
    if pae is None:
        return None
    ta = [tok.get((c1, r)) for r in ids1]
    tb = [tok.get((c2, r)) for r in ids2]
    if None in ta or None in tb:
        return None
    ab = pae[np.ix_(ta, tb)]
    ba = pae[np.ix_(tb, ta)]

    def one_way(m):
        best = 0.0
        for row in m:
            ok = row < pae_cutoff
            n = int(ok.sum())
            if n == 0:
                continue
            d0 = max(1.0, 1.24 * (max(n, 27) - 15) ** (1 / 3) - 1.8)
            best = max(best, float((1 / (1 + (row[ok] / d0) ** 2)).mean()))
        return best
    return max(one_way(ab), one_way(ba))


def _pair_iptm(struct, summary_path, c1, c2):
    if not summary_path:
        return None
    try:
        m = parse_af._load(summary_path).get("chain_pair_iptm")
        i, j = struct.all_chain_order.index(c1), struct.all_chain_order.index(c2)
        return float(m[i][j])
    except Exception:
        return None


def _r(x, n):
    return None if x is None else round(x, n)


def analyze_pair(struct, conf, c1, c2, cutoff, summary_path=None):
    A, B = struct.chains[c1], struct.chains[c2]
    p = pair_data(struct, c1, c2)
    R = p["R"]
    mind1, mind2 = R.min(axis=1), R.min(axis=0)
    hits = np.argwhere(R <= cutoff)

    tok = conf["tok"] if conf else {}
    pae, cp = (conf["pae"], conf["cp"]) if conf else (None, None)

    def token(c, rid):
        return tok.get((c, rid))

    contacts = []
    for i, j in hits:
        ti, tj = token(c1, A["ids"][i]), token(c2, B["ids"][j])
        pv = cv = None
        if pae is not None and ti is not None and tj is not None:
            pv = float((pae[ti, tj] + pae[tj, ti]) / 2)
        if cp is not None and ti is not None and tj is not None:
            cv = float(cp[ti, tj])
        contacts.append(dict(a=int(i), b=int(j), d=round(float(R[i, j]), 2),
                             pae=None if pv is None else round(pv, 2),
                             cp=None if cv is None else round(cv, 3)))
    contacts.sort(key=lambda c: c["d"])

    ia = sorted({c["a"] for c in contacts})
    ib = sorted({c["b"] for c in contacts})
    paes = [c["pae"] for c in contacts if c["pae"] is not None]
    plddts = [A["plddt"][i] for i in ia] + [B["plddt"][j] for j in ib]
    mean_pl = float(np.mean(plddts)) if plddts else None
    mean_pae = float(np.mean(paes)) if paes else None

    # pDockQ (Bryant et al. 2022): CB-CB contacts within 8 A and mean pLDDT of those residues
    cbh = np.argwhere(p["dcb"] <= 8.0)
    pdockq = None
    if len(cbh):
        pl = np.mean([A["plddt"][i] for i in set(cbh[:, 0])] + [B["plddt"][j] for j in set(cbh[:, 1])])
        x = pl * math.log10(len(cbh))
        pdockq = 0.724 / (1 + math.exp(-0.052 * (x - 152.611))) + 0.018

    metrics = dict(
        n_contacts=len(contacts), n_res_a=len(ia), n_res_b=len(ib),
        mean_plddt=None if mean_pl is None else round(mean_pl, 1),
        mean_pae=None if mean_pae is None else round(mean_pae, 2),
        frac_confident=(round(sum(v < 5 for v in paes) / len(paes), 3) if paes else None),
        min_dist=round(float(R.min()), 2),
        pdockq=None if pdockq is None else round(pdockq, 3),
        iptm=_pair_iptm(struct, summary_path, c1, c2),
        ipsae=(None if pae is None else _r(ipsae_score(pae, tok, c1, c2, A["ids"], B["ids"]), 3)),
    )
    metrics["verdict"], metrics["verdict_text"] = _verdict(metrics, cutoff)

    cpblock = None
    if cp is not None:
        ta = [token(c1, r) for r in A["ids"]]
        tb = [token(c2, r) for r in B["ids"]]
        if None not in ta and None not in tb:
            cpblock = np.round(cp[np.ix_(ta, tb)], 3).tolist()

    def side(c, ch, mind):
        return dict(chain=c, ids=[int(x) for x in ch["ids"]], names=ch["names"],
                    seq="".join(ONE.get(n, "X") for n in ch["names"]),
                    plddt=np.round(ch["plddt"], 1).tolist(), mind=np.round(mind, 1).tolist())

    return dict(cutoff=cutoff, pair=f"{c1}-{c2}", a=side(c1, A, mind1), b=side(c2, B, mind2),
                contacts=contacts, metrics=metrics,
                dist=np.round(R, 1).tolist(), cp=cpblock)


_TIERS = ["weak", "moderate", "strong"]


def _verdict(m, cutoff):
    if m["n_contacts"] == 0:
        return "none", (f"No contact: the closest atoms of the two chains are {m['min_dist']} Å apart "
                        f"(cutoff {cutoff} Å).")
    pae, pl = m["mean_pae"], m["mean_plddt"]
    if pae is None:
        return "contact", f"{m['n_contacts']} residue contacts (no PAE file, so confidence is unknown)."
    # 1) local quality of the touching residues
    if pae < 5 and pl >= 80:
        tier = 2
    elif pae < 10 and pl >= 70:
        tier = 1
    else:
        tier = 0
    # 2) global belief that the two proteins interact at all: ipTM and ipSAE can only lower the verdict
    iptm, ips = m.get("iptm"), m.get("ipsae")
    notes = []
    if iptm is not None:
        if iptm < 0.4:
            tier = 0
            notes.append(f"ipTM is only {iptm:.2f}: AlphaFold does not believe these proteins interact, "
                         "even though they touch in the model.")
        elif iptm < 0.6:
            tier = min(tier, 1)
            notes.append(f"ipTM is {iptm:.2f} (below 0.6), so the interaction itself is uncertain.")
    if ips is not None:
        if ips < 0.3:
            tier = 0
            notes.append(f"ipSAE is {ips:.2f}: no region of the interface is confidently placed.")
        elif ips < 0.5:
            tier = min(tier, 1)
            notes.append(f"ipSAE is {ips:.2f} (below 0.5).")
    name = _TIERS[tier]
    base = {"strong": "Contact with high confidence (low PAE and high pLDDT at the interface).",
            "moderate": "Contact with moderate confidence.",
            "weak": "Contact exists in the model, but the confidence scores are poor. Treat with caution."}[name]
    return name, " ".join([base] + notes)
