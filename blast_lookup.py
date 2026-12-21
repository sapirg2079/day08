"""
blast_lookup.py - find the NCBI annotation of a protein from its sequence.

Uses only NCBI's documented programmatic interfaces (BLAST URL API + E-utilities),
never scraping, and never sends an e-mail address (only the tool name).
Flow:  BLASTP against RefSeq proteins  ->  best homolog  ->  its GenPept record
       (Region / Site features, which come from NCBI's conserved-domain annotation)
       ->  map those positions onto the query through the BLAST alignment.

A lookup is started ONLY when the user clicks the button in the browser.
Runs in a background thread; the browser polls get_status().
"""
import hashlib, json, re, threading, time, urllib.parse, urllib.request, uuid

BLAST = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
TOOL = "af3-interface-viewer"
POLL_EVERY = 20           # seconds between status checks (NCBI asks for >= 10 s)
MAX_WAIT = 300            # give up after 5 minutes of waiting (wall-clock)

JOBS = {}                 # job id -> {status, message, result, error}
CACHE = {}                # sequence hash -> result
_run_lock = threading.Lock()      # one BLAST at a time
_gap_lock = threading.Lock()
_last = [0.0]


def _throttle(gap):
    with _gap_lock:
        wait = _last[0] + gap - time.time()
        if wait > 0:
            time.sleep(wait)
        _last[0] = time.time()


def _http(url, data=None, gap=3.0):
    _throttle(gap)
    req = urllib.request.Request(url, data=data, headers={"User-Agent": TOOL})
    with urllib.request.urlopen(req, timeout=60) as r:
        text = r.read().decode("utf-8", "replace")
    if "recaptcha" in text.lower():
        raise RuntimeError("NCBI asked for a human check (reCAPTCHA); try again later")
    return text


# ---------------------------------------------------------------- public API
DATABASES = {"swissprot": "Swiss-Prot (curated, fast)", "refseq_protein": "RefSeq (all proteins, can be slow)"}


def start(seq, db="swissprot"):
    if db not in DATABASES:
        db = "swissprot"
    key = hashlib.sha1((db + seq).encode()).hexdigest()
    job_id = uuid.uuid4().hex[:12]
    if key in CACHE:
        JOBS[job_id] = dict(status="done", message="(cached)", result=CACHE[key], error=None)
        return job_id
    JOBS[job_id] = dict(status="queued", message="Waiting to start...", result=None, error=None)
    threading.Thread(target=_run, args=(job_id, seq, key, db), daemon=True).start()
    return job_id


def get_status(job_id):
    return JOBS.get(job_id)


def _set(job_id, **kw):
    JOBS[job_id].update(kw)


def _run(job_id, seq, key, db):
    with _run_lock:
        try:
            _set(job_id, status="running", message="Sending the sequence to NCBI BLAST...")
            result = lookup(seq, lambda m: _set(job_id, message=m), db=db)
            CACHE[key] = result
            _set(job_id, status="done", message="Done", result=result)
        except Exception as e:                       # shown to the user as text
            _set(job_id, status="error", error=str(e), message="Failed")


# ---------------------------------------------------------------- BLAST
def lookup(seq, progress, rid=None, db="swissprot"):
    if rid is None:
        rid, rtoe = _submit(seq, db)
        progress(f"Submitted to NCBI (job {rid}). BLAST usually takes 30-90 seconds...")
        time.sleep(min(max(int(rtoe or 0), 10), 20))      # never trust a long NCBI estimate blindly
    start = time.time()
    while True:
        info = _http(f"{BLAST}?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}&tool={TOOL}", gap=10)
        status = re.search(r"Status=(\w+)", info)
        status = status.group(1) if status else "UNKNOWN"
        if status == "READY":
            if "ThereAreHits=yes" not in info:
                return dict(found=False, reason="BLAST found no similar protein in this database. Try the RefSeq option.")
            break
        if status in ("FAILED", "UNKNOWN"):
            raise RuntimeError(f"NCBI reported status {status} for the BLAST job")
        waited = int(time.time() - start)
        if waited > MAX_WAIT:
            raise RuntimeError(f"NCBI's BLAST queue is slow right now (job {rid} still waiting after {MAX_WAIT // 60} minutes). Try again later.")
        progress(f"NCBI is still searching (queue position unknown)... {waited} s")
        time.sleep(POLL_EVERY)

    raw = _http(f"{BLAST}?CMD=Get&FORMAT_TYPE=JSON2_S&RID={rid}&tool={TOOL}", gap=10)
    hits = json.loads(raw)["BlastOutput2"][0]["report"]["results"]["search"]
    qlen = hits["query_len"]
    ranked = []
    for h in hits["hits"]:
        hsp = h["hsps"][0]
        ranked.append((hsp["identity"] / max(hsp["align_len"], 1), (hsp["query_to"] - hsp["query_from"] + 1) / qlen, h))
    ranked.sort(key=lambda t: (-(t[0] * t[1]), -t[1]))

    progress("Reading the annotation of the best match...")
    for ident, cov, h in ranked[:3]:                 # first homolog that actually carries annotation
        d = h["description"][0]
        gp = parse_genpept(_http(f"{EFETCH}?db=protein&id={d['accession']}&rettype=gp&retmode=text&tool={TOOL}"))
        if gp["regions"] or gp["sites"]:
            return _build(seq, qlen, d, h["hsps"][0], ident, cov, gp)
    ident, cov, h = ranked[0]
    return _build(seq, qlen, h["description"][0], h["hsps"][0], ident, cov, dict(regions=[], sites=[], definition="", organism=""))


def _submit(seq, db):
    data = urllib.parse.urlencode({
        "CMD": "Put", "PROGRAM": "blastp", "DATABASE": db, "QUERY": seq,
        "HITLIST_SIZE": 8, "EXPECT": 0.001, "tool": TOOL}).encode()
    html = _http(BLAST, data=data, gap=12)
    rid = re.search(r"RID = (\S+)", html)
    if not rid:
        raise RuntimeError("NCBI did not accept the BLAST request")
    rtoe = re.search(r"RTOE = (\d+)", html)
    return rid.group(1), int(rtoe.group(1)) if rtoe else 15


# ---------------------------------------------------------------- GenPept parsing
def _positions(loc):
    out = []
    for a, b in re.findall(r"(\d+)(?:\.\.(\d+))?", loc):
        a = int(a); b = int(b) if b else a
        if b - a < 5000:
            out.extend(range(a, b + 1))
    return out


def parse_genpept(text):
    definition = re.search(r"^DEFINITION\s+(.*?)(?=^\S)", text, re.S | re.M)
    organism = re.search(r"^\s+ORGANISM\s+(.*)$", text, re.M)
    feats, cur, q, in_quote = [], None, None, False
    in_features = False
    for line in text.splitlines():
        if line.startswith("FEATURES"):
            in_features = True; continue
        if line.startswith("ORIGIN"):
            break
        if not in_features:
            continue
        if line[:5] == "     " and line[5:6] != " ":
            cur = dict(key=line[5:21].strip(), loc=line[21:].strip(), q={})
            feats.append(cur); q = None; in_quote = False
        elif cur is not None and line.startswith(" " * 21):
            txt = line[21:]
            if txt.startswith("/") and not in_quote:
                name, _, val = txt[1:].partition("=")
                q = name
                cur["q"][q] = val.strip()
                in_quote = val.count('"') % 2 == 1
            elif q is not None and in_quote:
                cur["q"][q] += " " + txt.strip()
                in_quote = cur["q"][q].count('"') % 2 == 1
            elif q is None:
                cur["loc"] += txt.strip()
    clean = lambda s: s.strip().strip('"')
    regions, sites = [], []
    for f in feats:
        qq = {k: clean(v) for k, v in f["q"].items()}
        pos = _positions(f["loc"])
        if f["key"] == "Region" and pos:
            regions.append(dict(name=qq.get("region_name") or qq.get("note", "region"), note=qq.get("note", ""),
                                start=min(pos), end=max(pos), cdd=qq.get("db_xref", "")))
        elif f["key"] == "Site" and pos:
            sites.append(dict(type=qq.get("site_type", "site"), note=qq.get("note", ""), positions=pos))
    return dict(regions=regions, sites=sites,
                definition=re.sub(r"\s+", " ", definition.group(1)).strip() if definition else "",
                organism=organism.group(1).strip() if organism else "")


# ---------------------------------------------------------------- map hit -> query
def _alignment_map(hsp):
    m, q, h = {}, hsp["query_from"], hsp["hit_from"]
    for qc, hc in zip(hsp["qseq"], hsp["hseq"]):
        if qc != "-" and hc != "-":
            m[h] = q
        if qc != "-":
            q += 1
        if hc != "-":
            h += 1
    return m


def _build(seq, qlen, desc, hsp, ident, cov, gp):
    amap = _alignment_map(hsp)
    sites = []
    for s in gp["sites"]:
        mapped = sorted({amap[p] for p in s["positions"] if p in amap})
        if mapped:
            sites.append(dict(type=s["type"], note=s["note"], residues=mapped,
                              lost=len(s["positions"]) - len(mapped)))
    regions = []
    for r in gp["regions"]:
        inside = sorted(amap[p] for p in range(r["start"], r["end"] + 1) if p in amap)
        if inside:
            regions.append(dict(name=r["name"], note=r["note"], start=inside[0], end=inside[-1], cdd=r["cdd"]))
    warnings = []
    if ident < 0.9:
        warnings.append(f"Only {ident * 100:.0f}% identical to the match - the residue numbers may not transfer exactly. Check them.")
    if cov < 0.8:
        warnings.append(f"The match covers only {cov * 100:.0f}% of your protein.")
    if not sites:
        warnings.append("The matched record has no annotated sites.")
    return dict(found=True, hit=dict(accession=desc["accession"], title=desc.get("title", gp.get("definition", "")),
                                     organism=desc.get("sciname", gp.get("organism", "")),
                                     identity=round(ident * 100, 1), coverage=round(cov * 100, 1),
                                     evalue=hsp["evalue"], query_len=qlen),
                regions=regions, sites=sites, warnings=warnings)
