/* interface.js - the "Interface" tab: where two predicted proteins touch, and where the catalytic sites are. */
var CONTACT = "#e5173f", NCBI_COL = "#1a9850", EST_COL = "#7b2ff7", SEL_COL = "#f5b800";
var PALE = {a: "#8fb0f7", b: "#f6b878"}, DARK = {a: "#2f6fed", b: "#f28e2b"};
var TITLES = {none: "The proteins do not touch", strong: "The proteins touch - high confidence",
              moderate: "The proteins touch - moderate confidence", weak: "The proteins touch - but AlphaFold is not confident",
              contact: "The proteins touch"};
var IPTM_MIN = 0.4;   // below this AlphaFold does not believe the proteins interact: no red "contact" marks
var CONF_WORD = {none: "-", strong: "High", moderate: "Medium", weak: "Low", contact: "?"};

function plddtColor(b) { return b > 90 ? "#0053d6" : b > 70 ? "#65cbf3" : b > 50 ? "#ffdb13" : "#ff7d45"; }
function plddtWord(b) { return b > 90 ? "very high" : b > 70 ? "confident" : b > 50 ? "low" : "very low"; }
function lerp(c1, c2, t) { return c1.map(function (v, i) { return Math.round(v + (c2[i] - v) * t); }); }
function ONE(name) {
  return {ALA: "A", ARG: "R", ASN: "N", ASP: "D", CYS: "C", GLN: "Q", GLU: "E", GLY: "G", HIS: "H", ILE: "I", LEU: "L",
          LYS: "K", MET: "M", PHE: "F", PRO: "P", SER: "S", THR: "T", TRP: "W", TYR: "Y", VAL: "V"}[name] || "?";
}

function initInterface(rootId, uploadId, job, fmt, modelUrl) {
  var root = document.getElementById(rootId);
  function $(r) { return root.querySelector('[data-role="' + r + '"]'); }
  var st = {data: null, pair: null, cutoff: 5, mode: "whole", color: "protein", layer: "dist",
            sel: null, selRes: null, force: false, viewer: null, bsa: null, pos: {}, sites: {}, tracksGeo: null, hoverLabel: null};
  var cv = $("map"), ctx = cv.getContext("2d");
  var tk = $("tracks"), tctx = tk.getContext("2d");
  var geo = null;

  /* ================================================================ data */
  function api(path, params) {
    var q = Object.keys(params).map(function (k) { return k + "=" + encodeURIComponent(params[k]); }).join("&");
    return fetch("/api/" + path + "/" + uploadId + "/" + job + "?" + q).then(function (r) {
      if (!r.ok) throw new Error(path + " failed (" + r.status + ")");
      return r.json();
    });
  }
  function load() {
    var p = {cutoff: st.cutoff}; if (st.pair) p.pair = st.pair;
    api("interface", p).then(function (d) {
      var newPair = (d.pair !== st.pair);
      st.data = d; st.pair = d.pair;
      st.pos = {a: {}, b: {}};
      d.a.ids.forEach(function (r, k) { st.pos.a[r] = k; });
      d.b.ids.forEach(function (r, k) { st.pos.b[r] = k; });
      if (newPair) { st.force = false; st.sel = null; st.selRes = null; st.bsa = null; buildSites(); loadBsa(); }
      render();
    }).catch(function (e) { $("banner").className = "banner weak"; $("banner").textContent = "Error: " + e.message; });
  }
  function loadBsa() {
    var pair = st.pair;
    api("bsa", {pair: pair}).then(function (b) { if (pair === st.pair) { st.bsa = b; renderSummary(); renderScores(); } });
  }
  function side(k) { return st.data[k]; }
  function lowIptm() { var v = st.data.metrics.iptm; return v !== null && v !== undefined && v < IPTM_MIN && !st.force; }
  function inContact(sd, i) { return !lowIptm() && sd.mind[i] <= st.data.cutoff; }

  /* ================================================================ render */
  function render() {
    var d = st.data, m = d.metrics;
    var b = $("banner");
    var lowI = m.iptm !== null && m.iptm !== undefined && m.iptm < IPTM_MIN;
    if (lowI) {
      b.className = "banner weak";
      b.innerHTML = "<b>No reliable interaction</b> &ndash; ipTM is " + m.iptm.toFixed(2) + " (below " + IPTM_MIN +
        "): AlphaFold does not believe these proteins interact, so the contact region is " + (st.force ? "shown" : "hidden") +
        " (the model only places them next to each other). <a href='#' data-role='force'>" + (st.force ? "Hide it again" : "Show it anyway") + "</a>";
      b.querySelector("[data-role=force]").onclick = function (e) { e.preventDefault(); st.force = !st.force; render(); };
    } else {
      b.className = "banner " + m.verdict;
      b.innerHTML = "<b>" + TITLES[m.verdict] + "</b> &ndash; " + m.verdict_text;
    }

    var sel = $("pair");
    if (sel.options.length !== d.pairs.length)
      sel.innerHTML = d.pairs.map(function (p) { var c = p.split("-"); return '<option value="' + p + '">Chain ' + c[0] + " and chain " + c[1] + "</option>"; }).join("");
    sel.value = d.pair;
    var lay = $("layer"), want = d.cp ? 2 : 1;
    if (lay.options.length !== want)
      lay.innerHTML = '<option value="dist">Minimum distance</option>' + (d.cp ? '<option value="cp">AlphaFold contact probability</option>' : "");
    lay.value = st.layer;

    renderSummary(); renderScores(); renderLegend();
    updateSites();
    drawMap(); renderTable(); drawTracks();
    applyView();
  }

  function renderSummary() {
    var d = st.data, m = d.metrics, n = lowIptm() ? 0 : m.n_contacts;
    var area = st.bsa ? "about " + Math.round(st.bsa.interface_area) + " Å² of surface is hidden by the contact. " : "";
    var c1 = '<div class="score ' + (n ? "main" : "") + '"><div class="label">Do they touch?</div><div class="value">' + (n ? "Yes" : "No") +
             '</div><div class="sub">' + (n ? n + " pairs of residues are closer than " + d.cutoff + " Å."
                                              : lowIptm() ? "Not reliable: ipTM is only " + m.iptm.toFixed(2) + " (below " + IPTM_MIN + ")."
                                                          : "The closest atoms are " + m.min_dist + " Å apart.") + "</div></div>";
    var c2 = '<div class="score"><div class="label">Size of the contact region</div><div class="value">' +
             (n ? m.n_res_a + " + " + m.n_res_b : "-") + '<span style="font-size:1.1rem"> residues</span></div><div class="sub">' +
             (n ? area + "Stable complexes usually bury more than ~1000 Å²." : "") + "</div></div>";
    var c3 = '<div class="score"><div class="label">Can we trust it?</div><div class="value">' + (n ? CONF_WORD[m.verdict] : "-") +
             '</div><div class="sub">' + (n && m.mean_pae !== null
               ? "AlphaFold expects the proteins&rsquo; relative position at the contact to be off by ~" + m.mean_pae.toFixed(0) +
                 " Å (under 5 Å is good). Residue confidence (pLDDT) there: " + (m.mean_plddt || 0).toFixed(0) + " of 100."
               : "") + "</div></div>";
    $("summary").innerHTML = c1 + c2 + c3;
  }

  function card(label, value, unit, hint) {
    return '<div class="score" title="' + hint + '"><div class="label">' + label + '</div><div class="value">' + value +
           (unit ? '<span style="font-size:1.1rem"> ' + unit + "</span>" : "") + "</div><div class=\"sub\">" + hint + "</div></div>";
  }
  function fmtv(v, dec) { return v === null || v === undefined ? "-" : v.toFixed(dec); }
  function renderScores() {
    var d = st.data, m = d.metrics, area = st.bsa ? Math.round(st.bsa.interface_area) : "...";
    $("scores").innerHTML =
      card("Contacts", m.n_contacts, "res. pairs", "Residue pairs closer than the contact distance") +
      card("Closest atoms", fmtv(m.min_dist, 1), "Å", "Smallest atom-atom distance between the proteins") +
      card("Interface pLDDT", fmtv(m.mean_plddt, 0), "", "AlphaFold confidence in each residue&rsquo;s structure, 0-100. Higher is better") +
      card("Interface PAE", fmtv(m.mean_pae, 1), "Å", "Expected position error between the two proteins at the contact. Lower is better") +
      card("Confident contacts", m.frac_confident === null ? "-" : Math.round(m.frac_confident * 100), "%", "Share of contacts with PAE below 5 Å") +
      card("pDockQ", fmtv(m.pdockq, 2), "", "Predicted interface quality. Above ~0.23 is acceptable (calibrated on AlphaFold2)") +
      card("ipTM", fmtv(m.iptm, 2), "", "AlphaFold&rsquo;s score for the whole pair. Above 0.6 is promising") +
      card("Interface area", area, "Å²", "Half of the surface area hidden by the contact");
  }

  function renderLegend() {
    var d = st.data, h = "";
    h += '<span><i class="sw" style="background:' + CONTACT + '"></i><b>Contact region</b> (closer than ' + d.cutoff + " Å to the other protein)</span>";
    if (st.color === "protein") {
      h += '<span><i class="sw" style="background:' + PALE.a + '"></i>Protein, chain ' + d.a.chain + "</span>" +
           '<span><i class="sw" style="background:' + PALE.b + '"></i>Protein, chain ' + d.b.chain + "</span>";
    } else {
      h += '<span><i class="sw" style="background:#0053d6"></i>Very confident (pLDDT &gt; 90)</span>' +
           '<span><i class="sw" style="background:#65cbf3"></i>Confident (70-90)</span>' +
           '<span><i class="sw" style="background:#ffdb13"></i>Low (50-70)</span>' +
           '<span><i class="sw" style="background:#ff7d45"></i>Very low (&lt; 50)</span>';
    }
    h += '<span><i class="sw" style="background:' + NCBI_COL + '"></i>Catalytic residues (NCBI)</span>' +
         '<span><i class="sw" style="background:' + EST_COL + '"></i>Catalytic residues (my estimate)</span>';
    $("legend").innerHTML = h;
  }

  /* ================================================================ 3D view */
  function contactIds(k) {
    var sd = side(k), out = [];
    sd.mind.forEach(function (v, i) { if (!lowIptm() && v <= st.data.cutoff) out.push(sd.ids[i]); });
    return out;
  }
  function baseCartoon(k) {
    return st.color === "plddt" ? {colorfunc: function (a) { return plddtColor(a.b); }} : {color: PALE[k]};
  }
  function applyView() {
    var v = st.viewer, d = st.data;
    if (!v || !d) return;
    var ra = contactIds("a"), rb = contactIds("b");
    v.setStyle({}, st.mode === "whole" ? {cartoon: {color: "#d5d9e2"}} : {});
    [["a", d.a.chain, ra], ["b", d.b.chain, rb]].forEach(function (s) {
      if (st.mode === "whole") v.setStyle({chain: s[1]}, {cartoon: baseCartoon(s[0])});
      if (s[2].length) v.setStyle({chain: s[1], resi: s[2]}, {cartoon: {color: CONTACT}, stick: {radius: 0.22, color: CONTACT}});
    });
    var empty = $("empty");
    if (!ra.length && !rb.length) {
      empty.style.display = "flex";
      empty.textContent = lowIptm() ? "ipTM is only " + d.metrics.iptm.toFixed(2) + ", so AlphaFold does not believe these proteins interact. No contact region is shown."
                                    : "The proteins do not come closer than " + d.cutoff + " Å, so there is no contact region to show.";
    } else empty.style.display = "none";
    v.render();
    redrawShapes();
  }
  function zoomInterface() {
    var v = st.viewer, d = st.data;
    if (!v || !d) return;
    var parts = [];
    [["a", d.a.chain], ["b", d.b.chain]].forEach(function (s) {
      var r = contactIds(s[0]); if (r.length) parts.push({chain: s[1], resi: r});
    });
    try { if (parts.length) v.zoomTo({or: parts}); else v.zoomTo(); } catch (e) { v.zoomTo(); }
    v.render();
  }
  function resAtom(chain, resi) {
    var a = st.viewer.selectedAtoms({chain: chain, resi: resi, atom: "CA"});
    if (!a.length) a = st.viewer.selectedAtoms({chain: chain, resi: resi});
    return a[0];
  }
  function marker(at, color, label, radius) {
    var c = {x: at.x, y: at.y, z: at.z};
    st.viewer.addSphere({center: c, radius: radius, color: color, alpha: 0.92});
    if (label) st.viewer.addLabel(label, {position: c, backgroundColor: color, fontColor: "white", fontSize: 17, inFront: true});
  }
  function redrawShapes() {       // shapes only: cheap, never rebuilds the cartoon
    var v = st.viewer, d = st.data;
    if (!v || !d) return;
    v.removeAllShapes(); v.removeAllLabels(); st.hoverLabel = null;
    ["a", "b"].forEach(function (k) {
      var sd = side(k), s = st.sites[sd.chain];
      if (!s) return;
      [["est", EST_COL, 1.5, "My "], ["ncbi", NCBI_COL, 1.9, "NCBI "]].forEach(function (t) {
        (s[t[0]] ? s[t[0]].ids : []).forEach(function (r) {
          var at = resAtom(sd.chain, r);
          if (at) marker(at, t[1], t[3] + ONE(sd.names[st.pos[k][r]]) + r, t[2]);
        });
      });
    });
    if (st.sel) {
      var A = resAtom(d.a.chain, d.a.ids[st.sel.i]), B = resAtom(d.b.chain, d.b.ids[st.sel.j]);
      if (A && B) {
        marker(A, "#1f4fd8", d.a.chain + ":" + d.a.ids[st.sel.i], 1.6);
        marker(B, "#b3122f", d.b.chain + ":" + d.b.ids[st.sel.j], 1.6);
        v.addCylinder({start: {x: A.x, y: A.y, z: A.z}, end: {x: B.x, y: B.y, z: B.z}, radius: 0.12, color: "black", dashed: true, fromCap: 1, toCap: 1});
      }
    }
    if (st.selRes) {
      var at = resAtom(st.selRes.chain, st.selRes.resi);
      if (at) marker(at, SEL_COL, null, 1.7);
    }
    v.render();
  }

  /* ================================================================ selecting residues */
  function selectResidue(chain, resi, fromViewer) {
    var d = st.data, k = chain === d.a.chain ? "a" : chain === d.b.chain ? "b" : null;
    if (!k) { $("resinfo").textContent = "Chain " + chain + " is not one of the two proteins being compared."; return; }
    var sd = side(k), i = st.pos[k][resi];
    if (i === undefined) return;
    st.selRes = {chain: chain, resi: resi, k: k};
    var dist = sd.mind[i], pl = sd.plddt[i], touching = inContact(sd, i), tags = [];
    var s = st.sites[chain] || {};
    if (s.ncbi && s.ncbi.ids.indexOf(resi) >= 0) tags.push('<span class="chip in">NCBI catalytic residue</span>');
    if (s.est && s.est.ids.indexOf(resi) >= 0) tags.push('<span class="chip in" style="background:#ece3ff;color:#4a14a6">my catalytic estimate</span>');
    $("resinfo").innerHTML = "<b>Protein " + k.toUpperCase() + "</b> (chain " + chain + ") &middot; residue <b>" + resi + " " + sd.names[i] + "</b><br>" +
      (touching ? '<span class="chip in" style="background:#ffe1e6;color:#a3122c">in the contact region</span>'
                : '<span class="chip out">outside the contact region</span>') +
      " " + dist.toFixed(1) + " Å from the other protein<br>" +
      "AlphaFold confidence here: " + plddtWord(pl) + " (pLDDT " + pl + ")<br>" + tags.join(" ");
    redrawShapes(); drawTracks();
  }

  /* ================================================================ protein maps (tracks) */
  function drawTracks() {
    var d = st.data;
    var ML = 200, PW = 920, LH = 20, GAP = 7, HEAD = 34, AXIS = 30, PADR = 20;
    var maxLen = Math.max(d.a.ids.length, d.b.ids.length);
    var block = HEAD + 4 * (LH + GAP) + AXIS;
    tk.width = ML + PW + PADR; tk.height = block * 2 + 8;
    tctx.fillStyle = "#fff"; tctx.fillRect(0, 0, tk.width, tk.height);
    st.tracksGeo = {ML: ML, PW: PW, maxLen: maxLen, block: block, HEAD: HEAD};
    ["a", "b"].forEach(function (k, n) {
      var sd = side(k), y0 = n * block + 4, len = sd.ids.length, w = PW / maxLen, s = st.sites[sd.chain] || {};
      tctx.textAlign = "left"; tctx.font = "bold 21px Segoe UI, sans-serif"; tctx.fillStyle = DARK[k];
      tctx.fillText("Protein " + k.toUpperCase() + " (chain " + sd.chain + ") \u2013 " + len + " residues", 0, y0 + 22);
      var lanes = [["AlphaFold confidence", null], ["Contact region", CONTACT], ["Catalytic (NCBI)", NCBI_COL], ["Catalytic (my estimate)", EST_COL]];
      lanes.forEach(function (ln, li) {
        var y = y0 + HEAD + li * (LH + GAP);
        tctx.font = "16px Segoe UI, sans-serif"; tctx.fillStyle = "#5b6578"; tctx.textAlign = "right";
        tctx.fillText(ln[0], ML - 10, y + 15);
        tctx.fillStyle = "#f1f3f8"; tctx.fillRect(ML, y, len * w, LH);
        for (var i = 0; i < len; i++) {
          var x = ML + i * w, color = null, ww = Math.max(w, 1);
          if (li === 0) { tctx.globalAlpha = 0.85; color = plddtColor(sd.plddt[i]); }
          else if (li === 1 && inContact(sd, i)) color = CONTACT;
          else if (li === 2 && s.ncbi && s.ncbi.set[sd.ids[i]]) { color = NCBI_COL; ww = Math.max(w, 4); x -= (ww - w) / 2; }
          else if (li === 3 && s.est && s.est.set[sd.ids[i]]) { color = EST_COL; ww = Math.max(w, 4); x -= (ww - w) / 2; }
          if (color) { tctx.fillStyle = color; tctx.fillRect(x, y, ww, LH); }
          tctx.globalAlpha = 1;
        }
      });
      // axis
      var ay = y0 + HEAD + 4 * (LH + GAP) - 2;
      tctx.strokeStyle = "#8a93a6"; tctx.fillStyle = "#1d2433"; tctx.font = "15px Segoe UI, sans-serif"; tctx.textAlign = "center";
      var step = [10, 20, 25, 50, 100, 200].filter(function (q) { return len / q <= 12; })[0] || 200;
      for (var i = 0; i < len; i++) if (sd.ids[i] % step === 0) {
        var x = ML + (i + .5) * w;
        tctx.beginPath(); tctx.moveTo(x, ay); tctx.lineTo(x, ay + 5); tctx.stroke();
        tctx.fillText(String(sd.ids[i]), x, ay + 21);
      }
      if (st.selRes && st.selRes.k === k) {
        var x2 = ML + (st.pos[k][st.selRes.resi] + .5) * w;
        tctx.strokeStyle = SEL_COL; tctx.lineWidth = 3;
        tctx.beginPath(); tctx.moveTo(x2, y0 + HEAD - 4); tctx.lineTo(x2, ay); tctx.stroke(); tctx.lineWidth = 1;
      }
    });
  }
  tk.style.cursor = "pointer";
  tk.addEventListener("click", function (e) {
    var g = st.tracksGeo; if (!g || !st.data) return;
    var r = tk.getBoundingClientRect(), s = tk.width / r.width;
    var x = (e.clientX - r.left) * s - g.ML, y = (e.clientY - r.top) * s;
    var n = Math.floor(y / g.block); if (n < 0 || n > 1) return;
    var k = n === 0 ? "a" : "b", sd = side(k), i = Math.floor(x / g.PW * g.maxLen);
    if (i >= 0 && i < sd.ids.length) selectResidue(sd.chain, sd.ids[i]);
  });

  /* ================================================================ catalytic sites */
  function lsKey(chain, kind) { return "af:" + job + ":" + chain + ":" + kind; }
  function parseSites(text, k) {
    var sd = side(k), ids = [], warn = [], seen = {};
    (text || "").split(/[,;\s]+/).forEach(function (tok) {
      if (!tok) return;
      var m = tok.match(/^([A-Za-z]{1,3})?(\d+)(?:[-\u2013](\d+))?$/);
      if (!m) { warn.push('"' + tok + '" was not understood'); return; }
      var a = +m[2], b = m[3] ? +m[3] : a;
      if (b < a) { var t = a; a = b; b = t; }
      if (b - a > 400) { warn.push('"' + tok + '" is too long a range'); return; }
      for (var r = a; r <= b; r++) {
        var i = st.pos[k][r];
        if (i === undefined) { warn.push("residue " + r + " is not in the model of chain " + sd.chain); continue; }
        if (m[1] && a === b) {
          var L = m[1].toUpperCase(), ok = L.length === 1 ? L === ONE(sd.names[i]) : L === sd.names[i];
          if (!ok) warn.push(tok + ": residue " + r + " is " + sd.names[i] + " (" + ONE(sd.names[i]) + ") in this model - check the numbering");
        }
        if (!seen[r]) { seen[r] = 1; ids.push(r); }
      }
    });
    var set = {}; ids.forEach(function (r) { set[r] = 1; });
    return {ids: ids, set: set, warn: warn};
  }

  function buildSites() {
    var d = st.data, h = "";
    ["a", "b"].forEach(function (k) {
      var sd = side(k), len = sd.ids.length;
      var fasta = ">" + job + "_chain" + sd.chain + "\n" + sd.seq;
      h += '<div class="sitecard" data-k="' + k + '"><h4 style="color:' + DARK[k] + '">Protein ' + k.toUpperCase() + " (chain " + sd.chain + ') <span style="font-weight:400;color:#5b6578;font-size:1rem">' + len + ' residues</span></h4>' +
           '<div class="tools"><button data-copy="' + k + '">Copy sequence</button>' +
           '<a href="https://www.ncbi.nlm.nih.gov/Structure/cdd/wrpsb.cgi" target="_blank" rel="noopener">Open NCBI CD-Search</a>' +
           '<a href="https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastp&PAGE_TYPE=BlastSearch" target="_blank" rel="noopener">NCBI BLAST</a></div>' +
           '<label>Catalytic residues according to NCBI</label>' +
           '<input type="text" data-site="ncbi" data-k="' + k + '" placeholder="e.g. H45, K48, D120-122" value="' + (localStorage.getItem(lsKey(sd.chain, "ncbi")) || "") + '">' +
           '<label>Where I think the catalytic site is</label>' +
           '<input type="text" data-site="est" data-k="' + k + '" placeholder="e.g. 45, 48, 118-125" value="' + (localStorage.getItem(lsKey(sd.chain, "est")) || "") + '">' +
           '<div class="res" data-res="' + k + '"></div></div>';
    });
    $("sites").innerHTML = h;
    st.fasta = {a: ">" + job + "_chain" + d.a.chain + "\n" + d.a.seq, b: ">" + job + "_chain" + d.b.chain + "\n" + d.b.seq};
  }
  $("sites").addEventListener("click", function (e) {
    var b = e.target.closest("button[data-copy]");
    if (!b) return;
    var txt = st.fasta[b.dataset.copy];
    var done = function () { b.textContent = "Copied!"; setTimeout(function () { b.textContent = "Copy sequence"; }, 1500); };
    if (navigator.clipboard && window.isSecureContext !== false) navigator.clipboard.writeText(txt).then(done, function () { fallbackCopy(txt); done(); });
    else { fallbackCopy(txt); done(); }
  });
  function fallbackCopy(t) {
    var ta = document.createElement("textarea"); ta.value = t; document.body.appendChild(ta); ta.select();
    try { document.execCommand("copy"); } catch (e) {} document.body.removeChild(ta);
  }
  var siteTimer = null;
  $("sites").addEventListener("input", function (e) {
    var inp = e.target.closest("input[data-site]"); if (!inp) return;
    var sd = side(inp.dataset.k);
    try { localStorage.setItem(lsKey(sd.chain, inp.dataset.site), inp.value); } catch (x) {}
    clearTimeout(siteTimer); siteTimer = setTimeout(function () { updateSites(); redrawShapes(); drawTracks(); }, 350);
  });

  function updateSites() {
    var d = st.data; if (!d) return;
    st.sites = {};
    var summary = {};
    ["a", "b"].forEach(function (k) {
      var sd = side(k), box = root.querySelector('[data-res="' + k + '"]'); if (!box) return;
      st.sites[sd.chain] = {};
      var html = "";
      [["ncbi", "NCBI"], ["est", "Your estimate"]].forEach(function (t) {
        var inp = root.querySelector('input[data-site="' + t[0] + '"][data-k="' + k + '"]');
        var res = parseSites(inp ? inp.value : "", k);
        st.sites[sd.chain][t[0]] = res;
        if (!res.ids.length && !res.warn.length) return;
        var inC = res.ids.filter(function (r) { return inContact(sd, st.pos[k][r]); });
        var closest = res.ids.length ? Math.min.apply(null, res.ids.map(function (r) { return sd.mind[st.pos[k][r]]; })) : null;
        html += "<div style='margin-top:12px'><b>" + t[1] + "</b>: ";
        if (res.ids.length) {
          html += res.ids.length + " residue" + (res.ids.length > 1 ? "s" : "") + " &middot; " +
                  (inC.length ? '<span class="chip in" style="background:#ffe1e6;color:#a3122c">' + inC.length + " in the contact region</span>"
                              : '<span class="chip out">outside the contact region</span>') +
                  " &nbsp;The closest one is " + closest.toFixed(1) + " Å from the other protein.";
          html += '<table class="mini"><tr><th>Residue</th><th>Distance to other protein</th><th></th></tr>';
          res.ids.forEach(function (r) {
            var i = st.pos[k][r], dd = sd.mind[i], c = inContact(sd, i);
            html += "<tr><td>" + ONE(sd.names[i]) + r + "</td><td>" + dd.toFixed(1) + " Å</td><td>" + (c ? "<b style='color:#a3122c'>contact</b>" : "") + "</td></tr>";
          });
          html += "</table>";
        }
        res.warn.forEach(function (w) { html += '<div class="warn" style="margin-top:6px">' + w + "</div>"; });
        html += "</div>";
        summary[sd.chain + t[0]] = res.ids;
      });
      var ncbi = st.sites[sd.chain].ncbi.ids, est = st.sites[sd.chain].est.ids;
      if (ncbi.length && est.length) {
        var shared = est.filter(function (r) { return ncbi.indexOf(r) >= 0; }).length;
        html += "<div style='margin-top:12px'>Your estimate shares <b>" + shared + " of " + est.length + "</b> residues with the NCBI site.</div>";
      }
      box.innerHTML = html;
    });
    renderCross();
  }

  function renderCross() {      // closest distance between the catalytic residues of the two proteins
    var d = st.data, v = st.viewer, out = $("crosssite");
    if (!v) { out.innerHTML = ""; return; }
    function all(k) {
      var sd = side(k), s = st.sites[sd.chain] || {}, ids = {};
      ["ncbi", "est"].forEach(function (t) { if (s[t]) s[t].ids.forEach(function (r) { ids[r] = 1; }); });
      return Object.keys(ids).map(function (r) { return resAtom(sd.chain, +r); }).filter(Boolean);
    }
    var A = all("a"), B = all("b");
    if (!A.length || !B.length) { out.innerHTML = ""; return; }
    var best = 1e9;
    A.forEach(function (p) { B.forEach(function (q) {
      var dd = Math.sqrt(Math.pow(p.x - q.x, 2) + Math.pow(p.y - q.y, 2) + Math.pow(p.z - q.z, 2)); if (dd < best) best = dd; }); });
    out.innerHTML = "The closest approach between the marked catalytic residues of the two proteins is <b>" + best.toFixed(1) + " Å</b> (Cα to Cα).";
  }

  /* ================================================================ contact map (inside "details") */
  function drawMap() {
    var d = st.data, n1 = d.a.ids.length, n2 = d.b.ids.length;
    var ML = 90, MT = 70, PW = 860, PH = Math.max(260, Math.min(1100, Math.round(PW * n1 / n2)));
    cv.width = ML + PW + 16; cv.height = MT + PH + 16;
    geo = {ML: ML, MT: MT, PW: PW, PH: PH, n1: n1, n2: n2};
    var off = document.createElement("canvas"); off.width = n2; off.height = n1;
    var oc = off.getContext("2d"), img = oc.createImageData(n2, n1), cut = d.cutoff;
    for (var i = 0; i < n1; i++) for (var j = 0; j < n2; j++) {
      var c;
      if (st.layer === "cp" && d.cp) c = lerp([255, 255, 255], [8, 48, 107], Math.sqrt(d.cp[i][j]));
      else {
        var dv = d.dist[i][j];
        c = (dv <= cut && !lowIptm()) ? lerp([139, 0, 0], [253, 141, 60], dv / cut) : lerp([226, 231, 240], [255, 255, 255], Math.min(1, (dv - cut) / (20 - cut)));
      }
      var o = (i * n2 + j) * 4;
      img.data[o] = c[0]; img.data[o + 1] = c[1]; img.data[o + 2] = c[2]; img.data[o + 3] = 255;
    }
    oc.putImageData(img, 0, 0);
    ctx.fillStyle = "#fff"; ctx.fillRect(0, 0, cv.width, cv.height);
    ctx.imageSmoothingEnabled = false; ctx.drawImage(off, ML, MT, PW, PH);
    ctx.strokeStyle = "#8a93a6"; ctx.lineWidth = 1; ctx.strokeRect(ML + .5, MT + .5, PW, PH);
    ctx.fillStyle = "#1d2433"; ctx.font = "18px Segoe UI, sans-serif";
    ticks(d.b.ids, n2, PW, function (pos, label) { ctx.textAlign = "center"; ctx.fillText(label, ML + pos, MT - 8); });
    ticks(d.a.ids, n1, PH, function (pos, label) { ctx.textAlign = "right"; ctx.fillText(label, ML - 8, MT + pos + 6); });
    ctx.font = "bold 19px Segoe UI, sans-serif"; ctx.textAlign = "left";
    ctx.fillStyle = DARK.b; ctx.fillText("Protein " + d.b.chain + " residues \u2192", ML, 24);
    ctx.save(); ctx.translate(18, MT + 4); ctx.rotate(Math.PI / 2);
    ctx.fillStyle = DARK.a; ctx.fillText("Protein " + d.a.chain + " residues \u2192", 0, 0); ctx.restore();
    if (st.sel) {
      var x = ML + (st.sel.j + .5) * PW / n2, y = MT + (st.sel.i + .5) * PH / n1;
      ctx.strokeStyle = "#e5173f"; ctx.lineWidth = 2;
      ctx.beginPath(); ctx.moveTo(x, MT); ctx.lineTo(x, MT + PH); ctx.moveTo(ML, y); ctx.lineTo(ML + PW, y); ctx.stroke();
      ctx.beginPath(); ctx.arc(x, y, 9, 0, 2 * Math.PI); ctx.stroke();
    }
  }
  function ticks(ids, n, len, cb) {
    var step = [5, 10, 20, 25, 50, 100, 200].filter(function (s) { return n / s <= 9; })[0] || 200;
    for (var k = 0; k < n; k++) if (ids[k] % step === 0) cb((k + .5) * len / n, String(ids[k]));
  }
  function cellAt(e) {
    var r = cv.getBoundingClientRect(), s = cv.width / r.width;
    var px = (e.clientX - r.left) * s - geo.ML, py = (e.clientY - r.top) * s - geo.MT;
    if (px < 0 || py < 0 || px >= geo.PW || py >= geo.PH) return null;
    return {i: Math.floor(py / geo.PH * geo.n1), j: Math.floor(px / geo.PW * geo.n2)};
  }
  function findContact(i, j) { return st.index ? st.index[i * 100000 + j] || null : null; }
  function pairText(i, j) {
    var d = st.data, c = findContact(i, j);
    var t = d.a.chain + ":" + d.a.ids[i] + " " + d.a.names[i] + " &harr; " + d.b.chain + ":" + d.b.ids[j] + " " + d.b.names[j] +
            " &nbsp;&middot;&nbsp; distance <b>" + d.dist[i][j] + " Å</b>";
    if (c && c.pae !== null) t += " &nbsp;&middot;&nbsp; PAE <b>" + c.pae + " Å</b>";
    if (d.cp) t += " &nbsp;&middot;&nbsp; contact prob. <b>" + d.cp[i][j] + "</b>";
    return t;
  }
  cv.style.cursor = "crosshair";
  cv.addEventListener("mousemove", function (e) { if (!st.data) return; var c = cellAt(e); if (c) $("mapinfo").innerHTML = pairText(c.i, c.j); });
  cv.addEventListener("click", function (e) { var c = cellAt(e); if (c) selectPair(c.i, c.j); });
  function selectPair(i, j) {
    st.sel = {i: i, j: j};
    drawMap(); $("mapinfo").innerHTML = pairText(i, j); redrawShapes();
    var rows = $("table").querySelectorAll("tr.row");
    for (var k = 0; k < rows.length; k++) {
      var on = (+rows[k].dataset.i === i && +rows[k].dataset.j === j);
      rows[k].classList.toggle("sel", on);
      if (on) rows[k].scrollIntoView({block: "nearest"});
    }
  }
  function renderTable() {
    var d = st.data;
    st.index = {};
    d.contacts.forEach(function (c) { st.index[c.a * 100000 + c.b] = c; });
    $("count").textContent = "(" + d.contacts.length + " pairs within " + d.cutoff + " Å)";
    var h = "<tr><th>#</th><th>Protein " + d.a.chain + "</th><th>Protein " + d.b.chain + "</th><th>Distance (Å)</th><th>PAE (Å)</th><th>Contact prob.</th><th>pLDDT " +
            d.a.chain + "</th><th>pLDDT " + d.b.chain + "</th></tr>";
    d.contacts.forEach(function (c, k) {
      h += '<tr class="row" data-i="' + c.a + '" data-j="' + c.b + '"><td>' + (k + 1) + "</td><td>" + d.a.ids[c.a] + " " + d.a.names[c.a] + "</td><td>" +
           d.b.ids[c.b] + " " + d.b.names[c.b] + "</td><td>" + c.d.toFixed(1) + "</td><td>" + (c.pae === null ? "-" : c.pae.toFixed(1)) + "</td><td>" +
           (c.cp === null ? "-" : c.cp.toFixed(2)) + "</td><td>" + d.a.plddt[c.a] + "</td><td>" + d.b.plddt[c.b] + "</td></tr>";
    });
    if (!d.contacts.length) h += '<tr><td colspan="8" style="padding:18px">No residue pairs within ' + d.cutoff + " Å.</td></tr>";
    $("table").innerHTML = h;
  }
  $("table").addEventListener("click", function (e) { var tr = e.target.closest("tr.row"); if (tr) selectPair(+tr.dataset.i, +tr.dataset.j); });
  $("csv").onclick = function () {
    var d = st.data, lines = [["chain_a", "res_a", "name_a", "chain_b", "res_b", "name_b", "distance_A", "pae_A", "contact_prob", "plddt_a", "plddt_b"].join(",")];
    d.contacts.forEach(function (c) {
      lines.push([d.a.chain, d.a.ids[c.a], d.a.names[c.a], d.b.chain, d.b.ids[c.b], d.b.names[c.b], c.d, c.pae === null ? "" : c.pae,
                  c.cp === null ? "" : c.cp, d.a.plddt[c.a], d.b.plddt[c.b]].join(","));
    });
    var a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([lines.join("\n")], {type: "text/csv"}));
    a.download = job + "_" + d.pair + "_contacts.csv"; a.click();
  };

  /* ================================================================ controls */
  $("pair").onchange = function () { st.pair = this.value; load(); };
  $("cutoff").onchange = function () {
    var c = parseFloat(this.value);
    if (!(c >= 1 && c <= 15)) { this.value = st.cutoff; return; }
    st.cutoff = c; load();
  };
  $("layer").onchange = function () { st.layer = this.value; drawMap(); };
  $("zoom").onclick = zoomInterface;
  function seg(role, key, attr) {
    $(role).addEventListener("click", function (e) {
      var b = e.target.closest("button"); if (!b) return;
      st[key] = b.dataset[attr];
      Array.prototype.forEach.call($(role).children, function (x) { x.classList.toggle("on", x === b); });
      renderLegend(); applyView();
    });
  }
  seg("modes", "mode", "mode"); seg("colors", "color", "color");

  /* ================================================================ start */
  var box = $("viewer");
  if (typeof $3Dmol === "undefined") { box.textContent = "3Dmol.js failed to load"; }
  else fetch(modelUrl).then(function (r) { return r.text(); }).then(function (txt) {
    var v = $3Dmol.createViewer(box, {backgroundColor: "white"});
    v.addModel(txt, fmt);
    st.viewer = v;
    v.setClickable({}, true, function (a) { selectResidue(a.chain, a.resi, true); });
    v.setHoverable({}, true, function (a) {
      if (st.hoverLabel) v.removeLabel(st.hoverLabel);
      st.hoverLabel = v.addLabel(a.chain + ":" + a.resi + " " + a.resn,
        {position: a, backgroundColor: "#1d2433", fontColor: "white", fontSize: 16, backgroundOpacity: 0.85});
    }, function () { if (st.hoverLabel) { v.removeLabel(st.hoverLabel); st.hoverLabel = null; } });
    var wait = setInterval(function () {
      if (st.data) { clearInterval(wait); v.resize(); applyView(); zoomInterface(); updateSites(); }
    }, 50);
  }).catch(function (e) { box.textContent = "Viewer error: " + e; });
  load();
}
