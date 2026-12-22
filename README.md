# AlphaFold 3 viewer

> **Note:** This is an early version. I am working on it and plan to make changes in the coming days.

A small website that runs on your own computer and answers: **do these two proteins really interact, and where do they touch?**
Your files stay on your computer; nothing is uploaded to the internet.

## What you need

- Python 3.9+ and a web browser
- `pip install flask numpy matplotlib`
- AlphaFold 3 output files of your prediction:
  - `*_model.cif` - the 3D structure
  - `*_summary_confidences.json` - overall scores (ipTM, pTM)
  - `*_confidences.json` - per-residue confidence (PAE)

## Run

```bash
python upload_app.py
```

Open http://127.0.0.1:5001, choose the files (one or several predictions, any order) and press **Analyze**.

**Want to try it first?** The folder `example data for analysis/` contains ready-made AlphaFold 3 predictions
(`example 1`: beta + alpha hemoglobin dimer, `example 2`: GFP + alpha hemoglobin).
Select the three files of one example (`*_model.cif`, `*_summary_confidences.json`, `*_confidences.json`) and press **Analyze**.
The viewer always uses port **5001**.
Stop with `Ctrl + C`. If port 5001 is busy: `python upload_app.py 5002`.

## The tabs

### Results
- **Score cards** - see the table below.
- **3D structure** - rotate with the mouse. *Color by chain* or *Color by pLDDT* (blue = confident, orange = not confident).
- **PAE map** - how sure AlphaFold is about the position of one residue relative to another. Dark = sure.
  The two off-diagonal blocks show A relative to B: **dark = the interaction is trusted**. Click to see the residues in 3D.

### Interface
Where the two proteins touch.
- **Touching distance** - residues closer than this (default 5 Å) count as touching. Change it and everything updates.
- **Three summary boxes** - do they touch, how big is the contact region (stable complexes bury >1000 Å²), and **can we trust it** (High / Medium / Low).
  The verdict combines the confidence of the touching residues with the overall ipTM: low ipTM always lowers it,
  because AlphaFold places two chains next to each other even when they do not really interact.
  If **ipTM is below 0.4** the red contact region is hidden everywhere (a "Show it anyway" link in the banner brings it back).
- **3D view** - contact region in red; choose whole proteins or contact only; click a residue for details.
- **Protein maps** - each protein as a line, contact region marked.
- **Catalytic site** - check whether the active site lies in the contact region:
  copy the sequence, paste it into NCBI CD-Search (link on the page), type the active-site residues it reports
  (e.g. `H45, K48, D120-122`), and optionally your own guess. They are marked in 3D and on the maps.
- **Detailed numbers** (collapsed) - contact map, residue table, CSV download.

## What the numbers mean

| Number | Meaning | Read it as |
|---|---|---|
| **ipTM** | Confidence in the *interaction* between the chains | >0.8 strong, 0.6-0.8 grey zone, <0.6 probably no interaction |
| **pTM** | Confidence in the overall fold | >0.5 good |
| **pLDDT** | Confidence in each residue (0-100) | >90 very high, 70-90 good, <50 poor/disordered |
| **PAE** | Expected position error (Å) between two residues | Low = sure of the arrangement |
| **Interface PAE** | Average PAE of the touching residues | <5 Å good |
| **pDockQ** | Interface quality score | >0.23 acceptable |

A prediction is not an experiment: a high score means AlphaFold is confident, not that the interaction is proven.

## Problems

- `No module named flask` -> run the `pip install` line above.
- "None of the files looked like AlphaFold output" -> select files ending as listed above.
- No PAE map or "confidence unknown" -> `_confidences.json` is missing.
