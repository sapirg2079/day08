# AlphaFold 3 viewer (Flask)

A small website that runs on your own computer and helps you answer one question about AlphaFold 3 predictions:

> **Do these two proteins really interact, and where do they touch?**

You do not need to know Python to use it. You do need to run two or three commands once (see *Quick start*).
Nothing is sent to the internet - your files stay on your computer.

---

## Contents

1. [What is in this project](#1-what-is-in-this-project)
2. [What you need](#2-what-you-need)
3. [Quick start](#3-quick-start)
4. [Tool A - Upload viewer](#4-tool-a--upload-viewer-upload_apppy) (tabs: Upload, Results, Interface)
5. [Tool B - Operon overview](#5-tool-b--operon-overview-apppy)
6. [Glossary: every number explained](#6-glossary-every-number-explained)
7. [How to read the result: a short guide](#7-how-to-read-the-result-a-short-guide)
8. [Troubleshooting](#8-troubleshooting)
9. [File list](#9-file-list)

---

## 1. What is in this project

There are **two separate websites**. Use whichever fits what you have.

| | Tool A: Upload viewer | Tool B: Operon overview |
|---|---|---|
| Start with | `python upload_app.py` | `python app.py` |
| Best for | Looking closely at **one or a few** predictions | Comparing **many** pairs (for example a whole operon, ~150 pairs) |
| You give it | The AlphaFold output files, by uploading them in the browser | A folder of AlphaFold results, processed once with `prepare.py` |
| You get | 3D structure, PAE map, contact region, contact map, residue table, catalytic-site marking | A ranked table of all pairs and one heat-map of all pairs |

---

## 2. What you need

- **Python 3.9 or newer** (check with `python --version`).
- Three Python packages: `flask`, `numpy`, `matplotlib`.
- A normal web browser (Chrome, Edge, Firefox).
- **AlphaFold 3 output files** for the proteins you care about (see below).
- Internet is **not** required to run the tool. (The 3D viewer library is already included in `static/`.)

### Which AlphaFold files?

AlphaFold 3 writes a folder per prediction. The viewer uses three files from it:

| File ending | What it is | Used for |
|---|---|---|
| `_model.cif` | The predicted 3D structure | 3D view, finding which residues touch |
| `_summary_confidences.json` | A few overall scores (ipTM, pTM ...) | The score cards |
| `_confidences.json` | The big table of confidence per residue pair (PAE) | The PAE map and the "can we trust it" verdict |

You can upload several predictions at once, in any order. Files are matched into one prediction by the name before the ending.
Other files (`data.json`, `TERMS_OF_USE.md`, ...) are ignored.

---

## 3. Quick start

Open a terminal (on Windows: PowerShell) in this folder, then:

```bash
# 1. install the three packages, once
pip install flask numpy matplotlib

# 2. start the upload viewer
python upload_app.py
```

Open **http://127.0.0.1:5000** in your browser. Select your files and press **Analyze**.

To stop the website, go back to the terminal and press `Ctrl + C`.

> Uploaded files are kept in a temporary folder for the time the program runs. When you stop the program, they are no longer used.
> Upload size limit: 500 MB per upload.

If port 5000 is busy, choose another: `python upload_app.py 5002` and open `http://127.0.0.1:5002`.

---

## 4. Tool A - Upload viewer (`upload_app.py`)

### Tab 1: Upload (home page)

Pick one or more files with the file picker and press **Analyze**. That is all.
If none of the files look like AlphaFold output, you get a message and can try again.

### Tab 2: Results

One card per prediction (job). It shows:

**Score cards**

| Card | Meaning (short) | Good value |
|---|---|---|
| **ipTM** | How much AlphaFold believes the *two proteins interact with each other in the predicted arrangement*. The most important number for "do they interact?". | > 0.8 high confidence, 0.6-0.8 grey zone, < 0.6 probably no |
| **pTM** | How much AlphaFold believes the *overall fold* of the whole complex is right. | > 0.5 |
| **min interchain PAE** | The smallest expected position error between the two proteins, in Å. | Lower is better (a few Å = confident) |
| **ranking score** | AlphaFold's own score used to choose the best model among its 5 samples. | Higher is better |
| **clash** | Whether atoms overlap unrealistically. | `0.0` = no clash |

**3D structure**
- Rotate with the left mouse button, zoom with the wheel, move with the right button.
- **Color by chain** - each protein gets its own color.
- **Color by pLDDT** - colors show AlphaFold's confidence in each part: dark blue = very high (> 90), light blue = confident (70-90), yellow = low (50-70), orange = very low (< 50). Orange regions are often flexible or disordered; do not trust their exact shape.
- **Reset view** - go back to the default zoom.

**PAE map (Predicted Aligned Error)**
- A square picture. Each point answers: *"If I line the structure up on residue X (row), how many Å might AlphaFold be wrong about residue Y (column)?"*
- **Dark green = small error = confident. Light = large error = not confident.**
- The black lines mark where protein A ends and protein B begins.
- The two off-diagonal blocks (top-right and bottom-left) are the interesting ones: they say how sure AlphaFold is about the position of A relative to B. **If they are dark, the interaction is trusted. If they are light, the proteins were just placed next to each other without confidence.**
- Click anywhere on the map to highlight those two residues in the 3D view.

### Tab 3: Interface

This tab is about **where the two proteins touch**. Open it from the tab bar at the top. It has these sections:

#### 3.1 Controls

| Control | What it does |
|---|---|
| **Proteins** (drop-down) | If the prediction has more than two chains, choose which two to compare. |
| **Count as touching when closer than ... Å** | The distance rule that decides "touching". Default 5 Å (typical contact distance for atoms of two molecules). Raise it (for example 8 Å) to include near contacts, lower it (4 Å) to keep only tight contacts. The whole page updates. |

#### 3.2 The three summary boxes

1. **Do they touch?** Yes/No, and how many residue pairs are closer than your distance rule.
2. **Size of the contact region** - how many residues of each protein take part, and how much surface area is hidden by the contact (in Å²). Stable complexes usually bury **more than about 1000 Å²**. A tiny area suggests a weak or accidental contact.
3. **Can we trust it?** A verdict: **High / Medium / Low**.

How the verdict is decided:

- It first looks at the **touching residues only**: their PAE (position error between the proteins) and their pLDDT (residue confidence).
  - High: PAE < 5 Å **and** pLDDT >= 80
  - Medium: PAE < 10 Å **and** pLDDT >= 70
  - Low: anything worse
- Then it checks the **overall ipTM**, and this can only *lower* the verdict:
  - ipTM < 0.4 -> Low, no matter what. The text says AlphaFold does not believe the proteins interact.
  - ipTM < 0.6 -> at most Medium.

**Why the extra ipTM check?** In any prediction, AlphaFold *always* puts the two chains somewhere, usually next to each other. So "they touch in the model" says nothing about reality. A small interface can also look very confident locally (low PAE) while the overall ipTM stays low. The verdict therefore only says "High" when both the local and the global scores agree.

#### 3.3 3D view and "What to show"

- **Whole proteins / Contact region only** - show everything, or only the touching part.
- **Color by protein / Color by confidence** - protein colors, or pLDDT colors (as above).
- **Zoom to contact region** - centers the camera on the interface.
- The **contact region** is painted **red**.
- **Color key** explains the colors currently in use.
- **Selected residue** - click any residue in the 3D view or on a map to see its name, number, pLDDT, and whether it is in the contact region.

#### 3.4 Protein maps

Each protein is drawn as a horizontal line from its first to its last residue. Red parts are the contact region. Click a position to find that residue in 3D. Catalytic residues (next section) are also marked here.

#### 3.5 Catalytic site

This section helps you check whether the **active site** (catalytic residues) lies in the contact region - useful if you suspect one protein regulates or blocks the other.

There is one card per protein:

1. **Copy sequence** - copies the protein sequence (FASTA format) to your clipboard.
2. **Open NCBI CD-Search** - opens NCBI's tool in a new tab. Paste the sequence and press Submit. In the results look for the line **"Active site"** (or *catalytic residues*); it lists residues such as `H45, K48`.
3. Type those residues into **"Catalytic residues according to NCBI"**. Format: single residues and ranges separated by commas, e.g. `H45, K48, D120-122`. The letter is optional (`45, 48, 120-122` works). If you give a letter, the page checks it against the model and warns you if the residue at that number is a different amino acid - a quick way to catch wrong numbering.
4. In **"Where I think the catalytic site is"** type your own estimate (for example from the literature or from a similar enzyme) in the same format.
5. The residues are marked in color in 3D (green = NCBI, purple = yours) and on the protein maps. The page tells you whether they lie **inside the contact region**, and how many residues your estimate shares with the NCBI list.

What you type is remembered in your browser for next time. The sequence is only sent to NCBI if **you** paste it into their website.

#### 3.6 Detailed numbers (click to expand)

Hidden by default; open "Detailed numbers, contact map and residue table".

| Item | Meaning |
|---|---|
| **Contacts** | Number of residue pairs closer than your distance rule. |
| **Closest atoms** | The smallest distance (Å) between any atom of A and any atom of B. |
| **Interface pLDDT** | Average residue confidence (0-100) of the touching residues. Higher is better. |
| **Interface PAE** | Average expected position error (Å) between the two proteins at the contact. Lower is better. |
| **Confident contacts** | Percent of contacts that have PAE < 5 Å. |
| **pDockQ** | A single score for interface quality, built from the number of contacts and their pLDDT. Above about 0.23 is "acceptable". It was calibrated on an older AlphaFold version, so treat it as a rough guide. |
| **ipTM** | See the glossary. Above 0.6 is promising. |
| **Interface area** | Surface area hidden by the contact (Å²), averaged over the two proteins. |
| **Contact map** | A grid: rows = residues of protein A, columns = residues of protein B. A colored cell = those two residues touch. The *"colored by"* menu switches between **Minimum distance** and **AlphaFold contact probability** (AlphaFold's own estimate that two residues are in contact). Click a cell to see that pair in 3D. |
| **Contacting residues table** | Every touching residue pair with distance, PAE and contact probability. **Download CSV** saves it for Excel. |

---

## 5. Tool B - Operon overview (`app.py`)

Use this when you have **many** predictions, for example every pair of proteins in an operon.

**Step 1 - summarize your results once**

```bash
python prepare.py /path/to/your/alphafold_runs
```

- `prepare.py` searches the whole folder tree for `*_summary_confidences.json`, so it does not matter whether each job has its own folder or not.
- The job name must end with the two protein/gene IDs, for example `dfr1_2698162308_2698162309` -> system **dfr1**, proteins **2698162308** and **2698162309**. If your names look different, edit the function `split_pair()` in `prepare.py`.
- It writes a small file `summary.csv` (one row per prediction). This takes seconds.

**Step 2 - start the site**

```bash
python app.py
```

Open **http://127.0.0.1:5000** (use `python app.py` *or* `python upload_app.py` on port 5000, not both at once - or start the upload viewer on another port as shown above).

**Pages**

| Page | What it shows |
|---|---|
| **Home page, top** | One heat-map with every protein against every protein, colored by ipTM. Bright squares are the pairs worth a closer look. |
| **Home page, table** | All pairs, sorted by ipTM (best first). Rows with ipTM > 0.6 are highlighted green. Columns: system, pair, ipTM, pTM, min interchain PAE. Click a pair to open it. |
| **Pair page** | The scores of one pair and its PAE map. |

A good workflow: find promising pairs in Tool B, then upload their three files into Tool A to study the interface.

---

## 6. Glossary: every number explained

| Term | Plain-language meaning | How to read it |
|---|---|---|
| **pLDDT** | AlphaFold's confidence **in each residue's own position/shape**, 0-100. | > 90 very high, 70-90 confident, 50-70 low, < 50 very low (often disordered). |
| **PAE** (Predicted Aligned Error) | The expected error, in Å, of the position of residue Y if the structure is aligned on residue X. It tells you about **relative position of two parts**. | Low = sure about the arrangement. High = parts may be arranged differently. |
| **pTM** | One score (0-1) for how correct the **overall fold** of the whole complex is. | > 0.5 means the overall fold is likely right. |
| **ipTM** | One score (0-1) for how correct the **relative position of the chains**, i.e. the interaction. | > 0.8 high confidence, 0.6-0.8 grey zone, < 0.6 likely not a real interaction. |
| **min interchain PAE** | The best (lowest) PAE between a residue of A and a residue of B. | Can be low by luck, so **do not use it alone**; check ipTM too. |
| **ranking score** | AlphaFold's internal score used to pick the best of its 5 models. | Only for comparing models of the same job. |
| **clash** | Whether atoms are overlapping. | `0.0` = none. |
| **Contact** | Two residues, one from each protein, with atoms closer than the chosen distance (default 5 Å). | |
| **Contact region / interface** | All the residues that are in contact. | Painted red. |
| **Buried surface area (interface area)** | How much protein surface is covered when the proteins bind. | Roughly > 1000 Å² for stable complexes. |
| **pDockQ** | A single predicted quality score of the interface. | > 0.23 acceptable. |
| **Contact probability** | AlphaFold's own probability (0-1) that two residues are in contact. | Higher = more sure. |
| **Catalytic / active site** | The residues that do the chemical reaction of an enzyme. | |

---

## 7. How to read the result: a short guide

Go through this in order:

1. **Look at ipTM first.** Below 0.4: very probably no interaction, stop. Above 0.8: strong prediction.
   Between: continue carefully.
2. **Open the PAE map.** Are the two off-diagonal blocks dark? If yes, AlphaFold is sure about how the proteins are arranged.
3. **Open the Interface tab.** Read the verdict and its explanation text. Is the contact area reasonable (hundreds to thousands of Å²)?
4. **Check pLDDT of the contact region** (Color by confidence). Orange contact residues = untrustworthy.
5. **Catalytic site:** does the active site lie inside the contact region? Then one protein may block or regulate the other.

Important: **a prediction is not an experiment.** A high score means AlphaFold is confident, not that the interaction is proven.
A low score does not prove there is no interaction - AlphaFold can miss real ones, especially for flexible or small interfaces.

---

## 8. Troubleshooting

| Problem | What to do |
|---|---|
| `python` is not recognized | Install Python from python.org and tick "Add Python to PATH", or try `py` instead of `python`. |
| `No module named flask` | Run `pip install flask numpy matplotlib`. |
| "Address already in use" | Another program uses the port. Start on another port: `python upload_app.py 5002`. |
| "None of the files looked like AlphaFold output" | Select files ending in `_model.cif`, `_summary_confidences.json`, `_confidences.json`. |
| The Interface tab says there is no model | The `_model.cif` file was not uploaded. |
| No PAE map / the verdict says "confidence is unknown" | The `_confidences.json` file is missing. |
| Upload fails with an error about size | The limit is 500 MB per upload; upload fewer predictions at once. |
| The 3D view is empty | Refresh the page; check that the file `static/3Dmol-min.js` exists. |
| Home table is empty (Tool B) | Run `python prepare.py <folder>` first, so that `summary.csv` exists. |

---

## 9. File list

| File / folder | What it does |
|---|---|
| `upload_app.py` | Tool A: the upload website (Upload, Results, Interface tabs). |
| `app.py` | Tool B: the operon overview website. |
| `prepare.py` | Builds `summary.csv` for Tool B. |
| `parse_af.py` | Reads AlphaFold JSON files. Edit this if your output format differs. |
| `interface_analysis.py` | The calculations behind the Interface tab: contacts, buried surface, pDockQ, verdict. |
| `static/interface.js` | The browser code of the Interface tab. |
| `static/3Dmol-min.js` | The 3D molecule viewer library (included). |
| `templates/` | The HTML pages. |
| `summary.csv` | Output of `prepare.py`. |
| `blast_lookup.py` | Old automatic NCBI BLAST lookup. **Not used any more**; can be deleted. |
| `af3_predictions/` | Your AlphaFold data. Not uploaded to GitHub (too large). |
