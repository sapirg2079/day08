# AlphaFold operon viewer

A small Flask site for looking at ~150 pairwise AlphaFold predictions at once.

## Install (once)
pip install flask numpy matplotlib

## Step 1 - crunch the runs into one small file
python prepare.py /path/to/your/alphafold_runs

Walks the whole tree, so it does not matter whether each job sits in its own
folder or all files are in one directory. It finds jobs by their
`*_summary_confidences.json` file and reads the pair from the job name,
e.g. `dfr1_2698162308_2698162309` -> system `dfr1`, genes `2698162308` and
`2698162309`. Edit `split_pair()` in prepare.py if your names differ.
Writes `summary.csv` - a few KB, one row per job.

## Step 2 - run the site
python app.py
Open http://127.0.0.1:5001

## Files
- parse_af.py  - reads AlphaFold JSON. The only file to edit if your output
                 format differs (AF Server / ColabFold / AF2-multimer).
- prepare.py   - run once, builds summary.csv
- app.py       - the Flask site, 4 routes
- templates/   - the three HTML pages

## How it stays fast
prepare.py reads ONLY the tiny `*_summary_confidences.json` of each job, which
already contains ipTM, pTM and the minimum interchain PAE - the 2 MB
`*_confidences.json` is never opened. The site reads only summary.csv, and
parses one full PAE matrix on demand when you click a pair (~0.2 s).
The `_model.cif` and the big input `.json` are not used at all.

## Next things to add
- cutoff slider for ipTM
- catalytic site positions drawn on the PAE plot
- operon diagram with arcs between interacting genes
