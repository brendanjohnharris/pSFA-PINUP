# pSFA: Inferring Non-Stationarity in Complex Systems

This repository contains the analysis and figure-generation code for the pSFA/PINUP project.

The overarching aim of the project is to infer latent sources of **non-stationarity directly from multivariate observations of complex dynamical systems**. Rather than assuming that the parameters governing a system remain fixed over time, we ask whether slowly varying changes in the system can be recovered from the evolving statistical structure of the observed data.

We first study this problem in controlled **time-varying vector autoregressive (VAR) systems**, where the latent source of non-stationarity is known and recovery can be quantified directly. These simulations are used to characterise when different representations of the observed system — including node- and edge-level statistics — contain sufficient information to recover the underlying time-varying parameter.

We then test the approach on neural recordings from the **Allen Brain Observatory Neuropixels Visual Coding dataset**. Here, the goal is to infer spontaneous arousal-linked non-stationarity from multivariate visual-cortical LFP activity alone, and subsequently compare the inferred latent trajectory with pupil area as an independent physiological proxy for arousal.

This repository contains the code used to generate the main VAR and Neuropixels figures, supplementary analyses, and associated result tables.

## Setup

```bash
python3.12 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Running the notebooks

All three notebooks live at the repo root, next to `src/`, and can be opened and run directly
with Jupyter started from this directory:

- **`Figure_2_VAR.ipynb`** — main-text VAR figure (panels A, C/D, E).
- **`VAR_supplement.ipynb`** — supplementary VAR figures (Figs S1–S6).
- **`Figure_3_Neuropixels.ipynb`** — Neuropixels application figure and its supplementary figures
  (Figs S7–S11). Its raw inputs (~39GB, not tracked) are built into `neuropixels/data/` by the
  Julia scripts in `neuropixels/` (see `neuropixels/README.md`), and are only read when a file in
  `data/fig3/` is missing. To read them from somewhere else:

  ```bash
  export NEUROPIXELS_DATA_ROOT=/path/to/your/neuropixels/functional_connectivity
  ```

## Figure data

Each notebook caches the results of its heavy calculations in `data/<fig>/`, and writes its
figures (SVG, PDF and PNG) to `plots/<fig>/`, each with a CSV of exactly what it plots:

```
data/{fig2,fig2_supp,fig3}/     cached results; the notebooks load these instead of recomputing
plots/{fig2,fig2_supp,fig3}/    figures + <figure>_<object>.csv source data
```

A rerun loads the cached results and only redraws (on a busy 32-core server: about 6, 7 and 31
minutes for the three notebooks from scratch; 20--30 s each from the cache). With `data/fig3/`
present, `Figure_3_Neuropixels.ipynb` runs without the raw NeuroPixels data.

To recompute something, delete its file in `data/<fig>/` and rerun the notebook. Each cached file
has a `.params.json` beside it, and a notebook whose parameters no longer match stops and names
the file to delete. Changes to the code in `src/` are not detected: after editing it, delete the
affected files in `data/` by hand.

## Layout

```
src/            shared pipeline code (simulation, feature construction, SFA fitting, sweeps)
data/           cached results of each notebook's heavy calculations
plots/          figures and their source-data CSVs
neuropixels/    Julia scripts that build the Neuropixels inputs (neuropixels/data/), and the
                cortex outlines for the spatial maps (visual_cortex.svg)
```
