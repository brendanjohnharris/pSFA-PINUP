# NeuroPixels data

Julia scripts that build the inputs to `Figure_3_Neuropixels.ipynb` from the Allen Brain Observatory
[Visual Coding NeuroPixels](https://portal.brain-map.org/circuits-behavior/visual-coding-neuropixels)
dataset. Everything is written to `neuropixels/data/`, which the notebook reads.

`visual_cortex.svg`, from AllenNeuropixelsBase.jl, holds the outlines of the visual areas for the
notebook's spatial maps.

## Setup

1. Install Julia 1.12 (`juliaup add 1.12`).
2. Create `neuropixels/LocalPreferences.toml` (untracked) pointing at the folder where the Allen data
   should be cached, or already is:

   ```toml
   [AllenNeuropixelsBase]
   datadir = "/path/to/allen/cache"
   ```

3. Install the environment, from the repository root:

   ```bash
   JULIA_NUM_PRECOMPILE_TASKS=1 julia +1.12 --project=neuropixels -e 'using Pkg; Pkg.instantiate()'
   ```

   This also builds a Python environment with the AllenSDK in `neuropixels/.CondaPkg/`.
   Precompile one package at a time as above: AllenSDK.jl and NWBStream.jl both set up the
   Python environment while precompiling, and in parallel they deadlock on its lock.

## Running

Run the scripts in this order, from anywhere (each starts its own Julia):

1. **`select_sessions.jl`** chooses the Functional Connectivity sessions: VISp recorded with
   located units, eye tracking available, LFP available. Writes
   `data/session_tables/functional_connectivity.json`.
2. **`retrieve_data.jl`** downloads each selected session (into the Allen cache) and saves the
   longest spontaneous epoch to `data/functional_connectivity/<session>/`: `metadata.json`,
   `pupilarea.tsv` (pupil area, pi/4 * height * width), `runspeed.tsv`, and
   `probe_<id>_<area>.tsv` per visual-cortex probe (LFP averaged within each cortical layer,
   plus the average over all layer 1--6 channels in the last column). A probe with no usable
   layer 1--6 channels gets an empty `probe_<id>_<area>.empty.tsv` instead. Sessions already
   complete are skipped, so it can be rerun after an interruption.
3. **`qc_sessions.jl`** applies the quality control and writes `data/qc.json` and `data/qc.csv`
   (one row per session, with the limits as columns). A session is excluded if its VISp probe has
   no usable LFP. Of the rest, a session is excluded if the surface channel of its shallowest probe
   (100 channels = 1 mm of insertion) or its median absolute running speed is an outlier: more than
   1.5 interquartile ranges beyond the quartiles across sessions.
   `Figure_3_Neuropixels.ipynb` reads its exclusions from `data/qc.csv`.

`data/session_tables/` and `data/qc.*` are small and tracked; the per-session folders (about
39 GB) are not.
