"""Two levels of figure data, after BaselinePCALab.jl.

    data/<fig>/    dense results of the heavy calculations behind a figure
    plots/<fig>/   the figures (svg, pdf, png) and one CSV per plotted object

`cached` loads a result from data/<fig>/ when the file exists and otherwise
computes and saves it, so a rerun only redraws. Delete a file in data/<fig>/ to
recompute it on the next run. Each result has a `<name>.params.json` beside it;
asking for the same file with different parameters raises StaleCacheError rather
than loading results computed under the old ones. Changes to the analysis code
in src/ are not detected: delete the affected files by hand.
"""

import json
import os
import time
from pathlib import Path
from typing import Callable

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patheffects import withStroke

ROOT = Path(__file__).resolve().parent.parent

# Shared figure style: the lettering of Fig. 1 at the sizes Network Neuroscience asks for (sans serif,
# 8 to 14 pt, at most 7 x 10 in). Every figure is drawn at its printed size (figsize in inches) and
# never rescaled, so font sizes and line widths are the points on the page.
ONE, FULL = 3.5, 6.85   # width of a single plot, and of a plot that fills the supplement's text width
STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "mathtext.fontset": "cm",
    "font.size": 8, "axes.labelsize": 9, "axes.titlesize": 10, "figure.titlesize": 10,
    "axes.linewidth": 0.5, "grid.linewidth": 0.4, "lines.linewidth": 1.0, "patch.linewidth": 0.5,
    "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
    "xtick.major.pad": 2.5, "ytick.major.pad": 2.5, "axes.labelpad": 2.5, "axes.titlepad": 4,
    "figure.dpi": 150, "mathtext.cal": "sans", "legend.handlelength": 1.5, "legend.borderaxespad": 0.3,
}
PART = dict(fontsize=10.5, fontweight="bold")   # part labels: i), ii), ...
PSFA = dict(math_fontfamily="custom")           # sets the p of $p$-SFA in Arial italic, as in Fig. 1
HALO = [withStroke(linewidth=2, foreground="white")]   # keeps text legible where a line crosses it

PAYLOAD_TYPES = {".csv": pd.DataFrame, ".npz": dict, ".json": dict}


class StaleCacheError(RuntimeError):
    """A cached file exists but was computed with different parameters."""


def data_dir(fig: str) -> Path:
    path = ROOT / "data" / fig
    path.mkdir(parents=True, exist_ok=True)
    return path


def plots_dir(fig: str) -> Path:
    path = ROOT / "plots" / fig
    path.mkdir(parents=True, exist_ok=True)
    return path


def _jsonable(x):
    """Parameters as plain JSON values (ranges and arrays become lists)."""
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in sorted(x.items(), key=lambda kv: str(kv[0]))}
    if isinstance(x, (list, tuple, range, np.ndarray)):
        return [_jsonable(v) for v in x]
    if isinstance(x, np.generic):
        return x.item()
    if x is None or isinstance(x, (bool, int, float, str)):
        return x
    raise TypeError(f"cache parameter of type {type(x).__name__} is not JSON-serialisable: {x!r}")


def _check_payload(payload, path: Path):
    kind = PAYLOAD_TYPES.get(path.suffix)
    if kind is None:
        raise ValueError(f"unsupported cache file type {path.suffix!r}; use one of {sorted(PAYLOAD_TYPES)}")
    if not isinstance(payload, kind):
        raise TypeError(f"{path.name} needs a {kind.__name__}, got {type(payload).__name__}")


def _write(payload, path: Path):
    """Write via a temporary file, so an interrupted run never leaves a partial file."""
    tmp = path.with_name(path.name + ".tmp")
    try:
        if path.suffix == ".csv":
            payload.to_csv(tmp, index=False)
        elif path.suffix == ".npz":
            with open(tmp, "wb") as fh:
                np.savez(fh, **payload)
        else:
            tmp.write_text(json.dumps(payload, indent=1))
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def _read(path: Path):
    if path.suffix == ".csv":
        return pd.read_csv(path)
    if path.suffix == ".npz":
        with np.load(path) as z:
            return {k: z[k] for k in z.files}
    return json.loads(path.read_text())


def cached(fig: str, name: str, compute: Callable[[], object], params: dict | None = None):
    """Load data/<fig>/<name> if it exists, else compute(), save and reload it.

    The extension of `name` fixes the payload: .csv a DataFrame (saved without its
    index), .npz a dict of arrays, .json a dict. The reloaded file is returned even
    on the computing run, so cold and cached runs see identical values.
    """
    folder = data_dir(fig)
    path = folder / name
    sidecar = folder / f"{name}.params.json"
    rel = path.relative_to(ROOT)
    want = {} if params is None else json.loads(json.dumps(_jsonable(params)))

    if path.exists():
        if params is not None:
            have = json.loads(sidecar.read_text()) if sidecar.exists() else {}
            if have != want:
                changed = sorted(k for k in set(want) | set(have) if have.get(k) != want.get(k))
                raise StaleCacheError(
                    f"{rel} was computed with different parameters ({', '.join(changed)}); "
                    f"delete it to recompute")
        print(f"[cache] loaded {rel}")
        return _read(path)

    t0 = time.perf_counter()
    payload = compute()
    _check_payload(payload, path)
    _write(want, sidecar)
    _write(payload, path)
    print(f"[cache] computed {rel} in {time.perf_counter() - t0:.1f} s")
    return _read(path)


def save_figure(fig, figname: str, name: str, sources: dict[str, pd.DataFrame], **savefig_kw):
    """Save plots/<figname>/<name>.{svg,pdf,png} and <name>_<key>.csv per source.

    Output is byte-identical across runs (no timestamps, fixed SVG ids), so
    rerunning a notebook does not churn committed figures.
    """
    folder = plots_dir(figname)
    metadata = {"svg": {"Date": None}, "pdf": {"CreationDate": None}, "png": {}}
    with plt.rc_context({"svg.hashsalt": name}):
        for ext in ("svg", "pdf", "png"):
            kw = {"dpi": 300, **savefig_kw} if ext == "png" else dict(savefig_kw)
            fig.savefig(folder / f"{name}.{ext}", metadata=metadata[ext], **kw)
    for key, df in sources.items():
        df.to_csv(folder / f"{name}_{key}.csv", index=False)
    print(f"saved {folder.relative_to(ROOT)}/{name}.{{svg,pdf,png}} + {len(sources)} csv")
