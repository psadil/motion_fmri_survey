"""Functional connectivity for HCPYA participants at each amount of resting-state data.

Follows Ooi et al.'s (2025) connectivity without censoring, as computed by
CBIG_ME_calc_HCP_FC.m and CBIG_ME_ComputeFC.m (CBIG repository,
stable_projects/predict_phenotypes/Ooi2024_ME/utilities/FC_utils; vers
"no_censoring", run order 25):

1. Runs: the four 3T resting-state runs (MSMAll, ICA-FIX cleaned), in
   alphabetical order: REST1_LR, REST1_RL, REST2_LR, REST2_RL. A participant
   without all four is an error: the model pool (get_model_pool() in
   R/cost.R) holds only participants with four runs.
2. Global signal regression, within each run: the mean of all cortical
   grayordinates and its temporal derivative are regressed out, along with a
   constant and a linear trend. Ooi et al. read CBIG's
   *_hp2000_clean_regress.dtseries.nii, which had the same signals regressed
   out (Li et al., 2019, https://doi.org/10.1016/j.neuroimage.2019.04.016) but
   are not part of the HCP release.
3. Regions: the 400 Schaefer parcels (fs_LR 32k dlabel) and the 19 subcortical
   structures of the CIFTI file, in the order of Ooi et al.'s
   CBIG_ME_HCP_labels.txt. A region's time series is the mean over its
   grayordinates. Cortical labels are matched to the data by surface vertex, so
   the dlabel may include the medial wall (64,984 vertices) or not (59,412).
4. Amount of data: for T = 2, 4, ..., 58 min, the first ceil(T / 0.72 s)
   frames, taken from the runs in order. Each run's regions are correlated over
   the frames it contributes, and the runs' Fisher z values are averaged,
   weighted by frames, then transformed back to r. A run that would contribute
   a single frame is left out, as in Ooi et al. The four runs hold 4,800 frames
   (57.6 min), so T = 58 min uses all of them.

Averaging over grayordinates and regressing out the global signal are both
linear in the data, so the script regresses the region means, which gives the
same result as regressing every grayordinate first (as CBIG's files did) with
far less memory. The data must be finite.

Output: <out>/sub=<sub>/length=<seconds>/data.parquet with columns edge
("<i>_<j>", i < j) and value (r). Regions are numbered 1-400 for the Schaefer
parcels (in label order) and 401-419 for the subcortical structures, matching
the rows of Ooi et al.'s 419 x 419 matrices.

Differences from make_hcp_fc.py in psadil/cost-of-motion, which produced the
earlier data/corr:
- Cortical parcels: dlabel entries were assigned to data columns by position,
  which misaligns them unless the dlabel lists exactly the data's 59,412
  vertices.
- Subcortical regions: CBIG's .label files index FieldTrip's layout, in which
  the subcortical voxels start at 64,984, but were applied to nibabel's 91,282
  columns. Each region was shifted 5,572 grayordinates into other structures,
  and the six regions for the pallidum, putamen, and thalamus fell past the
  last column and were dropped.
- Global signal: the parcel label values (1-400) were used as column indices,
  so the regressor averaged columns 1-400, and its derivative began with the
  signal's first value instead of 0.
- Estimator: grayordinates were z-scored, the runs were concatenated in random
  order, and regions were correlated over the concatenated series.
  participant_fc(shuffle_runs=True) restores a random run order (seeded by
  participant ID).

The targets pipeline calls participant_fc() for each participant of the model
pool (target `fc` in _targets.R, through R/models.R).
"""

import logging
import math
import os
import random
import time
from pathlib import Path

import nibabel as nb
import numpy as np
import polars as pl

logging.basicConfig(
    format="%(asctime)s | %(levelname)-8s | %(message)s", level=logging.INFO
)

RUNS =("rfMRI_REST1_LR", "rfMRI_REST1_RL", "rfMRI_REST2_LR", "rfMRI_REST2_RL")
LENGTHS = tuple(range(120, 3481, 120))  # seconds; python/lrr.py uses the same
TR = 0.72
CORTEX = ("CIFTI_STRUCTURE_CORTEX_LEFT", "CIFTI_STRUCTURE_CORTEX_RIGHT")
# The order of the .label files in Ooi et al.'s CBIG_ME_HCP_labels.txt.
SUBCORTICAL = tuple(
    "CIFTI_STRUCTURE_" + structure
    for structure in (
        "CEREBELLUM_LEFT",
        "THALAMUS_LEFT",
        "CAUDATE_LEFT",
        "PUTAMEN_LEFT",
        "PALLIDUM_LEFT",
        "BRAIN_STEM",
        "HIPPOCAMPUS_LEFT",
        "AMYGDALA_LEFT",
        "ACCUMBENS_LEFT",
        "DIENCEPHALON_VENTRAL_LEFT",
        "CEREBELLUM_RIGHT",
        "THALAMUS_RIGHT",
        "CAUDATE_RIGHT",
        "PUTAMEN_RIGHT",
        "PALLIDUM_RIGHT",
        "HIPPOCAMPUS_RIGHT",
        "AMYGDALA_RIGHT",
        "ACCUMBENS_RIGHT",
        "DIENCEPHALON_VENTRAL_RIGHT",
    )
)
# Bound on |r| before the Fisher transform, like CBIG_StableAtanh. Only the
# diagonal reaches it, and the output leaves the diagonal out.
MAX_R = 1 - 1e-7


def grayordinate_regions(bm: nb.cifti2.BrainModelAxis, dlabel: Path) -> np.ndarray:
    """Region number of each grayordinate in `bm`, or 0 for none.

    Parcels are numbered by the rank of their label key (1-400 for Schaefer),
    and the subcortical structures follow in the order of SUBCORTICAL.
    """
    img = nb.load(dlabel)
    keys = np.rint(img.get_fdata()[0]).astype(np.int64)
    labelled = img.header.get_axis(1)
    parcels = np.unique(keys[keys != 0])
    rank = np.where(keys != 0, np.searchsorted(parcels, keys) + 1, 0)

    regions = np.zeros(len(bm), dtype=np.int64)
    for structure in CORTEX:
        src, dst = labelled.name == structure, bm.name == structure
        if not src.any() or not dst.any():
            raise ValueError(f"{structure} is missing from the data or {dlabel}")
        if labelled.nvertices[structure] != bm.nvertices[structure]:
            raise ValueError(f"{dlabel} and the data have different {structure} meshes")
        by_vertex = np.zeros(bm.nvertices[structure], dtype=np.int64)
        by_vertex[labelled.vertex[src]] = rank[src]
        regions[dst] = by_vertex[bm.vertex[dst]]
    for region, structure in enumerate(SUBCORTICAL, start=len(parcels) + 1):
        dst = bm.name == structure
        if not dst.any():
            raise ValueError(f"the data have no grayordinates in {structure}")
        regions[dst] = region

    empty = np.setdiff1d(np.arange(1, len(parcels) + 1), regions)
    if empty.size:
        raise ValueError(f"parcels without grayordinates in the data: {parcels[empty - 1]}")
    return regions


def regress_global_signal(x: np.ndarray, gs: np.ndarray) -> np.ndarray:
    """Residuals of x (frames x regions) on a constant, a linear trend, gs and its derivative."""
    t = np.arange(len(gs), dtype=np.float64)
    dgs = np.diff(gs, prepend=gs[0])
    # Centring and scaling leave the residuals unchanged and keep the fit well
    # conditioned (gs carries the image intensity, about 10^4).
    design = np.column_stack(
        [np.ones_like(t)] + [(v - v.mean()) / v.std() for v in (t, gs, dgs)]
    )
    beta, *_ = np.linalg.lstsq(design, x, rcond=None)
    return x - design @ beta


def region_timeseries(paths: list[Path], dlabel: Path) -> list[np.ndarray]:
    """Global-signal-regressed region time series (frames x regions), one per run."""
    series, first, members, cortex = [], None, [], []
    for path in paths:
        img = nb.load(path)
        bm = img.header.get_axis(1)
        if first is None:
            first = bm
            regions = grayordinate_regions(bm, dlabel)
            members = [np.flatnonzero(regions == r) for r in range(1, regions.max() + 1)]
            cortex = [s for name, s, _ in bm.iter_structures() if name in CORTEX]
        elif bm != first:
            raise ValueError(f"{path} has different grayordinates from {paths[0]}")

        data = np.asanyarray(img.dataobj)
        if not np.isfinite(data).all():
            raise ValueError(f"{path} has non-finite values")
        gs = sum(data[:, s].sum(axis=1, dtype=np.float64) for s in cortex) / sum(
            s.stop - s.start for s in cortex
        )
        x = np.column_stack([data[:, m].mean(axis=1, dtype=np.float64) for m in members])
        series.append(regress_global_signal(x, gs))
    return series


def frames_by_run(n_frames: int, run_lengths: list[int]) -> list[int]:
    """Frames each run contributes to the first n_frames, as in CBIG_ME_ComputeFC.m."""
    used = []
    for n in run_lengths:
        remaining = n_frames - sum(used)
        if n <= remaining:
            used.append(n)
            continue
        if remaining > 1:  # a single frame cannot be correlated, so it is left out
            used.append(remaining)
        break
    return used


def connectivity(series: list[np.ndarray], frames: list[int]) -> np.ndarray:
    """Average of the runs' Fisher z, weighted by frames, transformed back to r."""
    z = sum(
        k * np.arctanh(np.clip(np.corrcoef(s[:k], rowvar=False), -MAX_R, MAX_R))
        for s, k in zip(series, frames)
    )
    return np.tanh(z / sum(frames))


def write_atomic(df: pl.DataFrame, dst: Path) -> None:
    """Write via a temporary file so an interrupted job leaves no partial output."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(f".{dst.name}.{os.getpid()}.tmp")
    df.write_parquet(tmp)
    tmp.replace(dst)


def participant_fc(
    sub,
    hcp,
    out,
    dlabel,
    lengths=LENGTHS,
    shuffle_runs: bool = False,
) -> list[str]:
    """Connectivity of one participant at each amount of data in `lengths`.

    Reads the participant's four runs from `hcp` (the HCP1200 folder) and
    writes <out>/sub=<sub>/length=<seconds>/data.parquet for each of
    `lengths` (seconds), replacing earlier files. Returns the paths, in the
    order of `lengths`. A missing run is an error.
    """
    sub = str(sub)
    hcp, out, dlabel = Path(hcp), Path(out), Path(dlabel)
    results = hcp / sub / "MNINonLinear" / "Results"
    paths = [results / run / f"{run}_Atlas_MSMAll_hp2000_clean.dtseries.nii" for run in RUNS]
    if missing := [p.parent.name for p in paths if not p.exists()]:
        raise FileNotFoundError(f"{sub}: missing {', '.join(missing)} in {hcp}")
    if shuffle_runs:
        paths = random.Random(int(sub)).sample(paths, len(paths))
    logging.info(f"{sub}: runs in order {[p.parent.name for p in paths]}")

    start = time.perf_counter()
    series = region_timeseries(paths, dlabel)
    rows, cols = np.triu_indices(series[0].shape[1], k=1)
    edges = pl.Series("edge", [f"{a + 1}_{b + 1}" for a, b in zip(rows, cols)])
    run_lengths = [len(s) for s in series]
    dsts = []
    for length in lengths:
        length = int(length)
        dst = out / f"sub={sub}" / f"length={length}" / "data.parquet"
        frames = frames_by_run(math.ceil(length / TR), run_lengths)
        values = connectivity(series, frames)[rows, cols]
        if not np.isfinite(values).all():
            raise ValueError(f"{sub}, length {length}: non-finite connectivity")
        write_atomic(pl.DataFrame([edges, pl.Series("value", values)]), dst)
        logging.info(f"{sub}: {length=} s, frames by run {frames}")
        dsts.append(str(dst))
    logging.info(
        f"{sub}: {series[0].shape[1]} regions, {len(edges)} edges, "
        f"{len(dsts)} lengths in {time.perf_counter() - start:.0f} s"
    )
    return dsts
