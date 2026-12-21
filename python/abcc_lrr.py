"""Predict ABCD phenotypes from resting-state connectivity in three contrasts of motion.

A unit is a child's connectivity from one rest run, or the average of several
runs' connectivity (python/abcc_fc.py). Each contrast has two groups of units,
low and high:

- c1: children in the bottom and top thirds of mean FD over rest runs 1 and 2,
  formed within each site. The groups are different children.
- c2: each child's cleanest (low) and noisiest (high) rest run. The groups are
  the same children.
- c3: children in the bottom (low) and top (high) thirds of mean FD in the
  session's task runs, formed within each site and matched one to one on the
  FD and position of one rest run each, and on site (match_runs()).

A block holds units that are kept together: a child in c1 and c2, a matched
pair in c3. In c2 and c3 each block has one unit in each group, and the two
groups' training sets come from the same blocks.

The models are those of python/lrr.py: fractional ridge from the Gram matrix,
with the covariates regressed from the phenotypes and, optionally, FD's slope
removed from the features, all estimated in every training set, in the inner
loop as in the outer. The Gram matrix covers the units of both groups, so each
group's model is scored on the test units of both groups (cross-prediction).
Outer and inner folds are groups of sites, so no site is in both the training
and the test units of a fit.

Permutations refit the models after the groups are re-formed:
- site (c1): the grouping FD is shuffled within each site and the thirds are
  formed again;
- block (c2, c3): each block's two units swap groups with probability 1/2.
Permutation 0 is the observed grouping, and permutation p draws from a
generator seeded with (seed, p).
"""

import logging
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl
from sklearn.base import clone

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lrr

# Permutation scheme of each contrast
CONTRASTS = {"c1": "site", "c2": "block", "c3": "block"}
GROUPS = ("low", "high")
UNIT_COLUMNS = [
    "unit",
    "key",
    "sub",
    "site",
    "block",
    "fd",
    "group_fd",
    "in_low",
    "in_high",
    "age",
    "sex",
]
# Measures fit only when asked for: the positive control, motion in the task runs
CONTROL_MEASURES = ("fd_task",)
N_OUTER = 5
N_INNER = 5
CELLS = [(g, h) for g in GROUPS for h in GROUPS]  # (training group, test group)
VERSIONS = ["fold", "pool"]


# --- data ---------------------------------------------------------------------


def check_blocks(units: pl.DataFrame, contrast: str, label: str) -> None:
    in_low = units.get_column("in_low").to_numpy()
    in_high = units.get_column("in_high").to_numpy()
    if (in_low & in_high).any():
        raise ValueError(f"{label}: a unit is in both groups")
    blocks = units.group_by("block").agg(
        n=pl.len(),
        n_low=pl.col("in_low").sum(),
        n_high=pl.col("in_high").sum(),
        n_sites=pl.col("site").n_unique(),
    )
    if CONTRASTS[contrast] == "block":
        bad = blocks.filter(
            (pl.col("n") != 2)
            | (pl.col("n_low") != 1)
            | (pl.col("n_high") != 1)
            | (pl.col("n_sites") != 1)
        )
        if bad.height:
            raise ValueError(
                f"{label}: {bad.height} blocks do not have one unit in each "
                "group at one site"
            )
    elif blocks.height and blocks.get_column("n").max() != 1:
        raise ValueError(f"{label}: contrast {contrast} has one unit per block")


def read_units(units_src: Path, contrast: str) -> pl.DataFrame:
    """All of the contrast's units, in the order of the rows of its Gram matrix."""
    if contrast not in CONTRASTS:
        raise ValueError(f"contrast must be one of {sorted(CONTRASTS)}")
    units = pl.read_parquet(units_src)
    missing = set(UNIT_COLUMNS) - set(units.columns)
    if missing:
        raise ValueError(f"{units_src} lacks columns {sorted(missing)}")
    units = units.sort("unit")
    if not np.array_equal(units.get_column("unit").to_numpy(), np.arange(units.height)):
        raise ValueError(f"{units_src}: units must be numbered from 0 without gaps")
    if units.select(UNIT_COLUMNS).null_count().to_numpy().any():
        raise ValueError(f"{units_src} has missing values")
    check_blocks(units, contrast, str(units_src))
    return units


def select_measures(
    units: pl.DataFrame, contrast: str, measures=None
) -> tuple[pl.DataFrame, list[str]]:
    """The units with every chosen measure, and the measures.

    By default every y_* column except the CONTROL_MEASURES. A block with a
    missing value is left out whole.
    """
    available = [
        c.removeprefix(lrr.MEASURE_PREFIX)
        for c in units.columns
        if c.startswith(lrr.MEASURE_PREFIX)
    ]
    if measures is None:
        measures = [m for m in available if m not in CONTROL_MEASURES]
    measures = list(measures)
    unknown = set(measures) - set(available)
    if unknown or not measures:
        raise ValueError(f"unknown measures {sorted(unknown)}" if unknown else "no measures")
    columns = [lrr.MEASURE_PREFIX + m for m in measures]
    units = units.with_columns(pl.col(columns).cast(pl.Float64))
    incomplete = units.filter(~pl.all_horizontal(pl.col(columns).is_not_null()))
    units = units.filter(~pl.col("block").is_in(incomplete.get_column("block").implode()))
    if units.select(columns).select(pl.all().is_nan().any()).row(0) != (False,) * len(columns):
        raise ValueError("NaN in the measures")
    check_blocks(units, contrast, "units with the measures")
    return units.select(UNIT_COLUMNS + columns), measures


def unit_data(units: pl.DataFrame, measures, covariates) -> dict:
    columns = [lrr.MEASURE_PREFIX + m for m in measures]
    return {
        "unit_ids": units.get_column("unit").to_numpy(),
        "subs": units.get_column("sub").cast(pl.Utf8).to_numpy(),
        "sites": units.get_column("site").cast(pl.Utf8).to_numpy(),
        "blocks": units.get_column("block").cast(pl.Utf8).to_numpy(),
        "measures": list(measures),
        "y": units.select(columns).to_numpy().astype(np.float64),
        "fd": units.get_column("fd").to_numpy().astype(np.float64),
        "group_fd": units.get_column("group_fd").to_numpy().astype(np.float64),
        "covariates": lrr.covariate_matrix(units, covariates),
        "in_low": units.get_column("in_low").to_numpy(),
        "in_high": units.get_column("in_high").to_numpy(),
    }


def unit_gram(K, keys, units: pl.DataFrame) -> np.ndarray:
    """K (an array, or the path of a .npy file) as a C-ordered float64 array,
    after checking that its rows and columns (`keys`) are the units in their
    order."""
    if list(keys) != units.get_column("key").to_list():
        raise ValueError("the Gram matrix is not of the units, in their order")
    if isinstance(K, (str, Path)):
        K = np.load(K)
    K = np.ascontiguousarray(K, dtype=np.float64)
    if K.shape != (units.height, units.height):
        raise ValueError(f"the Gram matrix is {K.shape}, for {units.height} units")
    return K


def prepare(K, keys, units_src, contrast, covariates, measures=None):
    """Data and design of the units that have the chosen measures."""
    units = read_units(Path(units_src), contrast)
    K = unit_gram(K, keys, units)
    units, measures = select_measures(units, contrast, measures)
    rows = units.get_column("unit").to_numpy()
    if len(rows) < K.shape[0]:
        K = K[np.ix_(rows, rows)]
    data = unit_data(units, measures, covariates)
    X, layout = lrr.make_design(K, data["covariates"], data["fd"])
    return data, X, layout


# --- groups -------------------------------------------------------------------


def site_thirds(
    fd: np.ndarray, subs: np.ndarray, sites: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Bottom and top thirds of fd within each site, ties broken by ID.

    A site of n units contributes n // 3 to each group. Same rule as
    abcc_site_thirds() in R/abcc_models.R.
    """
    in_low = np.zeros(len(fd), dtype=bool)
    in_high = np.zeros(len(fd), dtype=bool)
    for site in np.unique(sites):
        idx = np.flatnonzero(sites == site)
        order = idx[np.lexsort((subs[idx], fd[idx]))]
        n = len(idx) // 3
        in_low[order[:n]] = True
        in_high[order[len(idx) - n :]] = True
    return in_low, in_high


def permute_groups(
    data: dict, scheme: str, rng: np.random.Generator
) -> tuple[np.ndarray, np.ndarray]:
    """The groups after one shuffle under `scheme` (see the module docstring)."""
    if scheme == "site":
        fd = data["group_fd"].copy()
        for site in np.unique(data["sites"]):
            idx = np.flatnonzero(data["sites"] == site)
            fd[idx] = fd[idx][rng.permutation(len(idx))]
        return site_thirds(fd, data["subs"], data["sites"])
    if scheme != "block":
        raise ValueError(f"unknown scheme {scheme}")
    _, block = np.unique(data["blocks"], return_inverse=True)
    swap = (rng.random(block.max() + 1) < 0.5)[block]
    in_low = np.where(swap, data["in_high"], data["in_low"])
    in_high = np.where(swap, data["in_low"], data["in_high"])
    return in_low, in_high


def block_pairs(
    blocks: np.ndarray, in_low: np.ndarray, in_high: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Each block's low unit and high unit, aligned and in the order of the blocks."""
    low = np.flatnonzero(in_low)
    high = np.flatnonzero(in_high)
    low = low[np.argsort(blocks[low], kind="stable")]
    high = high[np.argsort(blocks[high], kind="stable")]
    if not np.array_equal(blocks[low], blocks[high]):
        raise ValueError("blocks do not have one unit in each group")
    return low, high


def match_runs(sites, subs, high, positions, fd, caliper: float):
    """One-to-one matches of runs of low and high children (c3).

    A low child's run and a high child's run can be matched if the children
    are at the same site, the runs are at the same position, and their mean
    FDs differ by at most `caliper`. Each child is matched once, by the pair
    of runs with the smallest FD difference. Within each site, the matching
    has the most pairs and, among those, the smallest total FD difference
    (an assignment whose disallowed pairs cost more than all allowed ones).
    Returns the indices (into the inputs, one per run) of each pair's low run
    and high run.
    """
    from scipy.optimize import linear_sum_assignment

    sites = np.asarray(sites).astype(str)
    subs = np.asarray(subs).astype(str)
    high = np.asarray(high, dtype=bool)
    positions = np.asarray(positions)
    fd = np.asarray(fd, dtype=np.float64)
    low_runs, high_runs = [], []
    for site in np.unique(sites):
        rows = np.flatnonzero(sites == site)
        low_rows, high_rows = rows[~high[rows]], rows[high[rows]]
        low_kids, low_of = np.unique(subs[low_rows], return_inverse=True)
        high_kids, high_of = np.unique(subs[high_rows], return_inverse=True)
        if not len(low_kids) or not len(high_kids):
            continue
        cost = np.full((len(low_kids), len(high_kids)), np.inf)
        best = np.full((len(low_kids), len(high_kids), 2), -1, dtype=np.int64)
        for position in np.intersect1d(positions[low_rows], positions[high_rows]):
            li = np.flatnonzero(positions[low_rows] == position)
            hi = np.flatnonzero(positions[high_rows] == position)
            d = np.abs(fd[low_rows[li], None] - fd[None, high_rows[hi]])
            for a, b in zip(*np.nonzero(d <= caliper)):
                i, j = low_of[li[a]], high_of[hi[b]]
                if d[a, b] < cost[i, j]:
                    cost[i, j] = d[a, b]
                    best[i, j] = (low_rows[li[a]], high_rows[hi[b]])
        allowed = np.isfinite(cost)
        if not allowed.any():
            continue
        big = caliper * (min(cost.shape) + 1) + 1
        r, c = linear_sum_assignment(np.where(allowed, cost, big))
        keep = allowed[r, c]
        low_runs.extend(best[r[keep], c[keep], 0])
        high_runs.extend(best[r[keep], c[keep], 1])
    return np.array(low_runs, dtype=np.int64), np.array(high_runs, dtype=np.int64)


def training_units(
    folds: np.ndarray,
    test_fold: int,
    in_low: np.ndarray,
    in_high: np.ndarray,
    blocks: np.ndarray,
    n_train: int,
    paired: bool,
    rng: np.random.Generator,
) -> dict[str, np.ndarray]:
    """n_train training units of each group, drawn from outside test_fold.

    Paired contrasts draw n_train blocks and take each block's low unit for
    the low group and its high unit for the high group. Otherwise each group
    draws its own units. Too few units outside the test fold is an error, so
    that every fit has the same number of training units.
    """
    outside = folds != test_fold
    if paired:
        low, high = block_pairs(blocks, in_low, in_high)
        candidates = np.flatnonzero(outside[low])
        if len(candidates) < n_train:
            raise ValueError(
                f"fold {test_fold}: {len(candidates)} blocks outside it, "
                f"{n_train} requested"
            )
        pick = rng.choice(candidates, size=n_train, replace=False)
        return {"low": np.sort(low[pick]), "high": np.sort(high[pick])}
    train = {}
    for group, members in (("low", in_low), ("high", in_high)):
        candidates = np.flatnonzero(outside & members)
        if len(candidates) < n_train:
            raise ValueError(
                f"fold {test_fold}: {len(candidates)} {group} units outside it, "
                f"{n_train} requested"
            )
        train[group] = np.sort(rng.choice(candidates, size=n_train, replace=False))
    return train


def max_n_train(
    units_src, contrast: str, splits: int, n_outer: int = N_OUTER, measures=None
) -> int:
    """The largest training set that every fold of splits 0 to splits - 1
    allows (training_units()), for the observed groups of the units that
    have the chosen measures.

    Permuted groups allow the same: site thirds keep each site's group sizes,
    and swaps within blocks keep the blocks.
    """
    units = read_units(Path(units_src), contrast)
    units, measures = select_measures(units, contrast, measures)
    data = unit_data(units, measures, lrr.DEFAULT_COVARIATES)
    paired = CONTRASTS[contrast] == "block"
    smallest = None
    for it in range(splits):
        folds = lrr.family_folds(data["sites"], n_outer, seed=it)
        for k in range(n_outer):
            outside = folds != k
            if paired:
                low, _ = block_pairs(data["blocks"], data["in_low"], data["in_high"])
                n = int(outside[low].sum())
            else:
                n = int(
                    min(
                        (outside & data["in_low"]).sum(),
                        (outside & data["in_high"]).sum(),
                    )
                )
            smallest = n if smallest is None else min(smallest, n)
    return smallest


# --- fits ---------------------------------------------------------------------


def fit_split(
    X: np.ndarray,
    layout: lrr.Layout,
    data: dict,
    in_low: np.ndarray,
    in_high: np.ndarray,
    *,
    it: int,
    n_train: int,
    n_outer: int,
    n_inner: int,
    paired: bool,
    fd_features: bool,
    fd_baseline: bool = False,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Scores and test-set predictions of both groups' models for one split.

    `X` is the design of all units (lrr.make_design()). Sites are dealt into
    n_outer folds (lrr.family_folds(), seeded by `it`) and, for each test
    fold, each group's model is fit to n_train of its units outside the fold
    (training_units(), seeded by (it, n_train, fold)) and predicts the test
    fold's units of both groups. The inner folds are groups of the training
    units' sites. Without `fd_baseline`, the FD baseline's columns are null.
    Predictions identify units by their number in the units table.
    """
    y, sites = data["y"], data["sites"]
    if len(np.unique(sites)) < n_outer:
        raise ValueError(f"{len(np.unique(sites))} sites for {n_outer} outer folds")
    model = lrr.FracSelectCV(
        lrr.make_model(layout, fd_features),
        cv=lrr.BalancedGroupKFold(n_inner, random_state=1),
    )
    baseline = lrr.make_fd_baseline(layout)
    folds = lrr.family_folds(sites, n_outer, seed=it)
    members = {"low": in_low, "high": in_high}
    measures = data["measures"]
    scores, predictions = [], []
    for k in range(n_outer):
        rng = np.random.default_rng([it, n_train, k])
        train = training_units(
            folds, k, in_low, in_high, data["blocks"], n_train, paired, rng
        )
        test = {h: np.flatnonzero((folds == k) & members[h]) for h in GROUPS}
        for g in GROUPS:
            rows = train[g]
            # An inner fold without a site would score as 0 / 0
            if len(np.unique(sites[rows])) < n_inner:
                raise ValueError(
                    f"fold {k}: {len(np.unique(sites[rows]))} training sites for "
                    f"{n_inner} inner folds"
                )
            fitted = clone(model).fit(X[rows], y[rows], groups=sites[rows])
            fd_model = clone(baseline).fit(X[rows], y[rows]) if fd_baseline else None
            for h in GROUPS:
                t = test[h]
                y_test = fitted.transform_target(X[t], y[t])
                y_pred = fitted.predict(X[t])
                if fd_baseline:
                    y_pred_fd = fd_model.predict(X[t])
                else:
                    y_pred_fd = np.full_like(y_pred, np.nan)
                scores.append(
                    pl.DataFrame(
                        {
                            "measure": measures,
                            "split": it,
                            "fold": k,
                            "train": g,
                            "test": h,
                            "r": lrr.colwise_corr(y_test, y_pred),
                            "predictive_cod": lrr.predictive_cod(
                                y_test, y_pred, fitted.train_mean_
                            ),
                            "frac": fitted.frac_,
                            "alpha": fitted.alpha_,
                            "n_train": len(rows),
                            "n_test": len(t),
                            "rank": fitted.rank_,
                            "r_fd": lrr.colwise_corr(y_test, y_pred_fd),
                        }
                    )
                )
                predictions.append(
                    pl.DataFrame(
                        {
                            "measure": np.repeat(measures, len(t)),
                            "split": it,
                            "fold": k,
                            "train": g,
                            "test": h,
                            "unit": np.tile(data["unit_ids"][t], len(measures)),
                            "y_true": y_test.T.ravel(),
                            "y_pred": y_pred.T.ravel(),
                            "y_pred_fd": y_pred_fd.T.ravel(),
                        }
                    )
                )
    scores, predictions = pl.concat(scores), pl.concat(predictions)
    if not fd_baseline:
        scores = scores.with_columns(pl.col("r_fd").fill_nan(None))
        predictions = predictions.with_columns(pl.col("y_pred_fd").fill_nan(None))
    return scores, predictions


def pooled_accuracy(predictions: pl.DataFrame) -> pl.DataFrame:
    """Accuracy over a split's test folds, per phenotype and cell, with the
    SDs of the residualized phenotypes and of the predictions."""
    return predictions.group_by("measure", "split", "train", "test").agg(
        r_pool=pl.corr("y_true", "y_pred"),
        sd_true=pl.col("y_true").std(),
        sd_pred=pl.col("y_pred").std(),
        n=pl.len(),
    )


def settings_columns(contrast, n_train, n_outer, n_inner, covariates, feature_covariates):
    return {
        "contrast": pl.lit(contrast),
        "n_train_requested": pl.lit(int(n_train), dtype=pl.Int64),
        "n_outer": pl.lit(int(n_outer), dtype=pl.Int64),
        "n_inner": pl.lit(int(n_inner), dtype=pl.Int64),
        "covariates": pl.lit(lrr.covariate_label(covariates)),
        "feature_covariates": pl.lit(lrr.covariate_label(feature_covariates)),
        "fracs": pl.lit(lrr.FRACS_LABEL),
        "adjust_within": pl.lit(lrr.ADJUST_WITHIN),
    }


def fit_contrast(
    K,
    keys,
    units_src,
    contrast: str,
    iters,
    n_train: int,
    scores_dst,
    pooled_dst,
    predictions_dst=None,
    n_outer: int = N_OUTER,
    n_inner: int = N_INNER,
    covariates=lrr.DEFAULT_COVARIATES,
    feature_covariates=(),
    measures=None,
) -> None:
    """Fit both groups' models of one contrast for the outer splits in `iters`.

    `K` is the Gram matrix of the units' connectivity (an array, or the path
    of a .npy file), with rows and columns in the order of `keys`, the units'
    keys. Writes the scores to
    `scores_dst`, the accuracy over each split's test folds to `pooled_dst`
    and, if given, the test-set predictions to `predictions_dst`: one parquet
    file each, with the settings.
    """
    data, X, layout = prepare(K, keys, units_src, contrast, covariates, measures)
    labels = settings_columns(
        contrast, n_train, n_outer, n_inner, covariates, feature_covariates
    )
    all_scores, all_pooled, all_predictions = [], [], []
    for it in iters:
        start = time.perf_counter()
        scores, predictions = fit_split(
            X,
            layout,
            data,
            data["in_low"],
            data["in_high"],
            it=int(it),
            n_train=int(n_train),
            n_outer=int(n_outer),
            n_inner=int(n_inner),
            paired=CONTRASTS[contrast] == "block",
            fd_features="fd" in feature_covariates,
            fd_baseline="fd" not in covariates,
        )
        all_scores.append(scores.with_columns(**labels))
        all_pooled.append(pooled_accuracy(predictions).with_columns(**labels))
        if predictions_dst is not None:
            all_predictions.append(predictions.with_columns(**labels))
        summary = (
            scores.group_by("train", "test")
            .agg(
                pl.col("r").arctanh().mean().alias("mean_z"),
                pl.col("frac").is_in([lrr.FRACS[0], lrr.FRACS[-1]]).mean().alias("frac_at_edge"),
                (pl.col("n_train") - pl.col("rank")).max().alias("max_dropped"),
            )
            .sort("train", "test")
        )
        logging.info(
            f"{contrast} split {it}: {X.shape[0]} units "
            f"({time.perf_counter() - start:.0f} s)\n{summary}"
        )
    lrr.write_atomic(pl.concat(all_scores), Path(scores_dst))
    lrr.write_atomic(pl.concat(all_pooled), Path(pooled_dst))
    if predictions_dst is not None:
        lrr.write_atomic(pl.concat(all_predictions), Path(predictions_dst))


# --- permutations -------------------------------------------------------------


def residual_sd(y: np.ndarray, covariates: np.ndarray) -> np.ndarray:
    beta, *_ = np.linalg.lstsq(covariates, y, rcond=None)
    return (y - covariates @ beta).std(axis=0, ddof=1)


def run_permutation(
    perm: int,
    X: np.ndarray,
    layout: lrr.Layout,
    data: dict,
    *,
    contrast: str,
    seed: int,
    splits: int,
    n_train: int,
    n_outer: int,
    n_inner: int,
    covariates,
    feature_covariates,
) -> pl.DataFrame:
    """Each cell's accuracy per phenotype on Fisher's z scale, averaged over
    splits: z_fold within test folds (as the scores), z_pool over a split's
    test folds. u is the ratio of the phenotype's residualized SDs (high /
    low)."""
    scheme = CONTRASTS[contrast]
    if perm == 0:
        in_low, in_high = data["in_low"], data["in_high"]
        if scheme == "site":
            low, high = site_thirds(data["group_fd"], data["subs"], data["sites"])
            if not (np.array_equal(low, in_low) and np.array_equal(high, in_high)):
                raise AssertionError("the observed groups differ from in_low and in_high")
    else:
        rng = np.random.default_rng([seed, perm])
        in_low, in_high = permute_groups(data, scheme, rng)
    keys = ["measure", "train", "test"]
    per_split = []
    for it in range(splits):
        scores, predictions = fit_split(
            X,
            layout,
            data,
            in_low,
            in_high,
            it=it,
            n_train=n_train,
            n_outer=n_outer,
            n_inner=n_inner,
            paired=scheme == "block",
            fd_features="fd" in feature_covariates,
        )
        fold = scores.group_by(keys).agg(z_fold=pl.col("r").arctanh().mean())
        pool = pooled_accuracy(predictions).select(*keys, z_pool=pl.col("r_pool").arctanh())
        per_split.append(fold.join(pool, on=keys))
    acc = (
        pl.concat(per_split)
        .group_by(keys)
        .agg(pl.col("z_fold", "z_pool").mean())
        .with_columns(cell=pl.concat_str("train", "test", separator="_"))
        .pivot(on="cell", index="measure", values=["z_fold", "z_pool"])
    )
    u = residual_sd(data["y"][in_high], data["covariates"][in_high]) / residual_sd(
        data["y"][in_low], data["covariates"][in_low]
    )
    wide = acc.join(pl.DataFrame({"measure": data["measures"], "u": u}), on="measure")
    labels = settings_columns(
        contrast, n_train, n_outer, n_inner, covariates, feature_covariates
    )
    columns = [f"z_{v}_{g}_{h}" for v in VERSIONS for g, h in CELLS]
    return (
        wide.with_columns(
            perm=pl.lit(perm, dtype=pl.Int64),
            scheme=pl.lit(scheme),
            seed=pl.lit(seed, dtype=pl.Int64),
            n_splits=pl.lit(splits, dtype=pl.Int64),
            **labels,
        )
        .select("perm", "measure", *columns, "u", "scheme", "seed", "n_splits", *labels)
        .sort("measure")
    )


def run_perms(
    perms,
    K,
    keys,
    units_src,
    contrast: str,
    dst,
    n_train: int,
    seed: int = 2026,
    splits: int = 5,
    n_outer: int = N_OUTER,
    n_inner: int = N_INNER,
    covariates=lrr.DEFAULT_COVARIATES,
    feature_covariates=(),
) -> None:
    """Run the permutations in `perms` of one contrast and write them to
    `dst`, one parquet file.

    Permutation 0 is the observed grouping and the others are shuffles. Each
    refits both groups' models for outer splits 0 to splits - 1.
    """
    data, X, layout = prepare(K, keys, units_src, contrast, covariates)
    settings = {
        "contrast": contrast,
        "seed": int(seed),
        "splits": int(splits),
        "n_train": int(n_train),
        "n_outer": int(n_outer),
        "n_inner": int(n_inner),
        "covariates": covariates,
        "feature_covariates": feature_covariates,
    }
    frames = []
    for perm in perms:
        start = time.perf_counter()
        frame = run_permutation(int(perm), X, layout, data, **settings)
        frames.append(frame)
        gap = frame.get_column("z_fold_high_high") - frame.get_column("z_fold_low_low")
        logging.info(
            f"{contrast} perm {perm}: mean z gap (high - low) {gap.mean():.4f}, "
            f"{(gap > 0).sum()} of {len(gap)} phenotypes favor high "
            f"({time.perf_counter() - start:.0f} s)"
        )
    lrr.write_atomic(pl.concat(frames), Path(dst))


# --- checks -------------------------------------------------------------------


def simulate(seed: int = 0, n_blocks: int = 240, n_sites: int = 8, p: int = 3000, b: int = 4):
    """Simulated units for check(): features X (units x edges) and the units
    table of a paired contrast (c2-like: two units per block) and of an
    unpaired one (c1-like: one unit per block, thirds within site). The
    control measure is missing for a tenth of the blocks."""
    rng = np.random.default_rng(seed)
    sites = rng.integers(0, n_sites, n_blocks).astype(str)
    trait = rng.standard_normal(n_blocks)
    age = rng.uniform(9, 11, n_blocks)
    sex = rng.choice(["F", "M"], n_blocks)
    y_block = rng.standard_normal((n_blocks, b)) + np.outer(trait, rng.standard_normal(b))
    fd_task = 0.2 + 0.05 * trait + 0.02 * rng.standard_normal(n_blocks)
    fd_task[rng.random(n_blocks) < 0.1] = np.nan
    W = 0.01 * rng.standard_normal((b, p))
    base = 0.25 + 0.1 * rng.standard_normal((n_blocks, 1)) @ rng.standard_normal((1, p))
    base += y_block @ W
    fd_pattern = 0.3 * rng.standard_normal(p)

    def features(fd, rows):
        X = base[rows] + 0.1 * rng.standard_normal((len(rows), p))
        return X + np.outer(fd, fd_pattern)

    def frame(unit, sub, block, fd, group_fd, in_low, in_high, rows):
        out = {
            "unit": unit,
            "key": [f"{s}:{u}" for s, u in zip(sub, unit)],
            "sub": sub,
            "site": sites[rows],
            "block": block,
            "fd": fd,
            "group_fd": group_fd,
            "in_low": in_low,
            "in_high": in_high,
            "age": age[rows],
            "sex": sex[rows],
        }
        for j in range(b):
            out[f"{lrr.MEASURE_PREFIX}m{j}"] = y_block[rows, j]
        out[f"{lrr.MEASURE_PREFIX}fd_task"] = fd_task[rows]
        return pl.DataFrame(out).with_columns(pl.col(f"{lrr.MEASURE_PREFIX}fd_task").fill_nan(None))

    subs = np.array([f"S{i:05d}" for i in range(n_blocks)])
    # Paired: each block's clean (low) and noisy (high) unit
    fd_clean = 0.12 + 0.04 * rng.random(n_blocks) + 0.02 * trait.clip(0)
    fd_noisy = fd_clean + 0.05 + 0.05 * rng.random(n_blocks)
    rows = np.repeat(np.arange(n_blocks), 2)
    fd = np.column_stack([fd_clean, fd_noisy]).ravel()
    X_paired = features(fd, rows)
    paired = frame(
        np.arange(2 * n_blocks),
        subs[rows],
        subs[rows],
        fd,
        fd,
        np.tile([True, False], n_blocks),
        np.tile([False, True], n_blocks),
        rows,
    )
    # Unpaired: one unit per block, thirds of FD within site
    fd1 = 0.1 + 0.1 * rng.random(n_blocks) + 0.03 * trait
    X_unpaired = features(fd1, np.arange(n_blocks))
    in_low, in_high = site_thirds(fd1, subs, sites)
    unpaired = frame(
        np.arange(n_blocks), subs, subs, fd1, fd1, in_low, in_high, np.arange(n_blocks)
    )
    return X_paired, paired, X_unpaired, unpaired


def check(seed: int = 0) -> None:
    """Check the contrast fits on simulated data.

    1. Predictions of the union design, for the test units of both groups,
       against fracridge fit to explicit features and phenotypes adjusted on
       the training units, with and without FD's slope removed from the
       features, at every fraction.
    2. The union design gives the same predictions as a design of the
       training group alone (lrr's per-group Gram matrices) for its own test
       units.
    3. Predictions do not change when the connectivity and phenotypes of all
       units outside the training set are NaN, including the training
       children's units in the other group.
    4. Training and test sets: n_train units per group, none from the test
       fold's sites; in paired contrasts, the same blocks in both groups.
    5. Permutations: site thirds keep each site's group sizes; block swaps
       keep one unit of each block in each group; a permutation depends only
       on (seed, perm).
    6. Measures: the control is left out by default; asking for it drops the
       blocks that lack it, and the Gram matrix's rows and columns with them.
    7. Matching: every pair is at one site and run position, within the
       caliper, with each child once, and there are as many pairs as a
       maximum bipartite matching of the allowed pairs of children.
    """
    from fracridge import fracridge
    from scipy.sparse import csr_array
    from scipy.sparse.csgraph import maximum_bipartite_matching

    def report(label, error, tolerance):
        print(f"{label}: {error:.2e}")
        if not error <= tolerance:
            raise AssertionError(f"{label} is above {tolerance:g}")

    X_paired, paired, X_unpaired, unpaired = simulate(seed)

    for label, Xf, units, contrast, n_train in (
        ("paired", X_paired, paired, "c2", 60),
        ("unpaired", X_unpaired, unpaired, "c1", 40),
    ):
        is_paired = CONTRASTS[contrast] == "block"
        units, measures = select_measures(units, contrast)
        if any(m in CONTROL_MEASURES for m in measures):
            raise AssertionError("the control is fit by default")
        K = Xf @ Xf.T
        for covariates, fd_features in (
            (lrr.DEFAULT_COVARIATES, False),
            (lrr.COVARIATES, False),
            (lrr.DEFAULT_COVARIATES, True),
        ):
            setting = f"{label}, {lrr.covariate_label(covariates)}, fd features {fd_features}"
            data = unit_data(units, measures, covariates)
            X, layout = lrr.make_design(K, data["covariates"], data["fd"])
            folds = lrr.family_folds(data["sites"], N_OUTER, seed=3)
            rng = np.random.default_rng([3, n_train, 0])
            train = training_units(
                folds, 0, data["in_low"], data["in_high"], data["blocks"], n_train, is_paired, rng
            )
            test = np.flatnonzero((folds == 0) & (data["in_low"] | data["in_high"]))
            worst = {"fracridge": 0.0, "residualized": 0.0, "own design": 0.0}
            for g in GROUPS:
                rows = train[g]
                # 1. Against fracridge on explicit features, all fractions
                model = lrr.make_model(layout, fd_features).fit(X[rows], data["y"][rows])
                pred = model.predict(X[test])
                y_train, y_test = lrr.residualize(data["y"], data["covariates"], rows, test)
                X_train, X_test = Xf[rows], Xf[test]
                if fd_features:
                    v = data["fd"][rows] - data["fd"][rows].mean()
                    slope = v @ X_train / (v @ v)
                    X_test = X_test - np.outer(data["fd"][test] - data["fd"][rows].mean(), slope)
                    X_train = X_train - np.outer(v, slope)
                coef, _ = fracridge(X_train, y_train, fracs=lrr.FRACS, jit=False)
                pred_ref = np.einsum("np,pfb->nfb", X_test, coef)
                worst["fracridge"] = max(
                    worst["fracridge"], np.abs(pred - pred_ref).max() / np.abs(pred_ref).max()
                )
                worst["residualized"] = max(
                    worst["residualized"],
                    np.abs(model.transform_target(X[test], data["y"][test]) - y_test).max(),
                )
                # 2. Against the design of the training group alone
                own = np.flatnonzero(data["in_low"] if g == "low" else data["in_high"])
                Xg, layout_g = lrr.make_design(
                    K[np.ix_(own, own)], data["covariates"][own], data["fd"][own]
                )
                pos = {u: i for i, u in enumerate(own)}
                rows_g = np.array([pos[u] for u in rows])
                own_test = np.intersect1d(test, own)
                test_g = np.array([pos[u] for u in own_test])
                model_g = lrr.make_model(layout_g, fd_features).fit(Xg[rows_g], data["y"][own][rows_g])
                worst["own design"] = max(
                    worst["own design"],
                    np.abs(model.predict(X[own_test]) - model_g.predict(Xg[test_g])).max(),
                )
            report(f"{setting}: max relative difference from fracridge", worst["fracridge"], 1e-8)
            report(f"{setting}: max difference in residualized test phenotypes", worst["residualized"], 1e-10)
            report(f"{setting}: max difference from the group's own design", worst["own design"], 1e-10)

        # 3. No use of units outside the training set
        data = unit_data(units, measures, lrr.DEFAULT_COVARIATES)
        X, layout = lrr.make_design(K, data["covariates"], data["fd"])
        folds = lrr.family_folds(data["sites"], N_OUTER, seed=1)
        rng = np.random.default_rng([1, n_train, 2])
        train = training_units(
            folds, 2, data["in_low"], data["in_high"], data["blocks"], n_train, is_paired, rng
        )
        test = np.flatnonzero(folds == 2)
        selector = lrr.FracSelectCV(
            lrr.make_model(layout, True), lrr.BalancedGroupKFold(N_INNER, random_state=1)
        )
        for g in GROUPS:
            rows = train[g]
            outside = np.setdiff1d(np.arange(len(units)), rows)
            Xp, yp = X.copy(), data["y"].copy()
            Xp[:, layout.gram + outside] = np.nan
            yp[outside] = np.nan
            clean = clone(selector).fit(X[rows], data["y"][rows], groups=data["sites"][rows])
            poisoned = clone(selector).fit(Xp[rows], yp[rows], groups=data["sites"][rows])
            same = np.array_equal(clean.predict(X[test]), poisoned.predict(Xp[test]))
            print(f"{label}, {g} model: predictions unchanged by NaN outside training: {same}")
            if not same:
                raise AssertionError("a model reads data outside its training set")

        # 4. Training and test sets
        for it in range(3):
            folds = lrr.family_folds(data["sites"], N_OUTER, seed=it)
            for k in range(N_OUTER):
                rng = np.random.default_rng([it, n_train, k])
                train = training_units(
                    folds, k, data["in_low"], data["in_high"], data["blocks"], n_train, is_paired, rng
                )
                test_sites = set(data["sites"][folds == k])
                for g, member in (("low", data["in_low"]), ("high", data["in_high"])):
                    rows = train[g]
                    if len(rows) != n_train or len(set(rows)) != n_train:
                        raise AssertionError(f"{label}: {len(rows)} training units")
                    if not member[rows].all():
                        raise AssertionError(f"{label}: training units outside the group")
                    if test_sites & set(data["sites"][rows]):
                        raise AssertionError(f"{label}: a test site is in the training set")
                if is_paired and not np.array_equal(
                    np.sort(data["blocks"][train["low"]]), np.sort(data["blocks"][train["high"]])
                ):
                    raise AssertionError(f"{label}: the groups' training blocks differ")
        print(f"{label}: training and test sets OK")

    # 5. Permutations
    data = unit_data(*select_measures(unpaired, "c1"), lrr.DEFAULT_COVARIATES)
    for perm in range(1, 6):
        low, high = permute_groups(data, "site", np.random.default_rng([2026, perm]))
        again = permute_groups(data, "site", np.random.default_rng([2026, perm]))
        if not (np.array_equal(low, again[0]) and np.array_equal(high, again[1])):
            raise AssertionError("site permutations are not reproducible")
        for site in np.unique(data["sites"]):
            s = data["sites"] == site
            if low[s].sum() != data["in_low"][s].sum() or high[s].sum() != data["in_high"][s].sum():
                raise AssertionError("site permutations change a site's group sizes")
        if (low & high).any():
            raise AssertionError("a unit is in both permuted groups")
    data = unit_data(*select_measures(paired, "c2"), lrr.DEFAULT_COVARIATES)
    swapped = 0
    for perm in range(1, 6):
        low, high = permute_groups(data, "block", np.random.default_rng([2026, perm]))
        block_pairs(data["blocks"], low, high)  # raises unless one unit per group
        swapped += int((low != data["in_low"]).sum())
    if swapped == 0:
        raise AssertionError("block permutations swap nothing")
    print("permutations OK")

    # 6. Measures
    import tempfile

    K = X_paired @ X_paired.T
    keys = paired.get_column("key").to_list()
    lacking = set(
        paired.filter(pl.col(f"{lrr.MEASURE_PREFIX}fd_task").is_null()).get_column("block")
    )
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "units.parquet"
        paired.write_parquet(src)
        data_c, X_c, layout_c = prepare(K, keys, src, "c2", lrr.DEFAULT_COVARIATES, ["fd_task"])
    kept = data_c["unit_ids"]
    if (
        data_c["measures"] != ["fd_task"]
        or set(data_c["blocks"]) & lacking
        or len(kept) != paired.height - 2 * len(lacking)
    ):
        raise AssertionError("blocks without the control are not left out")
    if not np.array_equal(X_c[:, layout_c.gram :], K[np.ix_(kept, kept)]):
        raise AssertionError("the Gram matrix is not subset with the units")
    print("measures OK")

    # 7. Matching
    rng = np.random.default_rng(seed)
    n_runs = 600
    m_subs = rng.integers(0, 150, n_runs).astype(str)
    m_sites = (m_subs.astype(int) % 3).astype(str)
    m_high = m_subs.astype(int) % 2 == 1
    m_pos = rng.integers(1, 5, n_runs)
    m_fd = 0.15 + 0.05 * rng.random(n_runs) + 0.02 * m_high
    caliper = 0.005
    low_idx, high_idx = match_runs(m_sites, m_subs, m_high, m_pos, m_fd, caliper)
    if not (
        (m_sites[low_idx] == m_sites[high_idx]).all()
        and (m_pos[low_idx] == m_pos[high_idx]).all()
        and (np.abs(m_fd[low_idx] - m_fd[high_idx]) <= caliper).all()
        and not m_high[low_idx].any()
        and m_high[high_idx].all()
        and len(set(m_subs[low_idx])) == len(low_idx)
        and len(set(m_subs[high_idx])) == len(high_idx)
    ):
        raise AssertionError("a matched pair breaks the matching rules")
    most = 0
    for site in np.unique(m_sites):
        rows = np.flatnonzero(m_sites == site)
        lows = np.unique(m_subs[rows][~m_high[rows]])
        highs = np.unique(m_subs[rows][m_high[rows]])
        allowed = np.zeros((len(lows), len(highs)), dtype=np.int8)
        for i, a in enumerate(lows):
            for j, b in enumerate(highs):
                ra = rows[m_subs[rows] == a]
                rb = rows[m_subs[rows] == b]
                ok = (m_pos[ra, None] == m_pos[None, rb]) & (
                    np.abs(m_fd[ra, None] - m_fd[None, rb]) <= caliper
                )
                allowed[i, j] = ok.any()
        most += int((maximum_bipartite_matching(csr_array(allowed), perm_type="column") >= 0).sum())
    print(f"matching: {len(low_idx)} pairs, maximum {most}")
    if len(low_idx) != most:
        raise AssertionError("the matching does not have the most pairs")
    print("OK")
