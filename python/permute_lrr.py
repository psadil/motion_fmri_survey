"""Permutation test of the difference in accuracy between the motion groups.

Tests whether the high-motion group's models predict phenotypes more
accurately than the low-motion group's (fig-performance). The null hypothesis
is that accuracy does not depend on how participants are grouped by motion.
Each permutation shuffles mean framewise displacement (FD) across the
participants of the model pool (target `model_pool_table` in _targets.R). It
then re-forms the two overlapping groups of 700 by the rule in
flag_motion_groups() in R/cost.R (rank by FD, ties broken by participant ID). Finally it refits both groups' models with
fit_split() from python/lrr.py, unchanged, at one training-set size and scan
length (600 participants and 58 min by default). Permutation 0 is the
observed grouping.

Why refit the models. The 18 phenotypes share participants, connectivity, and
cross-validation folds, and the groups share most of their participants
(542 of 858 in the pool). So the
phenotypes' differences in accuracy are correlated, and they are not
independent of the split into folds. A sign (binomial) test or a t-test
across phenotypes treats them as independent and does not control the
false-positive rate. Zeng et al. (2026, bioRxiv,
doi:10.64898/2026.05.17.724301) describe the same problem for tests across
cross-validation folds and repetitions. Refitting in every permutation puts
these dependencies into the null distribution, along with the variability
from which participants fall in each group.

Exchangeability (`scheme`). HCPYA participants are related, and FD is
correlated within families, most strongly between monozygotic twins. The
default permutations therefore keep families intact, in a two-level
simplification of the multi-level block permutation of Winkler et al. (2015,
NeuroImage, 123, 253-268):
- twin (default): each participant is MZ or DZ (a twin whose co-twin is in
  the pool) or S (anyone else). The `sibtype` column, added by
  make_model_pool_table() in R/cost.R, holds this type. Families with the same
  makeup (e.g., MZ-MZ-S) swap their FD values as blocks. Within a family,
  values move only between members of the same type.
- family: families of the same size swap FD values as blocks, then values
  are shuffled within each family.
- free: FD is shuffled across all participants, ignoring families (for
  comparison).

Outputs. run_task() writes one parquet file for its permutations, with one
row per permutation and phenotype. Each column holds the accuracy of each
group's models on Fisher's z scale, averaged over splits:
- z_fold_{low,high}: correlations within each test fold, averaged over folds,
  as get_performance() in R/cost.R does (fig-performance).
- z_pool_{low,high}: correlations of the predictions pooled over a split's
  test folds, as rescore_predictions() does (the phenotype-spread analysis).
- z_shared_* and z_exclusive_*: the same, for participants in both groups
  and for participants in only one group.
- u: the ratio of the phenotype's SDs (high / low) after the covariates (age
  and sex by default) are regressed out within each group, as
  summarise_phenotype_spread() does. It is used for the spread correction.
The test statistic, such as the mean over phenotypes of z_fold_high -
z_fold_low, is computed in R. Its p-value is
(1 + #{|T_perm| >= |T_observed|}) / (1 + number of permutations).
The observed value comes from permutation 0, which uses the same number of
splits as the other permutations. It therefore differs slightly from the
manuscript's 50-split estimate.

Motion adjustments (`covariates`, `feature_covariates`). These are the
options of fit_split() in python/lrr.py: FD regressed from the phenotypes, or
FD's slope removed from the connectivity features. The models always see each
participant's own FD, so only the grouping moves, and the null distribution
is that of the adjusted models. u is computed with the same covariates as the
models. Each output records the settings, including the grid of fractions and
where the adjustments are estimated (columns fracs and adjust_within; see
python/lrr.py), which read_permutations() in R/cost.R checks.

Computation. The targets pipeline computes the Gram matrix of the pool's
connectivity at the chosen length once (target `gram_main` in _targets.R) and
passes it to every task. Task i of n runs permutations i, i + n, i + 2n, ....
Permutation p draws from a generator seeded with (seed, p), so its result
does not depend on which task runs it.
"""

import logging
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lrr

SCHEMES = ["twin", "family", "free"]
SIBTYPES = {"MZ", "DZ", "S"}
VERSIONS = ["fold", "pool", "shared", "exclusive"]
N_OUTER = 10  # outer and inner folds, as in the main analysis (python/lrr.py)
N_INNER = 10


def permute_fd(
    fd: np.ndarray,
    families: np.ndarray,
    sibtypes: np.ndarray,
    scheme: str,
    rng: np.random.Generator,
) -> np.ndarray:
    """FD shuffled under one exchangeability scheme (see the module docstring)."""
    if scheme == "free":
        return fd[rng.permutation(len(fd))]
    if scheme == "family":
        sibtypes = np.full(len(fd), "S")
    _, family = np.unique(families, return_inverse=True)
    members = [np.flatnonzero(family == f) for f in range(family.max() + 1)]
    # Members sorted by type, so that families with the same signature line up
    members = [m[np.argsort(sibtypes[m], kind="stable")] for m in members]
    signature = np.array(["-".join(sibtypes[m]) for m in members])
    out = np.empty_like(fd)
    for sig in np.unique(signature):
        ids = np.flatnonzero(signature == sig)
        donors = ids[rng.permutation(len(ids))]
        for target, donor in zip(ids, donors, strict=True):
            values = fd[members[donor]]
            types = sibtypes[members[target]]
            for t in np.unique(types):
                j = np.flatnonzero(types == t)
                values[j] = values[j][rng.permutation(len(j))]
            out[members[target]] = values
    return out


def motion_groups(
    fd: np.ndarray, subs: np.ndarray, ntot: int
) -> tuple[np.ndarray, np.ndarray]:
    """Same rule as flag_motion_groups() in R/cost.R: rank by FD, ties by ID."""
    order = np.lexsort((subs, fd))
    rank = np.empty(len(fd), dtype=np.int64)
    rank[order] = np.arange(1, len(fd) + 1)
    return rank <= ntot, rank > len(fd) - ntot


def residual_sd(y: np.ndarray, covariates: np.ndarray) -> np.ndarray:
    beta, *_ = np.linalg.lstsq(covariates, y, rcond=None)
    return (y - covariates @ beta).std(axis=0, ddof=1)


def load_data(pool_src: Path, scheme: str, covariates) -> dict:
    pool = lrr.load_pool(pool_src)
    if scheme == "twin":
        if "sibtype" not in pool.columns:
            raise ValueError(
                f"{pool_src} lacks the sibtype column that scheme twin needs "
                "(make_model_pool_table() in R/cost.R adds it)"
            )
        unknown = set(pool.get_column("sibtype").unique()) - SIBTYPES
        if unknown:
            raise ValueError(f"{pool_src} has unknown sibtypes {sorted(unknown)}")
        sibtypes = pool.get_column("sibtype").to_numpy().astype(str)
    else:
        sibtypes = np.full(pool.height, "S")
    in_low = pool.get_column("in_low").to_numpy()
    in_high = pool.get_column("in_high").to_numpy()
    if in_low.sum() != in_high.sum():
        raise ValueError(f"{pool_src}: the motion groups differ in size")
    measure_cols = [c for c in pool.columns if c.startswith(lrr.MEASURE_PREFIX)]
    return {
        "subs": pool.get_column("sub").to_numpy(),
        "measures": [c.removeprefix(lrr.MEASURE_PREFIX) for c in measure_cols],
        "y": pool.select(measure_cols).to_numpy().astype(np.float64),
        "fd": pool.get_column("fd").to_numpy().astype(np.float64),
        "covariates": lrr.covariate_matrix(pool, covariates),
        "families": pool.get_column("family").cast(pl.Utf8).to_numpy(),
        "sibtypes": sibtypes,
        "in_low": in_low,
        "in_high": in_high,
        "ntot": int(in_low.sum()),
    }


def group_accuracy(
    K: np.ndarray,
    data: dict,
    rows: np.ndarray,
    shared: pl.Series,
    splits: int,
    nsub: int,
    fd_features: bool = False,
) -> pl.DataFrame:
    """Accuracy of one group's models per phenotype (Fisher z, mean over splits)."""

    def z(mask: pl.Expr | None = None) -> pl.Expr:
        y_true, y_pred = pl.col("y_true"), pl.col("y_pred")
        if mask is not None:
            y_true, y_pred = y_true.filter(mask), y_pred.filter(mask)
        return pl.corr(y_true, y_pred).arctanh()

    in_shared = pl.col("sub").is_in(shared.implode())
    per_split = []
    for it in range(splits):
        scores, predictions = lrr.fit_split(
            K=K[np.ix_(rows, rows)],
            y=data["y"][rows],
            covariates=data["covariates"][rows],
            fd=data["fd"][rows],
            families=data["families"][rows],
            subs=data["subs"][rows],
            measures=data["measures"],
            it=it,
            nsubs=[nsub],
            n_outer=N_OUTER,
            n_inner=N_INNER,
            fd_baseline=False,  # not used here
            fd_features=fd_features,
        )
        folds = scores.group_by("measure").agg(z_fold=pl.col("r").arctanh().mean())
        pooled = predictions.group_by("measure").agg(
            z_pool=z(), z_shared=z(in_shared), z_exclusive=z(~in_shared)
        )
        per_split.append(folds.join(pooled, on="measure"))
    return pl.concat(per_split).group_by("measure").agg(pl.all().mean())


def run_permutation(
    perm: int,
    data: dict,
    K: np.ndarray,
    *,
    scheme: str,
    seed: int,
    splits: int,
    nsub: int,
    length: int,
    covariates,
    feature_covariates,
) -> pl.DataFrame:
    if perm == 0:
        fd = data["fd"]
    else:
        rng = np.random.default_rng([seed, perm])
        fd = permute_fd(data["fd"], data["families"], data["sibtypes"], scheme, rng)
    in_low, in_high = motion_groups(fd, data["subs"], data["ntot"])
    if perm == 0 and not (
        np.array_equal(in_low, data["in_low"])
        and np.array_equal(in_high, data["in_high"])
    ):
        raise AssertionError("the observed groups differ from in_low and in_high")
    # The model pipeline sees each participant's own FD; only the grouping moves
    shared = pl.Series("sub", data["subs"][in_low & in_high])
    frame = None
    for group, rows in (("low", in_low), ("high", in_high)):
        acc = group_accuracy(
            K,
            data,
            np.flatnonzero(rows),
            shared,
            splits,
            nsub,
            fd_features="fd" in feature_covariates,
        )
        acc = acc.rename({c: f"{c}_{group}" for c in acc.columns if c != "measure"})
        frame = acc if frame is None else frame.join(acc, on="measure")
    u = residual_sd(data["y"][in_high], data["covariates"][in_high]) / residual_sd(
        data["y"][in_low], data["covariates"][in_low]
    )
    frame = frame.join(
        pl.DataFrame({"measure": data["measures"], "u": u}), on="measure"
    )
    return (
        frame.with_columns(
            perm=pl.lit(perm, dtype=pl.Int64),
            scheme=pl.lit(scheme),
            seed=pl.lit(seed, dtype=pl.Int64),
            n_splits=pl.lit(splits, dtype=pl.Int64),
            nsub=pl.lit(nsub, dtype=pl.Int64),
            length=pl.lit(length, dtype=pl.Int64),
            covariates=pl.lit(lrr.covariate_label(covariates)),
            feature_covariates=pl.lit(lrr.covariate_label(feature_covariates)),
            fracs=pl.lit(lrr.FRACS_LABEL),
            adjust_within=pl.lit(lrr.ADJUST_WITHIN),
        )
        .select(
            "perm",
            "measure",
            *[f"z_{v}_{g}" for v in VERSIONS for g in ("low", "high")],
            "u",
            "scheme",
            "seed",
            "n_splits",
            "nsub",
            "length",
            "covariates",
            "feature_covariates",
            "fracs",
            "adjust_within",
        )
        .sort("measure")
    )


def run_task(
    task: int,
    n_tasks: int,
    n_perm: int,
    K,
    subs,
    pool_src,
    dst,
    scheme: str = "twin",
    seed: int = 2026,
    splits: int = 10,
    nsub: int = max(lrr.NSUBS),
    length: int = max(lrr.LENGTHS),
    covariates=lrr.DEFAULT_COVARIATES,
    feature_covariates=(),
) -> None:
    """Run permutations task, task + n_tasks, ... (up to n_perm) and write them
    to `dst`, one parquet file.

    Permutation 0 is the observed grouping and permutations 1 to n_perm are
    shuffles. `K` is the Gram matrix of the pool's connectivity at `length`
    seconds (lrr.gram_from_files()), with rows and columns in the order of
    `subs`, the pool's participants.
    """
    if scheme not in SCHEMES:
        raise ValueError(f"scheme must be one of {SCHEMES}")
    if not 0 <= task < n_tasks <= n_perm + 1:
        raise ValueError(f"task {task} of {n_tasks} for {n_perm + 1} permutations")
    pool_src = Path(pool_src)
    data = load_data(pool_src, scheme, covariates)
    K = lrr.pool_gram(K, subs, lrr.load_pool(pool_src))
    settings = {
        "scheme": scheme,
        "seed": int(seed),
        "splits": int(splits),
        "nsub": int(nsub),
        "length": int(length),
        "covariates": covariates,
        "feature_covariates": feature_covariates,
    }
    frames = []
    for perm in range(task, n_perm + 1, n_tasks):
        start = time.perf_counter()
        frame = run_permutation(perm, data, K, **settings)
        frames.append(frame)
        diff = frame.get_column("z_fold_high") - frame.get_column("z_fold_low")
        logging.info(
            f"perm {perm}: mean z difference (high - low) {diff.mean():.4f}, "
            f"{(diff > 0).sum()} of {len(diff)} phenotypes favor high motion "
            f"({time.perf_counter() - start:.0f} s)"
        )
    lrr.write_atomic(pl.concat(frames), Path(dst))
