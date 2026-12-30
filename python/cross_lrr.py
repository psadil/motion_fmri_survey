"""Do prediction models carry over between motion groups?

For the same test participants, compares models trained on the other group with
models trained on their own. LH is the accuracy (Fisher z, averaged over test
folds, splits and phenotypes) of the low group's models on the high group's test
participants, and so on. Averaged geometrically over the two groups of test
participants, the other group's models have the accuracy sqrt(LH HL) and the own
group's models sqrt(LL HH). Their ratio is the share of accuracy kept, which is 1
if the models carry over: a group that is harder to predict, or worse to train
on, cancels out. The tests are of the difference between the two, because the
spread of the ratio depends more on how predictable each group is.

The comparisons are the contrasts of python/abcc_lrr.py in the ABCD and, in the
HCPYA, the halves of the pool with the lower and the higher mean FD (halves()),
with families in place of sites. Both groups' models are scored on the same
values, the test participants' phenotypes adjusted for the covariates as in
their own group. The share is then 1 also if age, sex or FD relate to a
phenotype differently in the two groups. The scoring of abcc_lrr.fit_split(),
on phenotypes adjusted as in each model's own training set, is kept for
comparison (accuracy()).

Accuracies from different folds, splits and phenotypes are correlated, so
neither test counts them as separate observations:

- Permutation: people are shuffled between the groups and every model is refit,
  on the same folds and splits, which gives one value per shuffle. run_task()
  does this for the HCPYA, with the shuffles of python/permute_lrr.py (scheme
  twin). The ABCD's permutations are those of abcc_lrr.run_perms(), which has
  only the second scoring, so run_task() also scores the ABCD's observed groups.
- Split-half (run_halves(), test_halves()): the SHARP test of Zeng et al. (2026,
  doi:10.64898/2026.05.17.724301). It repeatedly deals the sample into two halves
  (deal_halves()), cross-validates within each, and takes the standard error from
  how much the halves disagree. It does not assume that the groups are
  interchangeable.

Both also run on simulated phenotypes that depend on connectivity in the same way
for everyone (simulated_design(), run_simulations()), which gives their false
positives.
"""

import logging
import sys
import time
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
import polars as pl
from scipy import optimize, stats
from sklearn.base import clone

sys.path.insert(0, str(Path(__file__).resolve().parent))
import abcc_lrr
import lrr
import permute_lrr

HCPYA = "hcpya"
SCHEME = "twin"
# How each comparison's groups are shuffled
SCHEMES = {HCPYA: SCHEME, **abcc_lrr.CONTRASTS}

SEED = 2026
# The values that models are scored on: the test participants' phenotypes, adjusted
# for the covariates with the slopes of their own group's training set, which are
# the same for both groups' models, or with those of each model's training set.
# These are the prefixes of the accuracies' columns.
SCORINGS = ("z_fold", "z_model")

# Simulated phenotypes: the share of their variance that connectivity explains in
# the low and the high group (the others get the mean). By default, the low group
# is much harder to predict.
EXPLAINED = (0.15, 0.30)
# Simulated runs of the same children (c2): the variance of the noise added to
# the clean and to the noisy run, relative to that of the difference between a
# child's two runs, which has the noise of two runs
NOISE = (0.5, 1.0)


# --- designs ------------------------------------------------------------------


@dataclass(frozen=True)
class Design:
    """One comparison's units, as abcc_lrr.fit_split() takes them, the scheme
    that shuffles its groups, and whether the models remove FD from the
    connectivity."""

    data: dict
    X: np.ndarray
    layout: lrr.Layout
    scheme: str
    fd_features: bool = False

    @property
    def gram(self) -> np.ndarray:
        return self.X[:, self.layout.gram :]

    @property
    def groups(self) -> tuple[np.ndarray, np.ndarray]:
        return self.data["in_low"], self.data["in_high"]

    def shuffle(self, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
        if self.scheme != SCHEME:
            return abcc_lrr.permute_groups(self.data, self.scheme, rng)
        fd = permute_lrr.permute_fd(
            self.data["fd"], self.data["sites"], self.data["sibtypes"], SCHEME, rng
        )
        return halves(fd, self.data["subs"])

    def take(self, rows: np.ndarray) -> "Design":
        """The design of the units in `rows` alone."""
        data = {
            k: v[rows] if isinstance(v, np.ndarray) else v for k, v in self.data.items()
        }
        return self.with_gram(self.gram[np.ix_(rows, rows)], data)

    def with_gram(self, K: np.ndarray, data: dict) -> "Design":
        X, layout = lrr.make_design(K, data["covariates"], data["fd"])
        return replace(self, data=data, X=X, layout=layout)


def halves(fd: np.ndarray, subs: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The lower and the higher half in FD. With an odd number of participants,
    the one in the middle is in neither."""
    return permute_lrr.motion_groups(fd, subs, len(fd) // 2)


def pool_data(pool_src: Path, covariates) -> dict:
    """The HCPYA's model pool as units: one per participant."""
    data = permute_lrr.load_data(pool_src, SCHEME, covariates)
    in_low, in_high = halves(data["fd"], data["subs"])
    return {
        "unit_ids": np.arange(len(data["subs"])),
        "subs": data["subs"],
        "sites": data["families"],
        "blocks": data["subs"].astype(str),
        "sibtypes": data["sibtypes"],
        "measures": data["measures"],
        "y": data["y"],
        "fd": data["fd"],
        "covariates": data["covariates"],
        "in_low": in_low,
        "in_high": in_high,
    }


def load_design(
    K,
    keys,
    units_src,
    contrast: str,
    covariates=lrr.DEFAULT_COVARIATES,
    feature_covariates=(),
    measures=None,
) -> Design:
    """`K` is the Gram matrix of the units' connectivity, with rows and columns
    in the order of `keys`: the pool's participants (HCPYA) or the units' keys
    (ABCD, where `K` can be the path of a .npy file)."""
    units_src = Path(units_src)
    if contrast == HCPYA:
        data = pool_data(units_src, covariates)
        K = lrr.pool_gram(K, keys, lrr.load_pool(units_src))
        X, layout = lrr.make_design(K, data["covariates"], data["fd"])
    else:
        data, X, layout = abcc_lrr.prepare(
            K, keys, units_src, contrast, covariates, measures
        )
    return Design(
        data, X, layout, SCHEMES[contrast], fd_features="fd" in feature_covariates
    )


# --- accuracy -----------------------------------------------------------------


def accuracy(
    design: Design, in_low, in_high, *, it: int, n_train: int, n_outer: int, n_inner: int
) -> np.ndarray:
    """Fisher z averaged over the test folds of one split: scoring (SCORINGS) x
    training group x test group x phenotype.

    The folds, the training sets and the models are those of
    abcc_lrr.fit_split(), whose scores are the second ones.
    """
    it, n_train, n_outer = int(it), int(n_train), int(n_outer)
    X, data = design.X, design.data
    y, sites = data["y"], data["sites"]
    model = lrr.FracSelectCV(
        lrr.make_model(design.layout, design.fd_features),
        cv=lrr.BalancedGroupKFold(int(n_inner), random_state=1),
    )
    folds = lrr.family_folds(sites, n_outer, seed=it)
    z = np.empty((n_outer, len(SCORINGS), 2, 2, y.shape[1]))
    for k in range(n_outer):
        train = abcc_lrr.training_units(
            folds,
            k,
            in_low,
            in_high,
            data["blocks"],
            n_train,
            design.scheme == "block",
            np.random.default_rng([it, n_train, k]),
        )
        tests = [np.flatnonzero((folds == k) & member) for member in (in_low, in_high)]
        y_test, predictions = [], []
        for group in abcc_lrr.GROUPS:
            rows = train[group]
            if len(np.unique(sites[rows])) < n_inner:
                raise ValueError(f"fold {k}: too few training sites for the inner folds")
            fitted = clone(model).fit(X[rows], y[rows], groups=sites[rows])
            y_test.append([fitted.transform_target(X[t], y[t]) for t in tests])
            predictions.append([fitted.predict(X[t]) for t in tests])
        for i, j in np.ndindex(2, 2):
            for s, observed in enumerate((y_test[j][j], y_test[i][j])):
                z[k, s, i, j] = np.arctanh(lrr.colwise_corr(observed, predictions[i][j]))
    return z.mean(axis=0)


def group_accuracies(z: np.ndarray) -> dict[str, np.ndarray]:
    """The accuracy of the test participants' own group's models and of the other
    group's, each a geometric mean over the two groups of test participants, from
    accuracies whose last three axes are training group, test group and phenotype.

    An accuracy below 0, which half of a sample can have by chance, counts as 0.
    """
    cells = np.maximum(z.mean(axis=-1), 0)
    return {
        "own": np.sqrt(cells[..., 0, 0] * cells[..., 1, 1]),
        "other": np.sqrt(cells[..., 0, 1] * cells[..., 1, 0]),
    }


# --- permutations -------------------------------------------------------------


def task_permutations(task: int, n_tasks: int, n_perm: int) -> range:
    """The permutations task, task + n_tasks, ... (up to n_perm)."""
    if not 0 <= task < n_tasks <= n_perm + 1:
        raise ValueError(f"task {task} of {n_tasks} for {n_perm + 1} permutations")
    return range(int(task), int(n_perm) + 1, int(n_tasks))


def permuted_accuracy(
    design: Design, perm: int, seeds: list[int], splits: int, **settings
) -> np.ndarray:
    """accuracy() for one permutation, averaged over the outer splits 0 to
    splits - 1. Permutation 0 is the observed grouping; the shuffles have the seeds
    `seeds` and perm."""
    start = time.perf_counter()
    groups = design.groups
    if perm:
        groups = design.shuffle(np.random.default_rng([*seeds, perm]))
    z = [accuracy(design, *groups, it=it, **settings) for it in range(int(splits))]
    logging.info(f"perm {perm} ({time.perf_counter() - start:.0f} s)")
    return np.mean(z, axis=0)


def run_task(
    task: int,
    n_tasks: int,
    n_perm: int,
    K,
    keys,
    units_src,
    contrast: str,
    dst,
    n_train: int,
    n_outer: int,
    n_inner: int,
    splits: int,
    seed: int = SEED,
    covariates=lrr.DEFAULT_COVARIATES,
    feature_covariates=(),
    measures=None,
) -> None:
    """Run some permutations (task_permutations()) of one comparison, and write
    each phenotype's accuracy in the four cells, with both scorings, averaged over
    the outer splits 0 to splits - 1, to `dst`.

    Permutation 0 is the observed grouping. The shuffles have the seeds of
    permute_lrr.run_task() in the HCPYA and of abcc_lrr.run_perms() in the ABCD.
    """
    perms = task_permutations(task, n_tasks, n_perm)
    design = load_design(
        K, keys, units_src, contrast, covariates, feature_covariates, measures
    )
    frames = []
    for perm in perms:
        z = permuted_accuracy(
            design,
            perm,
            [int(seed)],
            splits,
            n_train=n_train,
            n_outer=n_outer,
            n_inner=n_inner,
        )
        frame = pl.DataFrame({"measure": design.data["measures"]})
        for prefix, scored in zip(SCORINGS, z, strict=True):
            cells = cell_columns(np.moveaxis(scored, -1, 0), prefix)
            frame = frame.with_columns(**{k: pl.Series(v) for k, v in cells.items()})
        frames.append(frame.with_columns(perm=pl.lit(perm, dtype=pl.Int64)))
    labels = abcc_lrr.settings_columns(
        contrast, int(n_train), int(n_outer), int(n_inner), covariates, feature_covariates
    )
    labels["n_splits"] = pl.lit(int(splits), dtype=pl.Int64)
    lrr.write_atomic(pl.concat(frames).with_columns(**labels), Path(dst))


# --- split-half test ----------------------------------------------------------


def deal_halves(design: Design, seed: int) -> np.ndarray:
    """The half (0 or 1) of each unit.

    The HCPYA's families are dealt whole. In the ABCD, the children of a site and
    a group are divided evenly, and the units of a block (a child's runs, a pair's
    children) stay together. Its sites are too few to be dealt whole: the test's
    standard error would rest on how 22 values, of very different weight, divide.
    """
    data = design.data
    if design.scheme == SCHEME:
        return lrr.family_folds(data["sites"], 2, seed=seed)
    _, first, block = np.unique(data["blocks"], return_index=True, return_inverse=True)
    _, site = np.unique(data["sites"], return_inverse=True)
    block, stratum = block.ravel(), 4 * site.ravel()[first]
    for bit, member in enumerate(design.groups):
        stratum += (np.bincount(block, weights=member) > 0) << bit
    order = np.random.default_rng([SEED, seed]).permutation(len(first))
    order = order[np.argsort(stratum[order], kind="stable")]
    half = np.empty(len(first), dtype=np.int64)
    half[order] = np.arange(len(first)) % 2
    return half[block]


def half_accuracy(design: Design, repeats, **settings) -> np.ndarray:
    """Accuracy within each half of the sample, with the first scoring: repeats x
    halves x training group x test group x phenotype. The number of a repeat seeds
    its halves and folds."""
    in_low, in_high = design.groups
    out = []
    for j in repeats:
        half = deal_halves(design, int(j))
        for h in (0, 1):
            rows = np.flatnonzero(half == h)
            out.append(
                accuracy(
                    design.take(rows),
                    in_low[rows],
                    in_high[rows],
                    it=2 * int(j) + h,
                    **settings,
                )[0]
            )
    return np.array(out).reshape(len(repeats), 2, *out[0].shape)


def score_z(d: np.ndarray, mean: float) -> float:
    """SHARP's score statistic for the hypothesis that the differences `d`
    (repeats x 2 halves) have this mean.

    The two halves of a repeat are independent, and any other two differences
    correlate by rho. Their covariance matrix has three eigenvalues: the variance
    times 1 + 2 (J - 1) rho for the overall mean, times 1 for the differences
    between the halves of a repeat, and times 1 - 2 rho for the repeats' means. The
    variance and rho are fit by maximum likelihood under the hypothesis. rho is at
    least 0, because all repeats use the same participants; negative values can fit
    an overall mean near the hypothesized one with a statistic of about 1 or -1,
    whatever the data.
    """
    J = len(d)
    total = (d - mean).sum() / np.sqrt(2 * J)
    ss_within = ((d[:, 0] - d[:, 1]) ** 2).sum() / 2
    sums = d.sum(axis=1)
    ss_between = ((sums - sums.mean()) ** 2).sum() / 2

    def overall(rho):
        return 1 + 2 * (J - 1) * rho

    def variance(rho):
        """The variance's estimate, given rho."""
        return (total**2 / overall(rho) + ss_within + ss_between / (1 - 2 * rho)) / (2 * J)

    def loss(rho):
        return (
            2 * J * np.log(variance(rho))
            + np.log(overall(rho))
            + (J - 1) * np.log(1 - 2 * rho)
        )

    grid = np.linspace(0, 0.499, 500)
    best = int(np.argmin(loss(grid)))
    rho = optimize.minimize_scalar(
        loss,
        bounds=(grid[max(best - 1, 0)], grid[min(best + 1, len(grid) - 1)]),
        method="bounded",
        options={"xatol": 1e-9},
    ).x
    return float(total / np.sqrt(variance(rho) * overall(rho)))


def score_test(d: np.ndarray, alpha: float = 0.05) -> dict:
    """Estimate, interval and two-sided p-value of the mean of `d` (score_z()).

    The interval runs from the estimate to the nearest means that the test
    rejects; a bound is infinite if it rejects none.
    """
    estimate = float(d.mean())
    critical = stats.norm.isf(alpha / 2)
    step = d.std(ddof=1) / 4

    def bound(sign):
        inner = 0.0
        for k in range(1, 200):
            outer = k * step
            if abs(score_z(d, estimate + sign * outer)) > critical:
                return estimate + sign * optimize.brentq(
                    lambda x: abs(score_z(d, estimate + sign * x)) - critical,
                    inner,
                    outer,
                    xtol=1e-6,
                )
            inner = outer
        return sign * np.inf

    return {
        "estimate": estimate,
        "conf_low": bound(-1),
        "conf_high": bound(1),
        "p_value": float(2 * stats.norm.sf(abs(score_z(d, 0.0)))),
    }


def half_rows(z: np.ndarray, repeats: list[int]) -> pl.DataFrame:
    """A row for each set of phenotypes (the first axis, from by_dataset()), repeat
    and half: the accuracies averaged over the set's phenotypes."""
    chosen, repeat, half = np.indices(z.shape[:3])
    return pl.DataFrame(
        {
            "set": chosen.ravel(),
            "repeat": np.array(repeats)[repeat.ravel()],
            "half": half.ravel(),
            **{k: v.ravel() for k, v in group_accuracies(z).items()},
            **cell_columns(z.mean(axis=-1)),
        }
    )


def run_halves(
    repeats,
    K,
    keys,
    units_src,
    contrast: str,
    dst,
    n_train: int,
    n_outer: int = 5,
    n_inner: int = 5,
    covariates=lrr.DEFAULT_COVARIATES,
    feature_covariates=(),
    measures=None,
    chunk: int | None = None,
    n_datasets: int = 1,
    explained=EXPLAINED,
    seed: int = SEED,
) -> None:
    """Run some repeats of the split-half test for the observed groups, and write
    each half's accuracy in the four cells and that of the own and the other
    group's models (group_accuracies()) to `dst`: averaged over phenotypes, in rows
    without a `measure`, and for each phenotype.

    With a `chunk`, the phenotypes are those of its n_datasets simulated datasets
    (simulated_chunk()), of which connectivity explains the shares `explained`, and
    only the averages are written.
    """
    repeats = [int(j) for j in repeats]
    design = load_design(
        K, keys, units_src, contrast, covariates, feature_covariates, measures
    )
    observed = chunk is None
    if observed:
        chunk, n_datasets = 0, 1
    else:
        design = simulated_chunk(design, contrast, chunk, n_datasets, seed, explained)
    fits = half_accuracy(design, repeats, n_train=n_train, n_outer=n_outer, n_inner=n_inner)
    frame = half_rows(by_dataset(fits, int(n_datasets)), repeats).select(
        pl.lit(None, dtype=pl.String).alias("measure"),
        (int(chunk) * int(n_datasets) + pl.col("set")).alias("dataset"),
        pl.exclude("set"),
    )
    if observed:
        names = pl.Series(design.data["measures"], dtype=pl.String)
        single = half_rows(by_dataset(fits, len(names)), repeats)
        frame = pl.concat(
            [
                frame,
                single.select(
                    names.gather(single.get_column("set")).alias("measure"),
                    pl.lit(0, dtype=pl.Int64).alias("dataset"),
                    pl.exclude("set"),
                ),
            ]
        )
    labels = abcc_lrr.settings_columns(
        contrast, int(n_train), int(n_outer), int(n_inner), covariates, feature_covariates
    )
    lrr.write_atomic(frame.with_columns(**labels), Path(dst))


def test_halves(src, dst) -> None:
    """The split-half test of the difference between the other and the own group's
    models, for every comparison, adjustment, dataset and phenotype (or, without a
    `measure`, their average) in `src`, a parquet file with the rows of
    run_halves(). Also writes the mean accuracies."""
    halves = pl.read_parquet(src)
    values = ["own", "other", *cell_columns(np.empty((2, 2)))]
    by = [c for c in halves.columns if c not in ("repeat", "half", *values)]
    rows = []
    for labels, frame in halves.sort(*by, "repeat", "half").group_by(by, maintain_order=True):
        repeats = frame.get_column("repeat").to_numpy().reshape(-1, 2)
        if (repeats != np.arange(len(repeats))[:, None]).any():
            raise ValueError(f"{labels}: a repeat is missing, incomplete or there twice")
        difference = frame.get_column("other") - frame.get_column("own")
        rows.append(
            dict(zip(by, labels, strict=True))
            | score_test(difference.to_numpy().reshape(-1, 2))
            | {"n_repeats": len(repeats)}
            | frame.select(values).mean().row(0, named=True)
        )
    tests = pl.DataFrame(rows, infer_schema_length=None)
    lrr.write_atomic(tests.with_columns(pl.col("measure").cast(pl.String)), Path(dst))


# --- simulations --------------------------------------------------------------


def gram_root(K: np.ndarray) -> np.ndarray:
    """A square root of the centered Gram matrix, scaled to a mean diagonal of 1:
    its products with independent normal draws are linear maps of the
    connectivity with unit variance."""
    K = K - K.mean(axis=0) - K.mean(axis=1)[:, None] + K.mean()
    K /= np.trace(K) / len(K)
    # Centering makes K singular. This adds 0.1% of noise to the maps.
    K[np.diag_indices(len(K))] += 1e-3
    return np.linalg.cholesky(K)


def measure_root(data: dict, rows: np.ndarray) -> np.ndarray:
    """A square root of the phenotypes' correlations, given the covariates."""
    y, covariates = data["y"][rows], data["covariates"][rows]
    beta, *_ = np.linalg.lstsq(covariates, y, rcond=None)
    r = np.corrcoef((y - covariates @ beta).T)
    return np.linalg.cholesky(np.atleast_2d(r) + 1e-6 * np.eye(y.shape[1]))


def simulate_measures(
    root: np.ndarray,
    correlations: np.ndarray,
    explained: np.ndarray,
    low: np.ndarray,
    n_datasets: int,
    rng: np.random.Generator,
    rho: float = 1.0,
) -> np.ndarray:
    """Phenotypes of n_datasets datasets, side by side: participants x (datasets x
    phenotypes).

    Each phenotype is a linear map of the connectivity (gram_root()) plus noise,
    where the map explains the share `explained` of each participant's variance.
    The maps of the `low` participants and of the others correlate at `rho`: with
    1, there is one map for everyone. A dataset's phenotypes correlate with each
    other as the real ones do (`correlations`, from measure_root()).
    """
    n, b = len(root), len(correlations)

    def draw():
        x = rng.standard_normal((n, n_datasets, b)) @ correlations.T
        return x.reshape(n, -1)

    signal = root @ draw()
    if rho < 1:
        own = np.where(low[:, None], root @ draw(), root @ draw())
        signal = np.sqrt(rho) * signal + np.sqrt(1 - rho) * own
    explained = explained[:, None]
    return np.sqrt(explained) * signal + np.sqrt(1 - explained) * draw()


def add_run_noise(
    design: Design, rng: np.random.Generator, noise=NOISE
) -> np.ndarray:
    """Give c2 one true connectivity per child, that of the cleanest run, and
    noise in both runs, with more in the noisier one.

    Each run's noise is its own random combination of all children's differences
    between their two runs, so it has the covariance of real differences between
    runs. `noise` scales its variance in the low and the high unit. Changes the
    design's Gram matrix in place, because a second copy would double the
    memory that c2 needs, and returns the Gram matrix of the true connectivity,
    in the order of the blocks.
    """
    low, high = abcc_lrr.block_pairs(design.data["blocks"], *design.groups)
    K, n = design.gram, len(low)
    true = K[np.ix_(low, low)]
    cross = K[np.ix_(high, low)]
    differences = K[np.ix_(high, high)] - cross - cross.T + true
    cross -= true
    # Rows are children, columns the children whose differences are combined
    weights = [np.sqrt(v / n) * rng.standard_normal((n, n)) for v in noise]
    noise_true = [w @ cross for w in weights]
    for a, rows in enumerate((low, high)):
        combined = weights[a] @ differences
        for b, columns in enumerate((low, high)):
            block = combined @ weights[b].T
            block += true
            block += noise_true[a]
            block += noise_true[b].T
            K[np.ix_(rows, columns)] = block
    return true


def simulated_design(
    design: Design,
    contrast: str,
    n_datasets: int,
    rng: np.random.Generator,
    rho: float = 1.0,
    explained=EXPLAINED,
) -> Design:
    """The design with simulated phenotypes in place of the real ones.

    With rho = 1, one map holds for everyone. `explained` sets how predictable
    the two groups are (see EXPLAINED). In c2, whose groups are the same children,
    it is the same for both, and the noisier run has more noise (add_run_noise(),
    which changes the design's Gram matrix in place).
    """
    in_low, in_high = design.groups
    if contrast == "c2":
        if explained[0] != explained[1]:
            raise ValueError("c2's groups are the same children, equally predictable")
        low, high = abcc_lrr.block_pairs(design.data["blocks"], in_low, in_high)
        true = add_run_noise(design, rng)
        child = simulate_measures(
            gram_root(true),
            measure_root(design.data, low),
            np.full(len(low), explained[0]),
            np.zeros(len(low), dtype=bool),
            n_datasets,
            rng,
        )
        y = np.empty((len(in_low), child.shape[1]))
        y[low], y[high] = child, child
    else:
        y = simulate_measures(
            gram_root(design.gram),
            measure_root(design.data, np.arange(len(in_low))),
            np.select([in_low, in_high], explained, default=np.mean(explained)),
            in_low,
            n_datasets,
            rng,
            rho,
        )
    measures = [str(i) for i in range(y.shape[1])]
    return replace(design, data=design.data | {"y": y, "measures": measures})


def simulated_chunk(
    design: Design, contrast: str, chunk: int, n_datasets: int, seed: int, explained
) -> Design:
    """The design with a chunk of simulated datasets, the same ones for both
    tests."""
    rng = np.random.default_rng([int(seed), int(chunk)])
    return simulated_design(design, contrast, int(n_datasets), rng, explained=explained)


def by_dataset(z: np.ndarray, n_datasets: int) -> np.ndarray:
    """Split the last axis into datasets, which come first, and phenotypes."""
    return np.moveaxis(z.reshape(*z.shape[:-1], n_datasets, -1), -2, 0)


def cell_columns(cells: np.ndarray, prefix: str = "z") -> dict:
    """A table's columns for accuracies whose last two axes are training group and
    test group."""
    return {
        f"{prefix}_{g}_{h}": cells[..., i, j].ravel()
        for i, g in enumerate(abcc_lrr.GROUPS)
        for j, h in enumerate(abcc_lrr.GROUPS)
    }


def run_simulations(
    task: int,
    n_tasks: int,
    n_perm: int,
    chunk: int,
    n_datasets: int,
    explained,
    K,
    keys,
    units_src,
    contrast: str,
    dst,
    n_train: int,
    n_outer: int,
    n_inner: int,
    splits: int,
    seed: int = SEED,
    covariates=lrr.DEFAULT_COVARIATES,
    feature_covariates=(),
    measures=None,
) -> None:
    """Run some permutations (task_permutations()) for a chunk of simulated
    datasets (simulated_chunk()), of which connectivity explains the shares
    `explained`. The chunk's datasets share their folds and shuffles.

    For each dataset, writes the averages over its phenotypes that the tests need
    (average_cells() in R/generalization.R) to `dst`: the accuracy in the four
    cells, the products LL HH (own_product) and LH HL (other_product), and each
    phenotype's group_accuracies() (own_root and other_root).
    """
    perms = task_permutations(task, n_tasks, n_perm)
    n_datasets = int(n_datasets)
    design = load_design(
        K, keys, units_src, contrast, covariates, feature_covariates, measures
    )
    design = simulated_chunk(design, contrast, chunk, n_datasets, seed, explained)
    frames = []
    for perm in perms:
        fits = permuted_accuracy(
            design,
            perm,
            [int(seed), int(chunk)],
            splits,
            n_train=n_train,
            n_outer=n_outer,
            n_inner=n_inner,
        )
        z = by_dataset(fits[0], n_datasets)
        roots = group_accuracies(np.moveaxis(z, -1, 1)[..., None])
        frames.append(
            pl.DataFrame(
                {
                    "dataset": int(chunk) * n_datasets + np.arange(n_datasets),
                    "own_product": (z[:, 0, 0] * z[:, 1, 1]).mean(axis=-1),
                    "other_product": (z[:, 0, 1] * z[:, 1, 0]).mean(axis=-1),
                    "own_root": roots["own"].mean(axis=-1),
                    "other_root": roots["other"].mean(axis=-1),
                    **cell_columns(z.mean(axis=-1)),
                }
            ).with_columns(
                n_measures=pl.lit(z.shape[-1], dtype=pl.Int64),
                perm=pl.lit(perm, dtype=pl.Int64),
            )
        )
    labels = abcc_lrr.settings_columns(
        contrast, int(n_train), int(n_outer), int(n_inner), covariates, feature_covariates
    )
    labels["n_splits"] = pl.lit(int(splits), dtype=pl.Int64)
    lrr.write_atomic(pl.concat(frames).with_columns(**labels), Path(dst))


# --- checks -------------------------------------------------------------------


def simulate_pool(seed: int = 0, n_families: int = 330, p: int = 1500, b: int = 3):
    """A simulated HCPYA pool and its features (participants x edges), for
    check(). FD varies with a pattern of the features, and the phenotypes with
    their main directions."""
    rng = np.random.default_rng(seed)
    families, sibtypes = [], []
    for family in range(n_families):
        size = rng.integers(1, 4)
        twins = rng.choice(["MZ", "DZ", "S"]) if size > 1 else "S"
        families += [family] * size
        sibtypes += [twins] * min(size, 2) + ["S"] * (size - 2)
    n = len(families)
    latent = rng.standard_normal((n, 40)) * np.linspace(2, 0.2, 40)
    fd = 0.16 + 0.03 * rng.standard_normal(n)
    X = 0.25 + 0.05 * latent @ rng.standard_normal((40, p))
    X += 0.1 * rng.standard_normal((n, p)) + np.outer(fd, rng.standard_normal(p))
    y = latent @ rng.standard_normal((40, b)) + 3 * rng.standard_normal((n, b))
    subs = np.sort(rng.choice(10**6, n, replace=False))
    in_low, in_high = permute_lrr.motion_groups(fd, subs, int(0.8 * n))
    pool = pl.DataFrame(
        {
            "sub": subs,
            "family": families,
            "sibtype": sibtypes,
            "age": rng.uniform(22, 37, n),
            "sex": rng.choice(["F", "M"], n),
            "fd": fd,
            "in_low": in_low,
            "in_high": in_high,
            **{f"{lrr.MEASURE_PREFIX}m{j}": y[:, j] for j in range(b)},
        }
    )
    return X, pool


def sharp_covariance(J: int, variance: float, rho: float) -> np.ndarray:
    """SHARP's covariance of J repeats x 2 halves, written out, with the first
    halves before the second ones."""
    r = np.full((2 * J, 2 * J), rho)
    i = np.arange(J)
    r[i, i + J] = r[i + J, i] = 0
    r[np.diag_indices(2 * J)] = 1
    return variance * r


def check(seed: int = 0) -> None:
    """Check the tests on simulated data.

    1. Groups: the halves are of equal size, disjoint and cover everyone; so are
       shuffled ones.
    2. Folds: no family of a test fold is in its training sets. Halves: they
       differ between repeats, and share no family (HCPYA) or block (ABCD); in the
       ABCD, they divide each site's groups evenly.
    3. Permutations, of the real and of simulated phenotypes: each is the mean over
       the splits for its own shuffle, in whichever task it runs, and permutation 0
       is the observed grouping. Repeats of the split-half test also give the same
       result in whichever task they run, and its estimates match the halves'
       accuracies, on average and for each phenotype.
    4. accuracy() against fit_split()'s scores, also with FD removed from the
       connectivity. With the first scoring, no accuracy changes if the
       covariates relate to the phenotypes differently in the two groups, and a
       group's own models have the same accuracy with both scorings.
    5. score_z() against the statistic from the covariance matrix written out, and
       its false positives on draws from that model.
    6. add_run_noise() against the Gram matrix of features with the same noise.
    7. The share of accuracy kept: about 1 if one map holds for everyone, even if
       a group is harder to predict, and about 0.7 if the groups' maps correlate
       at 0.7.
    """
    import tempfile

    rng = np.random.default_rng(seed)
    Xf, pool = simulate_pool(seed)
    K, subs = Xf @ Xf.T, pool.get_column("sub").to_list()
    n = len(subs)
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "pool.parquet"
        pool.write_parquet(src)
        design = load_design(K, subs, src, HCPYA)

        # 1. Groups
        for perm in range(4):
            low, high = design.shuffle(rng) if perm else design.groups
            if (low & high).any() or low.sum() != n // 2 or high.sum() != n // 2:
                raise AssertionError("the halves overlap or differ in size")
            if perm and np.array_equal(low, design.groups[0]):
                raise AssertionError("a shuffle leaves the groups as they are")
        print("groups OK")

        # 2. Folds
        families = design.data["sites"]
        for it in range(3):
            folds = lrr.family_folds(families, 10, seed=it)
            for k in range(10):
                train = abcc_lrr.training_units(
                    folds,
                    k,
                    *design.groups,
                    design.data["blocks"],
                    200,
                    False,
                    np.random.default_rng([it, 200, k]),
                )
                for group, member in zip(abcc_lrr.GROUPS, design.groups, strict=True):
                    if set(families[train[group]]) & set(families[folds == k]):
                        raise AssertionError("a test family is in a training set")
                    if not member[train[group]].all() or len(set(train[group])) != 200:
                        raise AssertionError("a training set is not 200 of its group")
        sites = np.repeat(np.arange(22), 2 * np.arange(10, 32))
        third, pair = np.arange(len(sites)) % 3, np.arange(len(sites)) // 2
        children = {"blocks": np.arange(len(sites)), "in_low": third == 0, "in_high": third == 1}
        pairs = {"blocks": pair, "in_low": pair * 2 == np.arange(len(sites))}
        pairs["in_high"] = ~pairs["in_low"]
        for units, whole in (
            (design, families),
            (replace(design, data=children | {"sites": sites}, scheme="site"), None),
            (replace(design, data=pairs | {"sites": sites}, scheme="block"), pair),
        ):
            dealt = [deal_halves(units, j) for j in range(20)]
            if len({tuple(half ^ half[0]) for half in dealt}) < len(dealt):
                raise AssertionError("two repeats have the same halves")
            for half in dealt:
                if whole is not None and set(whole[half == 0]) & set(whole[half == 1]):
                    raise AssertionError("a family or a block is in both halves")
                if units is design:
                    continue
                for member in units.groups:
                    sizes = [np.bincount(sites[member & (half == h)], minlength=22) for h in (0, 1)]
                    if np.abs(sizes[0] - sizes[1]).max() > 1:
                        raise AssertionError("the halves divide a site's group unevenly")
        print("folds and halves OK")

        # 3. Permutations
        settings = {"n_train": 200, "splits": 2, "n_outer": 5, "n_inner": 5}

        def average(units, seeds, perm):
            """What permuted_accuracy() should return, written out."""
            rng = np.random.default_rng([*seeds, perm])
            groups = units.shuffle(rng) if perm else units.groups
            folds = {"n_train": 200, "n_outer": 5, "n_inner": 5}
            return sum(accuracy(units, *groups, it=it, **folds) for it in (0, 1)) / 2

        frames = []
        for n_tasks in (1, 2):
            for task in range(n_tasks):
                dst = Path(tmp) / f"{n_tasks}-{task}.parquet"
                run_task(task, n_tasks, 2, K, subs, src, HCPYA, dst, **settings)
                frames.append(pl.read_parquet(dst))
        together, apart = frames[0], pl.concat(frames[1:])
        if not together.equals(apart.sort("perm", maintain_order=True)):
            raise AssertionError("a permutation depends on the task that runs it")
        columns = [f"{prefix}_{g}_{h}" for prefix in SCORINGS for g, h in abcc_lrr.CELLS]
        for perm in (0, 2):
            cells = together.filter(pl.col("perm") == perm).select(columns).to_numpy().T
            if not np.allclose(cells, average(design, [SEED], perm).reshape(8, -1), atol=1e-12):
                raise AssertionError(f"permutation {perm} is not its groups' mean over the splits")
        half_settings = {"n_train": 80, "n_outer": 4, "n_inner": 4}
        parts = []
        for i, repeats in enumerate(([0, 1, 2], [0], [1, 2])):
            dst = Path(tmp) / f"halves-{i}.parquet"
            run_halves(repeats, K, subs, src, HCPYA, dst, **half_settings)
            parts.append(pl.read_parquet(dst))
        together, apart = (
            x.sort("measure", "repeat", "half") for x in (parts[0], pl.concat(parts[1:]))
        )
        if not together.equals(apart):
            raise AssertionError("a repeat depends on the task that runs it")
        parts[0].write_parquet(Path(tmp) / "halves.parquet")
        test_halves(Path(tmp) / "halves.parquet", Path(tmp) / "test.parquet")
        tests = pl.read_parquet(Path(tmp) / "test.parquet")
        columns = [*cell_columns(np.empty((2, 2)))]
        z = half_accuracy(design, [0, 1, 2], **half_settings)
        for measure in (None, *design.data["measures"]):
            rows = parts[0].filter(pl.col("measure").eq_missing(measure))
            j = slice(None) if measure is None else [design.data["measures"].index(measure)]
            cells = z[..., j].mean(axis=-1).reshape(-1, 4)
            if not np.allclose(rows.select(columns), cells, atol=1e-12):
                raise AssertionError(f"wrong accuracies in the halves for {measure}")
            ll, lh, hl, hh = np.maximum(cells, 0).T
            test = tests.filter(pl.col("measure").eq_missing(measure)).row(0, named=True)
            if not np.isclose(test["estimate"], (np.sqrt(lh * hl) - np.sqrt(ll * hh)).mean()):
                raise AssertionError("the split-half estimate is not the halves' mean")
        inputs = {"K": K, "keys": subs, "units_src": src, "contrast": HCPYA}
        chunk = {"chunk": 1, "n_datasets": 2, "explained": EXPLAINED}
        parts = []
        for task, n_tasks in ((0, 1), (0, 2), (1, 2)):
            dst = Path(tmp) / f"simulated-{n_tasks}-{task}.parquet"
            run_simulations(task, n_tasks, 2, dst=dst, **chunk, **inputs, **settings)
            parts.append(pl.read_parquet(dst))
        if not parts[0].equals(pl.concat(parts[1:]).sort("perm", maintain_order=True)):
            raise AssertionError("a simulated permutation depends on the task that runs it")
        units = simulated_chunk(design, HCPYA, 1, 2, SEED, EXPLAINED)
        columns += ["own_product", "other_product", "own_root", "other_root"]
        for perm in (0, 2):
            z = average(units, [SEED, 1], perm)[0]
            z = z[..., z.shape[-1] // 2 :]  # the second dataset's phenotypes
            products = z[0, 0] * z[1, 1], z[0, 1] * z[1, 0]
            ll, lh, hl, hh = np.maximum(z, 0).reshape(4, -1)
            roots = np.sqrt(ll * hh), np.sqrt(lh * hl)
            row = parts[0].filter(pl.col("perm") == perm, pl.col("dataset") == 3)
            expected = [*z.mean(axis=-1).ravel(), *(x.mean() for x in (*products, *roots))]
            if not np.allclose(row.select(columns).row(0), expected, atol=1e-12):
                raise AssertionError("a simulated dataset's averages are not its phenotypes'")
        print("permutations and repeats OK")

        # 4. Accuracies
        folds = {"it": 0, "n_train": 200, "n_outer": 5, "n_inner": 5}
        y, covariates = design.data["y"], design.data["covariates"]
        slopes = [rng.standard_normal((covariates.shape[1], y.shape[1])) for _ in range(2)]
        other = y + np.select(
            [member[:, None] for member in design.groups], [covariates @ b for b in slopes]
        )
        for fd_features in (False, True):
            scores, _ = abcc_lrr.fit_split(
                design.X,
                design.layout,
                design.data,
                *design.groups,
                paired=False,
                fd_features=fd_features,
                **folds,
            )
            expected = (
                scores.group_by("train", "test", "measure", maintain_order=True)
                .agg(pl.col("r").arctanh().mean())
                .get_column("r")
                .to_numpy()
            )
            units = replace(design, fd_features=fd_features)
            same, model = accuracy(units, *design.groups, **folds)
            if not np.allclose(model.ravel(), expected, atol=1e-12):
                raise AssertionError("accuracy() differs from fit_split()'s scores")
            if not np.array_equal(same[[0, 1], [0, 1]], model[[0, 1], [0, 1]]):
                raise AssertionError("the scoring changes the accuracy of a group's own models")
            units = replace(units, data=design.data | {"y": other})
            if not np.allclose(same, accuracy(units, *design.groups, **folds)[0], atol=1e-9):
                raise AssertionError("the covariates' slopes change the accuracies")
        print("accuracies OK")

    # 5. The split-half test
    J, worst = 10, 0.0
    for draw in range(6):
        L = np.linalg.cholesky(sharp_covariance(J, 1.0, 0.15))
        d = (0.4 + L @ rng.standard_normal(2 * J)).reshape(2, J).T
        mean = (0.0, d.mean() + 0.01)[draw % 2]
        x = (d - mean).T.ravel()

        def fit(rho, x=x):
            """The loss of the best variance, given rho, and that variance."""
            S = sharp_covariance(J, 1.0, rho)
            variance = x @ np.linalg.solve(S, x) / (2 * J)
            return np.linalg.slogdet(S)[1] + 2 * J * np.log(variance), variance

        grid = np.linspace(0, 0.499, 400)
        best = grid[np.argmin([fit(rho)[0] for rho in grid])]
        rho = optimize.minimize_scalar(
            lambda rho, fit=fit: fit(rho)[0],
            bounds=(max(best - 0.002, 0), min(best + 0.002, 0.499)),
            method="bounded",
            options={"xatol": 1e-9},
        ).x
        inverse = np.linalg.solve(sharp_covariance(J, fit(rho)[1], rho), np.ones(2 * J))
        z = x @ inverse / np.sqrt(inverse.sum())
        worst = max(worst, abs(z - score_z(d, mean)))
    print(f"split-half statistic: max difference from the full covariance {worst:.1e}")
    if worst > 1e-3:
        raise AssertionError("score_z() differs from the full covariance's statistic")
    J, n_draws, rejected = 60, 300, 0
    L = np.linalg.cholesky(sharp_covariance(J, 1.0, 0.1))
    for _ in range(n_draws):
        d = (L @ rng.standard_normal(2 * J)).reshape(2, J).T
        rejected += abs(score_z(d, 0.0)) > stats.norm.isf(0.025)
    print(f"split-half test: {rejected} of {n_draws} true hypotheses rejected")
    if rejected > stats.binom.isf(0.001, n_draws, 0.05):
        raise AssertionError("the split-half test rejects too many true hypotheses")

    # 6. Simulated noise
    X_paired, units, _, _ = abcc_lrr.simulate(seed)
    units, measures = abcc_lrr.select_measures(units, "c2")
    data = abcc_lrr.unit_data(units, measures, lrr.DEFAULT_COVARIATES)
    X, layout = lrr.make_design(X_paired @ X_paired.T, data["covariates"], data["fd"])
    paired = Design(data, X, layout, "block")
    true = add_run_noise(paired, np.random.default_rng(seed))
    low, high = abcc_lrr.block_pairs(data["blocks"], *paired.groups)
    draws, m = np.random.default_rng(seed), len(low)
    explicit = np.empty_like(X_paired)
    for v, rows in zip(NOISE, (low, high), strict=True):
        weights = np.sqrt(v / m) * draws.standard_normal((m, m))
        explicit[rows] = X_paired[low] + weights @ (X_paired[high] - X_paired[low])
    error = np.abs(paired.gram - explicit @ explicit.T).max() / np.abs(paired.gram).max()
    print(f"simulated noise: max relative difference from explicit features {error:.1e}")
    if error > 1e-10 or not np.allclose(true, X_paired[low] @ X_paired[low].T):
        raise AssertionError("add_run_noise() is not the Gram matrix of noisy features")

    # 7. The share of accuracy kept
    for rho, limits in ((1.0, (0.94, 1.06)), (0.7, (0.6, 0.8))):
        draws = np.random.default_rng([seed, 1])
        simulated = simulated_design(design, HCPYA, 20, draws, rho)
        fits = [
            accuracy(
                simulated, *simulated.groups, it=it, n_train=200, n_outer=5, n_inner=5
            )[0]
            for it in range(3)
        ]
        z = np.mean(fits, axis=0)
        means = group_accuracies(z)
        share = float(means["other"] / means["own"])
        gap = z[1, 1].mean() - z[0, 0].mean()
        print(f"maps that correlate at {rho}: share kept {share:.2f}, gap {gap:.2f}")
        if not limits[0] < share < limits[1] or gap < 0.03:
            raise AssertionError(f"the share of accuracy kept is {share:.2f}")
    print("OK")
