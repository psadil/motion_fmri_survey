"""Predict HCPYA phenotypes from resting-state connectivity in motion groups.

Fits fractional ridge regression from functional connectivity (FC) to the 18
HCPYA phenotypes, separately for the low- and high-motion groups defined in
data/model_pool.parquet (target `model_pool_parquet` in _targets.R). Results
feed fig-performance and the phenotype-spread analysis in index.qmd.

Adapted from lrr.py in psadil/cost-of-motion so that the procedure follows
Ooi et al. (2025, Nature), as released in the CBIG repository under
stable_projects/predict_phenotypes/Ooi2024_ME:

- Training-set size (prediction/LRR/HCP/CBIG_ME_HCP_LRR_fr.m, "run for each
  subsample"): for a training-set size N, floor(N / 9) participants are drawn
  from each of the 9 training folds, plus one more from each of the first
  N mod 9 folds, so models train on N participants. The cost-of-motion script
  drew N // 9 participants once from the pooled training folds, so its models
  trained on N / 9 participants.
- Covariates (utilities/matlab/predictive_models/LRR_fracridge/
  CBIG_LRR_frac_workflow.m, step 1): age and sex are regressed from each
  phenotype within every outer fold, estimated on the training participants
  and applied to the test participants.
- Model (CBIG_LRR_frac_innerloop_cv.m and CBIG_LRR_frac_train_test.m):
  fractional ridge regression without an intercept, with the fraction for
  each phenotype chosen by 10-fold inner-loop cross-validation on predictive
  COD.
- Features: the lower triangle of the correlation matrix, as correlations (the
  cost-of-motion script used Fisher-z values), without normalization.
- Outer loop: 10 folds that keep families together, repeated for 50 splits.

Departures from Ooi et al.:
- No censoring, groups of 700, and training-set sizes 200-600.
- Fold balance. CBIG_cross_validation_data_split.m deals shuffled families
  round-robin into folds capped at ceil(n / 10) participants, which can leave
  a fold several participants short. With 700 participants, a short fold
  could not supply the 67 that a training set of 600 draws from it. Here,
  shuffled families are assigned largest first to the fold with the fewest
  participants, so folds differ by at most one family (in practice, all have
  70 participants).
- Inner folds. CBIG_LRR_frac_innerloop_cv.m splits the training participants
  into inner folds at random (rng(1); cvpartition), so an inner test
  participant's relatives are usually in the inner training set, which can
  favor weaker regularization. Here the inner folds also keep families
  together, using the same balanced split as the outer folds (seed 1).
- Adjustments in the inner loop. CBIG_LRR_frac_workflow.m regresses the
  covariates from the phenotypes once per outer fold, and
  CBIG_LRR_frac_innerloop_cv.m reuses those residuals, so each inner-test
  participant's phenotypes helped estimate the regression applied to them.
  Here every adjustment (the covariates regressed from the phenotypes and,
  with --feature-covariates, FD's slope removed from the features) is
  re-estimated on the training participants of every inner fold, as on those
  of every outer fold. Estimated once per outer fold, FD's slope leaves the
  adjusted features of the outer training set summing to zero when weighted
  by centered FD, so an inner-test participant's features are partly
  determined by the inner-training participants'. That understated the
  inner-loop accuracy of weakly regularized fits and pushed the choice
  toward smaller fractions. For age and sex, the effect was negligible.
- Fractions. Ooi et al. searched 0.05 to 1 in steps of 0.05. The grid here
  adds 0.001, 0.002, 0.005, 0.01, 0.02, 0.03, and 0.04, so that the choice
  is not held at 0.05 for weakly predicted phenotypes.
- Baseline. Each (residualized) phenotype is also predicted from mean
  framewise displacement (FD) alone, fit by least squares on the same
  training participants (r_fd and predictive_cod_fd). When FD is regressed
  from the phenotypes (--covariates below), the baseline has nothing left to
  predict, and its columns are null.

Implementation. The models are built from scikit-learn estimators, so that
every quantity estimated from data (covariate weights, FD slopes, ridge
weights, and fractions) is estimated in fit() from the training rows it is
given. Cross-validation clones the whole model and refits it, adjustments
included, on every training set, outer and inner.
- make_design() stacks one row per participant of a group: their row in the
  group's Gram matrix, mean FD, the covariates, and their row of the Gram
  matrix (Layout). Each participant's confounds thus travel with their row
  through scikit-learn's row indexing.
- GramFeatures returns the Gram matrix with respect to the training
  participants, after FD's slope is removed from the features if asked.
  FracRidgeGram fits fractional ridge from it, for every fraction at once
  (see "Computation").
- ResidualizedTarget regresses the covariates from the phenotypes on the
  training rows and fits its regressor (a Pipeline of the two above) to the
  residuals. Predictions are of the residualized phenotypes, the scale on
  which CBIG scores models, and transform_target() residualizes test
  participants' phenotypes with the training weights.
- FracSelectCV is the inner loop. For each split of BalancedGroupKFold, it
  fits a clone of the model to the inner-training rows and scores every
  fraction on the inner-test rows. It then picks each phenotype's fraction
  and refits on all its rows.
- OuterSplits gives the outer folds and the training subsample drawn from
  them, and fit_split() fits a clone of FracSelectCV to each.

Computation. Fractional ridge is computed from the participant x participant
Gram matrix K = X X' instead of an SVD of X. When there are fewer participants
than edges, the eigenvectors of K and the square roots of its eigenvalues are
the left singular vectors U and singular values s of X. These are all that
fracridge (Rokem & Kay, 2020; version 3.0) needs to find the penalty alpha
that gives each fraction, and predictions for new participants are
K_new,train U diag(1 / (s^2 + alpha)) U' y. The Gram matrix of the whole pool
is computed once per scan length, so each fit costs an eigendecomposition of
an N x N matrix instead of an SVD of an N x 87,571 matrix. `--check`
confirms on simulated data that the models' predictions match
fracridge.fracridge, with and without the adjustment of the features for FD;
that the inner loop matches fracridge fit to features and phenotypes adjusted
on each inner-training set; and that a model's predictions do not depend on
the connectivity or phenotypes of participants outside its training set.

Motion adjustments. Two options adjust the models for mean FD, the variable
that defines the motion groups. Like the adjustment for age and sex, each is
estimated on the training participants of every fit, outer and inner, and
applied to its test participants.
- `--covariates age sex fd` regresses FD from each phenotype, along with age
  and sex.
- `--feature-covariates fd` removes from each connectivity edge its
  least-squares slope on FD. Only the slope is removed, so each edge keeps
  its mean over the training participants. The model has no intercept and
  its features are not centered, so removing the means as well would change
  the model in a second way. With v the training participants' FD minus its
  mean and P = I - v v' / v'v, the adjusted training features are P X, so
  remove_fd_from_gram() updates the Gram matrices without forming X. P K P
  has an exact zero eigenvalue along v, which rounding makes slightly
  positive. Treated as real, it would dominate the norm that the fractions
  are taken of, so fracridge_fit() drops eigenvalues below
  n x machine epsilon x the largest, as fracridge.fracridge drops the
  corresponding singular value of P X. The `rank` column counts the
  directions each outer fit kept: n_train, or n_train - 1 with this option.
Each file records its settings (columns covariates, feature_covariates,
fracs, and adjust_within). Outputs with other than the default settings must
go to other folders (--dst and --predictions), because R/cost.R reads every
file under data/performance and data/predictions. A run refuses to add to
files written with other settings, including files written before the grid
of fractions was extended and the adjustments were re-estimated in the inner
loop (fracs "0.05-1", adjust_within "outer").

Each array task fits one scan length: both groups, 50 splits, all phenotypes
and training-set sizes. Run from the repository root:

    pixi run -e models python tools/lrr.py --check
    pixi run -e models python tools/lrr.py --n-tasks
    pixi run -e models python tools/lrr.py 0
    # FD regressed from the phenotypes, at 58 min and N = 600 only
    pixi run -e models python tools/lrr.py 0 --lengths 3480 --nsubs 600 \\
        --covariates age sex fd \\
        --dst data/performance-fd --predictions data/predictions-fd
"""

import argparse
import logging
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl
from sklearn.base import (
    BaseEstimator,
    MetaEstimatorMixin,
    MultiOutputMixin,
    RegressorMixin,
    TransformerMixin,
    clone,
)
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import BaseCrossValidator
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import FunctionTransformer
from sklearn.utils.validation import check_is_fitted

logging.basicConfig(
    format="%(asctime)s | %(levelname)-8s | %(message)s", level=logging.INFO
)

# Ooi et al.'s fractions (0.05 to 1 in steps of 0.05) and smaller ones
FRACS = np.concatenate(
    [
        [0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.04],
        np.round(np.arange(0.05, 1.0001, 0.05), 2),
    ]
)
NSUBS = [200, 300, 400, 500, 600]
LENGTHS = list(range(120, 3481, 120))  # seconds of data, 2 to 58 min
N_ITER = 50
MEASURE_PREFIX = "y_"
POOL_COLUMNS = ["sub", "family", "age", "sex", "fd", "in_low", "in_high"]
# Covariates regressed from the phenotypes, in the order of the design matrix's
# columns (after the intercept), and those whose slopes can be removed from the
# features. See "Motion adjustments" above.
COVARIATES = ("age", "sex", "fd")
DEFAULT_COVARIATES = ("age", "sex")
FEATURE_COVARIATES = ("fd",)

# Grid of penalties searched for each fraction, as in fracridge 3.0
# (fracridge/fracridge.py)
BIG_BIAS = 10e3
SMALL_BIAS = 10e-3
BIAS_STEP = 0.2
TOL = 1e-10


def colwise_corr(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    a = a - a.mean(axis=0)
    b = b - b.mean(axis=0)
    return (a * b).sum(axis=0) / np.sqrt((a**2).sum(axis=0) * (b**2).sum(axis=0))


def predictive_cod(
    y_test: np.ndarray, y_pred: np.ndarray, y_train_mean: np.ndarray
) -> np.ndarray:
    """1 - ||y_pred - y_test||^2 / ||mean(y_train) - y_test||^2, per column.

    Same definition as CBIG_compute_prediction_acc_and_loss.m. Sums over the
    first axis, so y_pred may carry extra axes (e.g., fractions).
    """
    ss_res = ((y_pred - y_test) ** 2).sum(axis=0)
    ss_tot = ((y_test - y_train_mean) ** 2).sum(axis=0)
    return 1 - ss_res / ss_tot


def coefficient_of_determination(y_test: np.ndarray, y_pred: np.ndarray):
    ss_res = ((y_pred - y_test) ** 2).sum(axis=0)
    ss_tot = ((y_test - y_test.mean(axis=0)) ** 2).sum(axis=0)
    return 1 - ss_res / ss_tot


# --- fractional ridge from a Gram matrix --------------------------------------


def frac_alphas(s: np.ndarray, ols_coef: np.ndarray, fracs: np.ndarray) -> np.ndarray:
    """Penalty that shrinks each target's coefficients to each fraction.

    Port of the search in fracridge.fracridge (3.0). `s` are the singular
    values of X in descending order and `ols_coef` the OLS coefficients in the
    rotated space (U' y / s, zero where s < TOL), with shape (r, b). Returns
    alphas with shape (f, b).
    """
    val1 = BIG_BIAS * s[0] ** 2
    val2 = SMALL_BIAS * s[-1] ** 2
    val2 = SMALL_BIAS if val2 == 0 else val2
    alphagrid = np.concatenate(
        [
            np.array([0]),
            10 ** np.arange(np.floor(np.log10(val2)), np.ceil(np.log10(val1)), BIAS_STEP),
        ]
    )
    seltsq = s**2
    with np.errstate(invalid="ignore", divide="ignore"):
        sclg = seltsq / (seltsq + alphagrid[:, None])
    sclg[:, s < TOL] = 0  # their OLS coefficients are 0; fracridge would give NaN
    newlen = np.sqrt(sclg**2 @ ols_coef**2)  # (grid, b)
    newlen = newlen / newlen[0]
    log_grid = np.log(1 + alphagrid)[::-1]
    alphas = np.empty((len(fracs), ols_coef.shape[1]))
    for b in range(ols_coef.shape[1]):
        alphas[:, b] = np.exp(np.interp(fracs, newlen[::-1, b], log_grid)) - 1
    return alphas


def fracridge_fit(
    K_train: np.ndarray, y_train: np.ndarray, fracs: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    """Fractional ridge (no intercept) for every fraction and target.

    Equals fracridge(X_train, y_train, fracs) when X_train has fewer rows
    than columns, with K_train = X_train X_train'. Returns the eigenvectors U
    (n_train, r) and weights (r, f, b) that give predictions for new
    participants as (K_new,train @ U) @ weights, the penalties (f, b), and the
    number of directions (singular vectors) used.

    Eigenvalues below n x machine epsilon x the largest are rounding error
    and are dropped, as for the zero eigenvalue that remove_fd_from_gram()
    creates. The Gram matrices of the unadjusted features have none.
    """
    lam, U = np.linalg.eigh(K_train)
    lam, U = lam[::-1], U[:, ::-1]
    keep = lam > lam[0] * len(lam) * np.finfo(lam.dtype).eps
    if not keep.all():
        lam, U = lam[keep], U[:, keep]
    s = np.sqrt(np.clip(lam, 0, None))
    good = s >= TOL
    ynew = U.T @ y_train  # (r, b)
    ols_coef = np.zeros_like(ynew)
    ols_coef[good] = ynew[good] / s[good, None]
    alphas = frac_alphas(s, ols_coef, fracs)

    weights = np.zeros((len(s), len(fracs), y_train.shape[1]))
    weights[good] = ynew[good, None, :] / (s[good, None, None] ** 2 + alphas[None])
    return U, weights, alphas, int(good.sum())


def remove_fd_from_gram(
    K_train: np.ndarray, K_test: np.ndarray, fd_train: np.ndarray, fd_test: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Gram matrices after FD's slope is removed from every feature.

    Each feature's least-squares slope on FD, b = X_train' v / v'v, is
    estimated on the training participants, where v is their FD minus its
    mean. Subtracting b x (FD - that mean) from every participant's features
    keeps each feature's training mean. The training features become P X_train,
    with P = I - v v' / v'v, and the test features X_test - w b', with w the
    test participants' FD minus the training mean. So the Gram matrices
    become P K_train P and (K_test - w v' K_train / v'v) P, rank-one updates
    that need only K_train v.
    """
    v = fd_train - fd_train.mean()
    w = fd_test - fd_train.mean()
    vv = v @ v
    Kv = K_train @ v
    B = np.outer(v, Kv) / vv
    # B + B' and v v' are exactly symmetric, so the result is too
    K_train = K_train - (B + B.T) + (v @ Kv / vv**2) * np.outer(v, v)
    A = K_test - np.outer(w, Kv) / vv
    return K_train, A - np.outer(A @ v, v) / vv


# --- data ---------------------------------------------------------------------


def load_pool(pool_src: Path) -> pl.DataFrame:
    pool = pl.read_parquet(pool_src)
    missing = set(POOL_COLUMNS) - set(pool.columns)
    if missing:
        raise ValueError(f"{pool_src} lacks columns {sorted(missing)}")
    if not any(c.startswith(MEASURE_PREFIX) for c in pool.columns):
        raise ValueError(f"{pool_src} has no {MEASURE_PREFIX}* phenotype columns")
    pool = (
        pool.with_columns(pl.col("sub").cast(pl.Int64))
        .filter(pl.col("in_low") | pl.col("in_high"))
        .sort("sub")
    )
    if pool.get_column("sub").is_duplicated().any():
        raise ValueError(f"{pool_src} has duplicated participants")
    if pool.null_count().to_numpy().any():
        raise ValueError(f"{pool_src} has missing values")
    return pool


def covariate_matrix(pool: pl.DataFrame, covariates) -> np.ndarray:
    """Intercept, then the chosen covariates in the order of COVARIATES.

    Sex is coded 1 for M. With DEFAULT_COVARIATES, this is the matrix of the
    main analysis.
    """
    unknown = set(covariates) - set(COVARIATES)
    if unknown:
        raise ValueError(f"unknown covariates {sorted(unknown)}")
    columns = [np.ones(pool.height)]
    for name in COVARIATES:
        if name in covariates:
            column = pool.get_column(name)
            columns.append(
                (column == "M" if name == "sex" else column)
                .to_numpy()
                .astype(np.float64)
            )
    return np.column_stack(columns)


def covariate_label(covariates) -> str:
    """How a set of covariates is recorded in the outputs, e.g. "age+sex"."""
    return "+".join(c for c in COVARIATES if c in covariates) or "none"


FRACS_LABEL = f"{FRACS[0]:g}-{FRACS[-1]:g}"
ADJUST_WITHIN = "outer+inner"
# Settings recorded in each output file, with the main analysis's values
SETTING_DEFAULTS = {
    "covariates": covariate_label(DEFAULT_COVARIATES),
    "feature_covariates": covariate_label(()),
    "fracs": FRACS_LABEL,
    "adjust_within": ADJUST_WITHIN,
}
# Files written before a setting existed lack its column. They used the default
# covariates, the fractions 0.05 to 1, and adjustments estimated once per outer
# training set and reused in the inner loop.
LEGACY_SETTINGS = {
    "covariates": SETTING_DEFAULTS["covariates"],
    "feature_covariates": SETTING_DEFAULTS["feature_covariates"],
    "fracs": "0.05-1",
    "adjust_within": "outer",
}


def read_settings(path: Path, names: list[str]) -> list[dict]:
    """Distinct values of the settings columns `names` in an output file."""
    schema = pl.read_parquet_schema(path)
    return (
        pl.scan_parquet(path)
        .select(
            pl.col(n) if n in schema else pl.lit(LEGACY_SETTINGS[n]).alias(n)
            for n in names
        )
        .unique()
        .collect()
        .to_dicts()
    )


def load_fc(fc_src: Path, subs: np.ndarray, length: int) -> np.ndarray:
    """Participants x edges matrix of correlations, rows in the order of `subs`.

    Reads the files written by tools/make_hcp_fc.py
    (<fc_src>/sub=<sub>/length=<length>/data.parquet, columns edge and value).
    """
    paths = [fc_src / f"sub={sub}" / f"length={length}" / "data.parquet" for sub in subs]
    missing = [int(sub) for sub, path in zip(subs, paths) if not path.exists()]
    if missing:
        raise FileNotFoundError(
            f"No FC at length={length} for {len(missing)} participants: {missing}"
        )
    edges, X = None, None
    for i, path in enumerate(paths):
        fc = pl.read_parquet(path, columns=["edge", "value"]).sort("edge")
        if edges is None:
            edges = fc.get_column("edge")
            X = np.empty((len(subs), len(edges)))
        elif not fc.get_column("edge").equals(edges):
            raise ValueError(f"{path} does not have the same edges as {paths[0]}")
        X[i] = fc.get_column("value").to_numpy()
    bad = [int(sub) for sub, ok in zip(subs, np.isfinite(X).all(axis=1)) if not ok]
    if bad:
        raise ValueError(f"Non-finite FC at length={length} for participants {bad}")
    return X


# --- cross-validation ---------------------------------------------------------


def family_folds(families: np.ndarray, n_folds: int, seed: int) -> np.ndarray:
    """Fold for each participant; families stay together and folds stay balanced.

    Families are shuffled, then assigned largest first to the fold with the
    fewest participants. Used for both the outer and the inner folds.
    """
    rng = np.random.default_rng(seed)
    _, family, size = np.unique(families, return_inverse=True, return_counts=True)
    order = rng.permutation(len(size))
    order = order[np.argsort(-size[order], kind="stable")]
    fold_of_family = np.empty(len(size), dtype=np.int64)
    fold_size = np.zeros(n_folds, dtype=np.int64)
    for f in order:
        k = int(np.argmin(fold_size))
        fold_of_family[f] = k
        fold_size[k] += size[f]
    return fold_of_family[family.ravel()]


def subsample_training(
    folds: np.ndarray, test_fold: int, nsub: int, rng: np.random.Generator
) -> np.ndarray:
    """Draw nsub training participants as in CBIG_ME_HCP_LRR_fr.m.

    floor(nsub / (k - 1)) participants come from each training fold, and one
    more from each of the first nsub mod (k - 1) training folds. As in Ooi et
    al., a fold with too few participants contributes all of them (the
    shortfall is logged and visible in n_train).
    """
    train_folds = [f for f in np.unique(folds) if f != test_fold]
    size, extras = divmod(nsub, len(train_folds))
    chosen = []
    for j, f in enumerate(train_folds):
        idx = np.flatnonzero(folds == f)
        m = size + (1 if j < extras else 0)
        if m > len(idx):
            logging.warning(f"fold {f} has {len(idx)} participants, {m} requested")
            chosen.append(idx)
        else:
            chosen.append(rng.choice(idx, size=m, replace=False))
    return np.sort(np.concatenate(chosen))


class BalancedGroupKFold(BaseCrossValidator):
    """K folds that keep groups (families) together and balance participants.

    The folds of family_folds(groups, n_splits, random_state). Unlike
    GroupKFold(shuffle=True), which deals equal numbers of groups into the
    folds, this balances the number of participants.
    """

    __metadata_request__split = {"groups": True}

    def __init__(self, n_splits: int = 10, random_state: int | None = None):
        self.n_splits = n_splits
        self.random_state = random_state

    def get_n_splits(self, X=None, y=None, groups=None) -> int:
        return self.n_splits

    def _iter_test_indices(self, X=None, y=None, groups=None):
        if groups is None:
            raise ValueError("BalancedGroupKFold needs groups")
        folds = family_folds(np.asarray(groups), self.n_splits, self.random_state)
        for k in range(self.n_splits):
            yield np.flatnonzero(folds == k)


class OuterSplits(BaseCrossValidator):
    """Outer folds with training sets of n_train participants.

    Test fold k is fold k of BalancedGroupKFold(n_splits, random_state). Its
    training set is drawn from the other folds by subsample_training(), with
    a generator seeded by (random_state, n_train, k), as in
    CBIG_ME_HCP_LRR_fr.m.
    """

    __metadata_request__split = {"groups": True}

    def __init__(self, n_splits: int, n_train: int, random_state: int):
        self.n_splits = n_splits
        self.n_train = n_train
        self.random_state = random_state

    def get_n_splits(self, X=None, y=None, groups=None) -> int:
        return self.n_splits

    def split(self, X, y=None, groups=None):
        if groups is None:
            raise ValueError("OuterSplits needs groups")
        folds = family_folds(np.asarray(groups), self.n_splits, self.random_state)
        for k in range(self.n_splits):
            rng = np.random.default_rng([self.random_state, self.n_train, k])
            train = subsample_training(folds, k, self.n_train, rng)
            yield train, np.flatnonzero(folds == k)


def residualize(
    y: np.ndarray, covariates: np.ndarray, train_idx: np.ndarray, test_idx: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Regress covariates (with intercept) from y on training rows; apply to both.

    The explicit form of ResidualizedTarget, used by --check.
    """
    beta, *_ = np.linalg.lstsq(covariates[train_idx], y[train_idx], rcond=None)
    return (
        y[train_idx] - covariates[train_idx] @ beta,
        y[test_idx] - covariates[test_idx] @ beta,
    )


# --- models -------------------------------------------------------------------


@dataclass(frozen=True)
class Layout:
    """Columns of the design X that make_design() stacks, one row per participant.

    `index`: the participant's row in the group's Gram matrix; `fd`: mean FD;
    `covariates`: the covariates regressed from the phenotypes (the design
    matrix of covariate_matrix() without its intercept); from `gram` on: the
    participant's row of the Gram matrix, one column per participant of the
    group. Columns are read with np.take, which returns C-ordered arrays, so
    that results match the explicit computations to the bit.
    """

    n_covariates: int
    index: int = 0
    fd: int = 1

    @property
    def covariates(self) -> list[int]:
        return list(range(2, 2 + self.n_covariates))

    @property
    def gram(self) -> int:
        return 2 + self.n_covariates


def make_design(
    K: np.ndarray, covariates: np.ndarray, fd: np.ndarray
) -> tuple[np.ndarray, Layout]:
    """Design X for one group's participants, and its Layout.

    K is the group's Gram matrix and `covariates` a design matrix whose first
    column is the intercept (covariate_matrix()).
    """
    layout = Layout(n_covariates=covariates.shape[1] - 1)
    X = np.column_stack([np.arange(len(K)), fd, covariates[:, 1:], K])
    return X, layout


class GramFeatures(TransformerMixin, BaseEstimator, auto_wrap_output_keys=None):
    """Gram matrix with respect to the training participants.

    fit() records which participants (rows of the group's Gram matrix) the
    training rows are, and transform() returns, for any rows, their inner
    products with those participants: the precomputed kernel that
    FracRidgeGram takes. Only those columns of the Gram matrix are read, so
    the connectivity of participants outside the training set is never used.
    With `remove_fd`, FD's least-squares slope, estimated on the training
    participants, is first removed from every feature (remove_fd_from_gram()).
    """

    def __init__(self, layout: Layout, remove_fd: bool = False):
        self.layout = layout
        self.remove_fd = remove_fd

    def _gram(self, X: np.ndarray) -> np.ndarray:
        return np.take(X, self.layout.gram + self.train_, axis=1)

    def fit(self, X: np.ndarray, y=None):
        self.fit_transform(X)
        return self

    def fit_transform(self, X: np.ndarray, y=None) -> np.ndarray:
        self.train_ = X[:, self.layout.index].astype(np.intp)
        K = self._gram(X)
        if not self.remove_fd:
            return K
        self.K_train_ = K
        self.fd_train_ = X[:, self.layout.fd]
        # The training block, from the exactly symmetric formula
        K, _ = remove_fd_from_gram(K, K[:0], self.fd_train_, self.fd_train_[:0])
        return K

    def transform(self, X: np.ndarray) -> np.ndarray:
        check_is_fitted(self, "train_")
        K = self._gram(X)
        if not self.remove_fd:
            return K
        _, K = remove_fd_from_gram(
            self.K_train_, K, self.fd_train_, X[:, self.layout.fd]
        )
        return K


class FracRidgeGram(MultiOutputMixin, RegressorMixin, BaseEstimator):
    """Fractional ridge regression (no intercept) from a precomputed Gram matrix.

    fit(K, y) takes the training participants' Gram matrix (n_train x
    n_train) and predict(K) the inner products of other participants with
    them (n x n_train), as KernelRidge(kernel="precomputed") does. Every
    fraction in `fracs` (default FRACS) is fit at once (fracridge_fit()), so
    predict() returns (n, f, b), as fracridge.FracRidgeRegressor does with
    several fractions. y must be 2-D (participants x phenotypes).
    """

    def __init__(self, fracs=None):
        self.fracs = fracs

    def __sklearn_tags__(self):
        tags = super().__sklearn_tags__()
        tags.input_tags.pairwise = True
        return tags

    def fit(self, K: np.ndarray, y: np.ndarray):
        if y.ndim != 2:
            raise ValueError("y must be participants x phenotypes")
        self.fracs_ = FRACS if self.fracs is None else np.asarray(self.fracs)
        self.U_, self.weights_, self.alpha_, self.rank_ = fracridge_fit(
            K, y, self.fracs_
        )
        return self

    def predict(self, K: np.ndarray) -> np.ndarray:
        check_is_fitted(self, "weights_")
        r, f, b = self.weights_.shape
        pred = (K @ self.U_) @ self.weights_.reshape(r, -1)
        return pred.reshape(K.shape[0], f, b)


class ResidualizedTarget(MetaEstimatorMixin, MultiOutputMixin, RegressorMixin, BaseEstimator):
    """Fit `regressor` to the phenotypes after the covariates are regressed out.

    The regression (an intercept and the covariate columns of X) is estimated
    on the training rows, as in residualize(). predict() returns predictions
    of the residualized phenotypes, the scale on which CBIG scores models, and
    transform_target() residualizes other participants' phenotypes with the
    training weights, so that the two can be compared. `train_mean_` is the
    training residuals' mean (zero up to rounding), the baseline of
    predictive COD.
    """

    def __init__(self, regressor, layout: Layout):
        self.regressor = regressor
        self.layout = layout

    def _design(self, X: np.ndarray) -> np.ndarray:
        covariates = np.take(X, self.layout.covariates, axis=1)
        return np.column_stack([np.ones(len(X)), covariates])

    def fit(self, X: np.ndarray, y: np.ndarray):
        design = self._design(X)
        self.beta_, *_ = np.linalg.lstsq(design, y, rcond=None)
        residuals = y - design @ self.beta_
        self.train_mean_ = residuals.mean(axis=0)
        self.regressor_ = clone(self.regressor).fit(X, residuals)
        return self

    def transform_target(self, X: np.ndarray, y: np.ndarray) -> np.ndarray:
        check_is_fitted(self, "beta_")
        return y - self._design(X) @ self.beta_

    def predict(self, X: np.ndarray) -> np.ndarray:
        check_is_fitted(self, "regressor_")
        return self.regressor_.predict(X)

    def score(self, X: np.ndarray, y: np.ndarray) -> float:
        """Mean predictive COD over phenotypes, on the residualized scale."""
        y_true = self.transform_target(X, y)
        return float(predictive_cod(y_true, self.predict(X), self.train_mean_).mean())


class FracSelectCV(MetaEstimatorMixin, MultiOutputMixin, RegressorMixin, BaseEstimator):
    """Choose each phenotype's fraction by inner-loop cross-validation.

    `estimator` is a ResidualizedTarget around a Pipeline that ends in
    FracRidgeGram (make_model()), so it predicts every fraction. For each
    split of `cv`, a clone of the whole estimator, adjustments included, is
    fit to the inner-training rows and scored by predictive COD on the
    inner-test rows, whose phenotypes are residualized with that clone's
    weights. The fraction with the best mean score over the splits is chosen
    for each phenotype, as RidgeCV(alpha_per_target=True) chooses penalties,
    and the estimator is refit on all rows. `cv_cod_` holds the mean scores
    (fractions x phenotypes).
    """

    def __init__(self, estimator, cv):
        self.estimator = estimator
        self.cv = cv

    def fit(self, X: np.ndarray, y: np.ndarray, groups=None):
        cod = []
        for train, test in self.cv.split(X, y, groups):
            fold = clone(self.estimator).fit(X[train], y[train])
            y_test = fold.transform_target(X[test], y[test])
            cod.append(
                predictive_cod(y_test[:, None, :], fold.predict(X[test]), fold.train_mean_)
            )
        self.cv_cod_ = np.mean(cod, axis=0)
        self.best_index_ = self.cv_cod_.argmax(axis=0)
        self.estimator_ = clone(self.estimator).fit(X, y)
        ridge = self.estimator_.regressor_[-1]
        targets = np.arange(y.shape[1])
        self.frac_ = ridge.fracs_[self.best_index_]
        self.alpha_ = ridge.alpha_[self.best_index_, targets]
        self.rank_ = ridge.rank_
        self.train_mean_ = self.estimator_.train_mean_
        return self

    def transform_target(self, X: np.ndarray, y: np.ndarray) -> np.ndarray:
        check_is_fitted(self, "estimator_")
        return self.estimator_.transform_target(X, y)

    def predict(self, X: np.ndarray) -> np.ndarray:
        check_is_fitted(self, "estimator_")
        pred = self.estimator_.predict(X)
        return pred[:, self.best_index_, np.arange(pred.shape[2])]

    def score(self, X: np.ndarray, y: np.ndarray) -> float:
        """Mean predictive COD over phenotypes, on the residualized scale."""
        y_true = self.transform_target(X, y)
        return float(predictive_cod(y_true, self.predict(X), self.train_mean_).mean())


def make_model(layout: Layout, fd_features: bool = False, fracs=None) -> ResidualizedTarget:
    """Fractional ridge on the training participants' Gram matrix, for every
    fraction, with the covariates regressed from the phenotypes and, with
    `fd_features`, FD's slope removed from the features."""
    return ResidualizedTarget(
        Pipeline(
            [
                ("gram", GramFeatures(layout, remove_fd=fd_features)),
                ("ridge", FracRidgeGram(fracs)),
            ]
        ),
        layout,
    )


def make_fd_baseline(layout: Layout) -> ResidualizedTarget:
    """The phenotypes, residualized as for the model, predicted from mean FD
    alone by least squares."""
    fd_column = FunctionTransformer(np.take, kw_args={"indices": [layout.fd], "axis": 1})
    return ResidualizedTarget(
        Pipeline([("fd", fd_column), ("ols", LinearRegression())]), layout
    )


def fit_split(
    K: np.ndarray,
    y: np.ndarray,
    covariates: np.ndarray,
    fd: np.ndarray,
    families: np.ndarray,
    subs: np.ndarray,
    measures: list[str],
    it: int,
    nsubs: list[int],
    n_outer: int,
    n_inner: int,
    fd_baseline: bool = True,
    fd_features: bool = False,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Scores and test-set predictions for one group and one outer split.

    `K` is the group's Gram matrix and `covariates` the design matrix (with
    its intercept) regressed from the phenotypes. Without `fd_baseline` (for
    when it includes FD), the FD baseline's columns are null. With
    `fd_features`, FD's slope is removed from the features (GramFeatures).
    Every adjustment is estimated on the training participants of each fit,
    in the inner loop as in the outer.
    """
    X, layout = make_design(K, covariates, fd)
    model = FracSelectCV(
        make_model(layout, fd_features), cv=BalancedGroupKFold(n_inner, random_state=1)
    )
    baseline = make_fd_baseline(layout)
    scores, predictions = [], []
    for nsub in nsubs:
        outer = OuterSplits(n_outer, nsub, random_state=it)
        for k, (train, test) in enumerate(outer.split(X, y, families)):
            fitted = clone(model).fit(X[train], y[train], groups=families[train])
            y_test = fitted.transform_target(X[test], y[test])
            y_pred = fitted.predict(X[test])
            if fd_baseline:
                y_pred_fd = clone(baseline).fit(X[train], y[train]).predict(X[test])
            else:
                y_pred_fd = np.full_like(y_pred, np.nan)

            train_mean = fitted.train_mean_
            score = pl.DataFrame(
                {
                    "measure": measures,
                    "nsub": nsub,
                    "fold": k,
                    "r": colwise_corr(y_test, y_pred),
                    "predictive_cod": predictive_cod(y_test, y_pred, train_mean),
                    "r2": coefficient_of_determination(y_test, y_pred),
                    "frac": fitted.frac_,
                    "alpha": fitted.alpha_,
                    "n_train": len(train),
                    "rank": fitted.rank_,
                    "r_fd": colwise_corr(y_test, y_pred_fd),
                    "predictive_cod_fd": predictive_cod(y_test, y_pred_fd, train_mean),
                }
            )
            n_test = len(test)
            prediction = pl.DataFrame(
                {
                    "measure": np.repeat(measures, n_test),
                    "nsub": nsub,
                    "fold": k,
                    "sub": np.tile(subs[test], len(measures)),
                    "y_true": y_test.T.ravel(),
                    "y_pred": y_pred.T.ravel(),
                    "y_pred_fd": y_pred_fd.T.ravel(),
                }
            )
            if not fd_baseline:
                score = score.with_columns(
                    pl.col("r_fd", "predictive_cod_fd").fill_nan(None)
                )
                prediction = prediction.with_columns(pl.col("y_pred_fd").fill_nan(None))
            scores.append(score)
            predictions.append(prediction)
    return pl.concat(scores), pl.concat(predictions)


# --- checks -------------------------------------------------------------------


def check(seed: int = 0) -> None:
    """Check the models against fracridge.fracridge on simulated data.

    1. Each model's predictions and penalties against fracridge fit to
       features and phenotypes adjusted explicitly on the training rows, with
       and without FD's slope removed from the features.
    2. The inner loop's scores (FracSelectCV.cv_cod_) against the same,
       adjusted on each inner-training set: with age and sex, with FD among
       the covariates, and with FD removed from the features.
    3. Predictions do not change when the connectivity (Gram columns) and
       phenotypes of the participants outside the training set are NaN.
    4. Phenotypes residualized for FD are uncorrelated with it.
    """
    from fracridge import fracridge

    rng = np.random.default_rng(seed)
    n, n_train, p, b = 200, 150, 4000, 5
    train, test = np.arange(n_train), np.arange(n_train, n)
    families = rng.integers(0, 80, n)
    # Positive mean and shared structure, as in FC, and a part that varies
    # with FD
    fd = 0.15 + 0.05 * rng.standard_normal(n)
    X = 0.25 + 0.1 * rng.standard_normal((n, 1)) @ rng.standard_normal((1, p))
    X += 0.1 * rng.standard_normal(X.shape)
    X += np.outer(fd, 0.2 * rng.standard_normal(p))
    pool = pl.DataFrame(
        {"age": rng.uniform(22, 37, n), "sex": rng.choice(["F", "M"], n), "fd": fd}
    )
    design = covariate_matrix(pool, COVARIATES)
    y = X @ (0.01 * rng.standard_normal((p, b))) + rng.standard_normal((n, b))
    y += design[:, 1:] @ rng.standard_normal((design.shape[1] - 1, b))
    K = X @ X.T

    def reference(rows_train, rows_test, covariates, fd_features):
        """fracridge on features and phenotypes adjusted on rows_train."""
        y_train, y_test = residualize(
            y, covariate_matrix(pool, covariates), rows_train, rows_test
        )
        X_train, X_test = X[rows_train], X[rows_test]
        if fd_features:
            v = fd[rows_train] - fd[rows_train].mean()
            slope = v @ X_train / (v @ v)
            X_test = X_test - np.outer(fd[rows_test] - fd[rows_train].mean(), slope)
            X_train = X_train - np.outer(v, slope)
        coef, alphas = fracridge(X_train, y_train, fracs=FRACS, jit=False)
        return np.einsum("np,pfb->nfb", X_test, coef), alphas, y_train, y_test

    def report(label, error, tolerance):
        print(f"{label}: {error:.2e}")
        if not error <= tolerance:
            raise AssertionError(f"{label} is above {tolerance:g}")

    settings = [
        ("age and sex", DEFAULT_COVARIATES, False),
        ("FD among the covariates", COVARIATES, False),
        ("FD removed from features", DEFAULT_COVARIATES, True),
    ]
    for label, covariates, fd_features in settings:
        Xd, layout = make_design(K, covariate_matrix(pool, covariates), fd)
        # 1. One fit, all fractions
        model = make_model(layout, fd_features).fit(Xd[train], y[train])
        pred_ref, alphas_ref, _, y_test = reference(train, test, covariates, fd_features)
        ridge = model.regressor_[-1]
        pred = model.predict(Xd[test])
        report(
            f"{label}: max relative difference from fracridge in predictions",
            np.abs(pred - pred_ref).max() / np.abs(pred_ref).max(),
            1e-8,
        )
        report(
            f"{label}: in penalties",
            (np.abs(ridge.alpha_ - alphas_ref) / alphas_ref.clip(1e-12)).max(),
            1e-6,
        )
        report(
            f"{label}: in residualized test phenotypes",
            np.abs(model.transform_target(Xd[test], y[test]) - y_test).max(),
            1e-10,
        )
        if ridge.rank_ != n_train - fd_features:
            raise AssertionError(f"{label}: {ridge.rank_} directions")
        # 2. The inner loop, every adjustment estimated on each inner-training set
        selector = FracSelectCV(model, BalancedGroupKFold(10, random_state=1))
        selector.fit(Xd[train], y[train], groups=families[train])
        folds = family_folds(families[train], 10, seed=1)
        cod = []
        for k in range(10):
            inner_train, inner_test = train[folds != k], train[folds == k]
            pred_ref, _, y_train, y_test = reference(
                inner_train, inner_test, covariates, fd_features
            )
            cod.append(predictive_cod(y_test[:, None, :], pred_ref, y_train.mean(axis=0)))
        report(
            f"{label}: max difference in inner-loop COD",
            np.abs(selector.cv_cod_ - np.mean(cod, axis=0)).max(),
            1e-8,
        )

    # 3. No use of participants outside the training set
    Xd, layout = make_design(K, covariate_matrix(pool, DEFAULT_COVARIATES), fd)
    outside = np.setdiff1d(np.arange(n), train)
    Xp, yp = Xd.copy(), y.copy()
    Xp[:, layout.gram + outside] = np.nan
    yp[outside] = np.nan
    model = FracSelectCV(make_model(layout, True), BalancedGroupKFold(10, random_state=1))
    clean = clone(model).fit(Xd[train], y[train], groups=families[train])
    poisoned = clone(model).fit(Xp[train], yp[train], groups=families[train])
    same = np.array_equal(clean.predict(Xd[test]), poisoned.predict(Xp[test]))
    print(f"predictions unchanged by NaN outside the training set: {same}")
    if not same:
        raise AssertionError("the model reads data outside its training set")

    # 4. FD regressed from the phenotypes
    Xd, layout = make_design(K, design, fd)
    model = make_model(layout).fit(Xd[train], y[train])
    residuals = model.transform_target(Xd[train], y[train])
    report(
        "FD regressed from phenotypes: largest |correlation| with FD",
        np.abs(colwise_corr(np.tile(fd[train, None], b), residuals)).max(),
        1e-10,
    )
    print("OK")


# --- runs ---------------------------------------------------------------------


def write_atomic(frame: pl.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    frame.write_parquet(tmp)
    tmp.rename(path)


def run_length(
    length: int,
    groups: list[bool],
    iters: list[int],
    fc_src: Path,
    pool_src: Path,
    dst: Path,
    predictions_dst: Path,
    nsubs: list[int],
    n_outer: int,
    n_inner: int,
    overwrite: bool,
    covariates=DEFAULT_COVARIATES,
    feature_covariates=(),
) -> None:
    settings = {
        "covariates": covariate_label(covariates),
        "feature_covariates": covariate_label(feature_covariates),
        "fracs": FRACS_LABEL,
        "adjust_within": ADJUST_WITHIN,
    }

    def partition(low: bool, it: int) -> Path:
        return Path(f"low={low}") / f"length={length}" / f"iter={it}" / "data.parquet"

    def finished(low: bool, it: int) -> bool:
        path = dst / partition(low, it)
        if overwrite or not path.exists():
            return False
        written = read_settings(path, list(settings))
        if written != [settings]:
            raise ValueError(
                f"{path} was written with {written}, not {settings}: "
                "move it or choose another --dst"
            )
        return True

    todo = [(low, it) for low in groups for it in iters if not finished(low, it)]
    if not todo:
        logging.info(f"length={length}: all outputs exist ({settings})")
        return
    logging.info(f"length={length}: {len(todo)} splits to fit ({settings})")

    pool = load_pool(pool_src)
    subs = pool.get_column("sub").to_numpy()
    measure_cols = [c for c in pool.columns if c.startswith(MEASURE_PREFIX)]
    measures = [c.removeprefix(MEASURE_PREFIX) for c in measure_cols]
    y = pool.select(measure_cols).to_numpy().astype(np.float64)
    fd = pool.get_column("fd").to_numpy().astype(np.float64)
    design = covariate_matrix(pool, covariates)
    families = pool.get_column("family").cast(pl.Utf8).to_numpy()

    start = time.perf_counter()
    X = load_fc(fc_src, subs, length)
    logging.info(
        f"length={length}: loaded FC for {X.shape[0]} participants x "
        f"{X.shape[1]} edges ({time.perf_counter() - start:.0f} s)"
    )
    K = X @ X.T
    del X

    for low, it in todo:
        start = time.perf_counter()
        rows = np.flatnonzero(pool.get_column("in_low" if low else "in_high").to_numpy())
        scores, predictions = fit_split(
            K=K[np.ix_(rows, rows)],
            y=y[rows],
            covariates=design[rows],
            fd=fd[rows],
            families=families[rows],
            subs=subs[rows],
            measures=measures,
            it=it,
            nsubs=nsubs,
            n_outer=n_outer,
            n_inner=n_inner,
            fd_baseline="fd" not in covariates,
            fd_features="fd" in feature_covariates,
        )
        scores = scores.with_columns(**{k: pl.lit(v) for k, v in settings.items()})
        predictions = predictions.with_columns(
            **{k: pl.lit(v) for k, v in settings.items()}
        )
        # Predictions first: the performance file marks a finished split
        write_atomic(predictions, predictions_dst / partition(low, it))
        write_atomic(scores, dst / partition(low, it))

        summary = (
            scores.group_by("nsub")
            .agg(
                pl.col("n_train").min().alias("min_n_train"),
                pl.col("n_train").max().alias("max_n_train"),
                (pl.col("n_train") - pl.col("rank")).max().alias("max_dropped"),
                pl.col("frac").is_in([FRACS[0], FRACS[-1]]).mean().alias("frac_at_edge"),
                pl.col("r").mean().alias("mean_r"),
            )
            .sort("nsub")
        )
        logging.info(
            f"low={low} length={length} iter={it}: {len(rows)} participants "
            f"({time.perf_counter() - start:.0f} s)\n{summary}"
        )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n\n")[0],
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("task", type=int, nargs="?", help="index into --lengths")
    parser.add_argument("--n-tasks", action="store_true", help="print the number of tasks")
    parser.add_argument(
        "--check", action="store_true", help="compare with fracridge.fracridge and exit"
    )
    parser.add_argument("--fc", type=Path, default=Path("data/fc"))
    parser.add_argument("--pool", type=Path, default=Path("data/model_pool.parquet"))
    parser.add_argument("--dst", type=Path, default=Path("data/performance"))
    parser.add_argument("--predictions", type=Path, default=Path("data/predictions"))
    parser.add_argument("--lengths", type=int, nargs="+", default=LENGTHS)
    parser.add_argument("--iters", type=int, nargs="+", default=list(range(N_ITER)))
    parser.add_argument(
        "--groups", nargs="+", choices=["low", "high"], default=["low", "high"]
    )
    parser.add_argument("--nsubs", type=int, nargs="+", default=NSUBS)
    parser.add_argument("--outer-folds", type=int, default=10)
    parser.add_argument("--inner-folds", type=int, default=10)
    parser.add_argument(
        "--covariates",
        nargs="+",
        choices=COVARIATES,
        default=list(DEFAULT_COVARIATES),
        help="regressed from the phenotypes within each training set",
    )
    parser.add_argument(
        "--feature-covariates",
        nargs="*",
        choices=FEATURE_COVARIATES,
        default=[],
        help="slope removed from the features within each training set",
    )
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    if args.check:
        check()
        return
    if args.n_tasks:
        print(len(args.lengths))
        return
    if args.task is None:
        parser.error("task is required unless --n-tasks or --check is given")
    if (
        covariate_label(args.covariates) != SETTING_DEFAULTS["covariates"]
        or covariate_label(args.feature_covariates)
        != SETTING_DEFAULTS["feature_covariates"]
    ):
        for name in ("dst", "predictions"):
            main_dir = parser.get_default(name).resolve()
            if getattr(args, name).resolve().is_relative_to(main_dir):
                parser.error(
                    f"--{name} is within {parser.get_default(name)}, which is "
                    "read as the main analysis: choose another folder for "
                    "these covariates"
                )

    run_length(
        length=args.lengths[args.task],
        groups=[g == "low" for g in args.groups],
        iters=args.iters,
        fc_src=args.fc,
        pool_src=args.pool,
        dst=args.dst,
        predictions_dst=args.predictions,
        nsubs=args.nsubs,
        n_outer=args.outer_folds,
        n_inner=args.inner_folds,
        overwrite=args.overwrite,
        covariates=args.covariates,
        feature_covariates=args.feature_covariates,
    )


if __name__ == "__main__":
    main()
