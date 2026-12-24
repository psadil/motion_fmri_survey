"""Head motion from fMRIPrep's head-motion transforms.

fMRIPrep computes a run's motion parameters from its *_desc-hmc_xfm.txt (one ITK
affine per volume) and *_desc-hmc_boldref.nii.gz (the image they are relative to).
parameters() are MCFLIRT's, which fMRIPrep also gives from version 25.2.7. The
version that processed SpaceTop and the ABCC (25.1.4) computed them from the
transposed rotations instead, as parameters_25_1() does for the comparison with
those datasets' motion files (check.py). ABCC does not release its confounds.
"""

from typing import NamedTuple

import nibabel as nib
import numpy as np
from scipy import ndimage
from scipy.spatial.transform import Rotation

LPS = np.diag([-1.0, -1.0, 1.0, 1.0])
RMSD_RADIUS = 80.0


class Reference(NamedTuple):
    """A boldref's geometry, and its centre of gravity (scaled mm) as FSL and
    as fMRIPrep 25.1.4 (cog_25_1) compute it."""

    affine: np.ndarray
    shape: tuple[int, ...]
    zooms: np.ndarray
    cog: np.ndarray
    cog_25_1: np.ndarray


def read_transforms(path: str) -> np.ndarray:
    """The affines of an ITK transform file, boldref to volume, in RAS."""
    parameters, fixed = [], []
    with open(path) as f:
        for line in f:
            key, _, values = line.partition(":")
            if key == "Parameters":
                parameters.append(values.split())
            elif key == "FixedParameters":
                fixed.append(values.split())
    # In single precision, as nitransforms reads them for fMRIPrep
    p = np.array(parameters, dtype=float).astype(np.float32).astype(float)
    center = np.array(fixed, dtype=float).astype(np.float32).astype(float)
    m = np.tile(np.eye(4), (len(p), 1, 1))
    m[:, :3, :3] = p[:, :9].reshape(-1, 3, 3)
    m[:, :3, 3] = p[:, 9:] + center - np.einsum("tij,tj->ti", m[:, :3, :3], center)
    return LPS @ m @ LPS


def read_reference(path: str) -> Reference:
    img = nib.load(path)
    zooms = np.asarray(img.header.get_zooms()[:3], dtype=float)
    data = np.asanyarray(img.dataobj)
    # FSL reverses the first axis of images with a positive determinant, and
    # weights each voxel by its value above the image's minimum.
    oriented = data[::-1] if np.linalg.det(img.affine) > 0 else data
    weights = oriented.astype(float) - float(oriented.min())
    return Reference(
        affine=img.affine,
        shape=img.shape[:3],
        zooms=zooms,
        cog=zooms * ndimage.center_of_mass(weights),
        cog_25_1=zooms * ndimage.center_of_mass(data),
    )


def to_fsl(ras: np.ndarray, ref: Reference) -> np.ndarray:
    """The transforms as FLIRT matrices (volume to boldref, scaled mm)."""
    size = np.sqrt((ref.affine[:3, :3] ** 2).sum(axis=0))
    scaled = np.diag([*size, 1.0])
    if np.linalg.det(ref.affine) > 0:
        flip = np.eye(4)
        flip[0, 0], flip[0, 3] = -1, (ref.shape[0] - 1) * size[0]
        scaled = flip @ scaled
    world_to_fsl = scaled @ np.linalg.inv(ref.affine)
    return np.linalg.inv(world_to_fsl @ ras @ np.linalg.inv(world_to_fsl))


def parameters(fsl: np.ndarray, ref: Reference) -> np.ndarray:
    """Translations (mm) and rotations (radians) along and about x, y and z,
    about the boldref's centre of gravity."""
    m, b = fsl[:, :3, :3], fsl[:, :3, 3]
    return np.hstack(
        [m @ ref.cog + b - ref.cog, -Rotation.from_matrix(m).as_euler("XYZ")]
    )


def parameters_25_1(fsl: np.ndarray, ref: Reference) -> np.ndarray:
    """The parameters as fMRIPrep 25.1.4 computes them."""
    mt, b = fsl[:, :3, :3].transpose(0, 2, 1), fsl[:, :3, 3]
    return np.hstack(
        [b - mt @ ref.cog_25_1 + ref.cog_25_1, Rotation.from_matrix(mt).as_euler("XYZ")]
    )


def rmsd(fsl: np.ndarray, ref: Reference) -> np.ndarray:
    """Each volume's root-mean-square displacement (mm) from the previous one,
    over a sphere about the image's centre; NaN for the first volume."""
    center = 0.5 * (np.array(ref.shape) - 1) * ref.zooms
    diff = fsl[1:] @ np.linalg.inv(fsl[:-1]) - np.eye(4)
    m = diff[:, :3, :3]
    t = diff[:, :3, 3] + m @ center
    rotation = (m**2).sum((1, 2)) * RMSD_RADIUS**2 / 5
    return np.r_[np.nan, np.sqrt((t**2).sum(1) + rotation)]
