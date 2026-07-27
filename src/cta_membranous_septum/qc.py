"""Candidate-aligned quality-control rendering."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import map_coordinates


def _ras_points(indices: np.ndarray, affine: np.ndarray) -> np.ndarray:
    homogeneous = np.column_stack((indices, np.ones(len(indices))))
    return (affine @ homogeneous.T).T[:, :3]


def save_longitudinal_qc(
    path: Path,
    ct: np.ndarray,
    heart: np.ndarray,
    sinuses: np.ndarray,
    candidate: np.ndarray,
    affine: np.ndarray,
    metadata: dict,
    *,
    myocardium_label: int = 1,
    lvot_label: int = 1,
    ncc_label: int = 4,
) -> None:
    """Render an oblique plane aligned with the candidate bridge."""

    ncc_endpoint = np.asarray(metadata["ncc_endpoint_ras_mm"], dtype=float)
    myocardium_endpoint = np.asarray(
        metadata["myocardium_endpoint_ras_mm"],
        dtype=float,
    )
    bridge = myocardium_endpoint - ncc_endpoint
    length = float(np.linalg.norm(bridge))
    longitudinal_axis = bridge / length

    lvot_indices = np.argwhere(sinuses == lvot_label)
    lvot_center = _ras_points(lvot_indices, affine).mean(axis=0)
    midpoint = (ncc_endpoint + myocardium_endpoint) / 2.0
    transverse_axis = lvot_center - midpoint
    transverse_axis -= (
        transverse_axis @ longitudinal_axis
    ) * longitudinal_axis
    if np.linalg.norm(transverse_axis) < 1e-6:
        transverse_axis = np.cross(
            longitudinal_axis,
            np.array([0.0, 0.0, 1.0]),
        )
    transverse_axis /= np.linalg.norm(transverse_axis)

    resolution = 0.20
    x = np.arange(-3.0, length + 3.0 + resolution, resolution)
    y = np.arange(-10.0, 10.0 + resolution, resolution)
    xx, yy = np.meshgrid(x, y)
    ras = (
        ncc_endpoint
        + xx[..., np.newaxis] * longitudinal_axis
        + yy[..., np.newaxis] * transverse_axis
    )
    flat_ras = ras.reshape(-1, 3)
    inverse_affine = np.linalg.inv(affine)
    ijk = (
        inverse_affine
        @ np.column_stack((flat_ras, np.ones(len(flat_ras)))).T
    )[:3]

    def sample(array: np.ndarray, order: int) -> np.ndarray:
        values = map_coordinates(
            array.astype(float),
            ijk,
            order=order,
            mode="constant",
            cval=0,
        )
        return values.reshape(xx.shape)

    ct_plane = sample(ct, 1)
    overlays = [
        (
            sample(heart == myocardium_label, 0) > 0.5,
            (1.0, 0.15, 0.15, 0.20),
        ),
        (
            sample(sinuses == lvot_label, 0) > 0.5,
            (1.0, 0.75, 0.05, 0.24),
        ),
        (
            sample(sinuses == ncc_label, 0) > 0.5,
            (0.0, 0.75, 1.0, 0.28),
        ),
        (sample(candidate, 0) > 0.5, (1.0, 0.0, 0.9, 0.95)),
    ]

    fig, ax = plt.subplots(figsize=(10, 6), constrained_layout=True)
    extent = [float(x.min()), float(x.max()), float(y.min()), float(y.max())]
    ax.imshow(
        ct_plane,
        cmap="gray",
        vmin=-200,
        vmax=800,
        origin="lower",
        extent=extent,
        aspect="equal",
    )
    for mask, rgba in overlays:
        canvas = np.zeros((*mask.shape, 4), dtype=float)
        canvas[mask] = rgba
        ax.imshow(canvas, origin="lower", extent=extent, aspect="equal")
    ax.axvline(0, color="deepskyblue", linestyle="--", linewidth=1)
    ax.axvline(length, color="red", linestyle="--", linewidth=1)
    ax.set_xlabel(
        f"NCC-to-myocardium direction (endpoint distance {length:.2f} mm)"
    )
    ax.set_ylabel("Transverse distance (mm)")
    ax.set_title(
        "Continuity QC: candidate magenta, NCC blue, "
        "LVOT yellow, myocardium red"
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180)
    plt.close(fig)
