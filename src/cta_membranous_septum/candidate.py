"""Geometry for an NCC-to-LV-myocardium candidate segmentation."""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np
from scipy.ndimage import binary_erosion, label
from scipy.spatial import cKDTree


@dataclass(frozen=True)
class CandidateConfig:
    """Labels and millimetre-scale constraints used by the generator."""

    myocardium_label: int = 1
    right_ventricle_label: int = 5
    lvot_label: int = 1
    right_coronary_cusp_label: int = 2
    non_coronary_cusp_label: int = 4
    corridor_radius_mm: float = 1.25
    contact_cap_mm: float = 0.25
    inferior_ncc_percentile: float = 10.0
    maximum_bridge_length_mm: float = 15.0
    crop_margin_mm: float = 4.0


@dataclass
class CandidateResult:
    """Binary mask and auditable geometry measurements."""

    mask: np.ndarray
    metadata: dict


def _physical_points(
    shape: tuple[int, int, int],
    offset: np.ndarray,
    affine: np.ndarray,
) -> np.ndarray:
    indices = np.indices(shape).reshape(3, -1).T + offset
    homogeneous = np.column_stack((indices, np.ones(len(indices))))
    return (affine @ homogeneous.T).T[:, :3]


def _centroid(points: np.ndarray, mask: np.ndarray) -> np.ndarray:
    selected = points[mask.ravel()]
    if not len(selected):
        raise ValueError("Cannot calculate the centroid of an empty mask")
    return selected.mean(axis=0)


def _validate_inputs(
    heart: np.ndarray,
    sinuses: np.ndarray,
    affine: np.ndarray,
    spacing: np.ndarray,
    config: CandidateConfig,
) -> None:
    if heart.ndim != 3 or sinuses.ndim != 3:
        raise ValueError("Heart and aortic-sinus segmentations must be 3D")
    if heart.shape != sinuses.shape:
        raise ValueError("Heart and aortic-sinus segmentations must match")
    if affine.shape != (4, 4):
        raise ValueError("Affine must be 4 x 4")
    if spacing.shape != (3,) or np.any(spacing <= 0):
        raise ValueError("Spacing must contain three positive values")
    if config.corridor_radius_mm <= 0 or config.contact_cap_mm < 0:
        raise ValueError("Corridor radius must be positive and cap non-negative")
    if not 0 <= config.inferior_ncc_percentile <= 50:
        raise ValueError("Inferior NCC percentile must be between 0 and 50")


def generate_candidate(
    heart: np.ndarray,
    sinuses: np.ndarray,
    affine: np.ndarray,
    spacing: np.ndarray,
    config: CandidateConfig | None = None,
) -> CandidateResult:
    """Generate one continuous NCC-to-myocardium candidate.

    The core is restricted to voxels left unlabelled by both input tasks. Thin
    surface caps are retained from the NCC and LV myocardium so the saved mask
    physically contacts both endpoints without including deeper anatomy.
    """

    config = config or CandidateConfig()
    heart = np.asarray(heart)
    sinuses = np.asarray(sinuses)
    affine = np.asarray(affine, dtype=float)
    spacing = np.asarray(spacing, dtype=float)
    _validate_inputs(heart, sinuses, affine, spacing, config)

    ncc_full = sinuses == config.non_coronary_cusp_label
    seed_indices = np.asarray(np.where(ncc_full))
    if seed_indices.size == 0:
        raise ValueError("Non-coronary cusp mask is empty")

    margin_mm = config.maximum_bridge_length_mm + config.crop_margin_mm
    margin = np.ceil(margin_mm / spacing).astype(int)
    lower = np.maximum(seed_indices.min(axis=1) - margin, 0)
    upper = np.minimum(seed_indices.max(axis=1) + margin + 1, heart.shape)
    slices = tuple(slice(int(lo), int(hi)) for lo, hi in zip(lower, upper))

    cropped_heart = heart[slices]
    cropped_sinuses = sinuses[slices]
    myocardium = cropped_heart == config.myocardium_label
    lvot = cropped_sinuses == config.lvot_label
    rcc = cropped_sinuses == config.right_coronary_cusp_label
    ncc = cropped_sinuses == config.non_coronary_cusp_label
    if not np.any(myocardium) or not np.any(lvot):
        raise ValueError("Crop does not contain myocardium and LVOT labels")

    points = _physical_points(cropped_heart.shape, lower, affine)
    lvot_center = _centroid(points, lvot)
    cusp_center = _centroid(points, rcc | ncc)
    superior_axis = cusp_center - lvot_center
    norm = np.linalg.norm(superior_axis)
    if norm == 0:
        raise ValueError("Cannot infer the LVOT-to-cusp axis")
    superior_axis /= norm
    projection = (points @ superior_axis).reshape(cropped_heart.shape)

    ncc_surface = ncc & ~binary_erosion(ncc)
    myocardium_surface = myocardium & ~binary_erosion(myocardium)
    ncc_surface_projection = projection[ncc_surface]
    inferior_threshold = float(
        np.percentile(
            ncc_surface_projection,
            config.inferior_ncc_percentile,
        )
    )
    inferior_ncc = ncc_surface & (projection <= inferior_threshold)
    inferior_ncc_points = points[inferior_ncc.ravel()]
    myocardium_points = points[myocardium_surface.ravel()]
    if not len(inferior_ncc_points) or not len(myocardium_points):
        raise ValueError("Could not identify endpoint surfaces")

    distances, nearest_indices = cKDTree(myocardium_points).query(
        inferior_ncc_points
    )
    closest_index = int(np.argmin(distances))
    ncc_endpoint = inferior_ncc_points[closest_index]
    myocardium_endpoint = myocardium_points[nearest_indices[closest_index]]
    bridge_vector = myocardium_endpoint - ncc_endpoint
    bridge_length = float(np.linalg.norm(bridge_vector))
    if bridge_length == 0 or bridge_length > config.maximum_bridge_length_mm:
        raise ValueError(
            f"Implausible NCC-to-myocardium distance: {bridge_length:.2f} mm"
        )
    bridge_axis = bridge_vector / bridge_length

    relative = points - ncc_endpoint
    longitudinal_flat = relative @ bridge_axis
    perpendicular = np.linalg.norm(
        relative - longitudinal_flat[:, np.newaxis] * bridge_axis,
        axis=1,
    ).reshape(cropped_heart.shape)
    longitudinal = longitudinal_flat.reshape(cropped_heart.shape)

    unlabelled = (cropped_heart == 0) & (cropped_sinuses == 0)
    excluded_space_core = (
        unlabelled
        & (longitudinal >= 0)
        & (longitudinal <= bridge_length)
        & (perpendicular <= config.corridor_radius_mm)
    )
    ncc_contact_cap = (
        ncc_surface
        & (np.abs(longitudinal) <= config.contact_cap_mm)
        & (perpendicular <= config.corridor_radius_mm)
    )
    myocardium_contact_cap = (
        myocardium_surface
        & (np.abs(longitudinal - bridge_length) <= config.contact_cap_mm)
        & (perpendicular <= config.corridor_radius_mm)
    )
    initial = excluded_space_core | ncc_contact_cap | myocardium_contact_cap

    components, component_count_before = label(initial)
    component_sizes = np.bincount(components.ravel())[1:]
    if not component_sizes.size:
        raise ValueError("No candidate voxels satisfied the constraints")
    selected_label = int(np.argmax(component_sizes) + 1)
    selected = components == selected_label

    component_count_after = int(label(selected)[1])
    touches_ncc = bool(np.any(selected & ncc))
    touches_myocardium = bool(np.any(selected & myocardium))
    overlaps_lvot = bool(np.any(selected & lvot))
    if (
        component_count_after != 1
        or not touches_ncc
        or not touches_myocardium
        or overlaps_lvot
    ):
        raise ValueError(
            "Candidate failed continuity or endpoint-contact validation"
        )

    selected_points = points[selected.ravel()]
    selected_longitudinal = (selected_points - ncc_endpoint) @ bridge_axis
    candidate_extent = float(
        selected_longitudinal.max() - selected_longitudinal.min()
    )
    core_points = points[(selected & excluded_space_core).ravel()]
    core_longitudinal = (core_points - ncc_endpoint) @ bridge_axis
    core_extent = float(core_longitudinal.max() - core_longitudinal.min())
    center_ras = selected_points.mean(axis=0)

    full_mask = np.zeros(heart.shape, dtype=np.uint8)
    full_mask[slices] = selected.astype(np.uint8)
    voxel_volume = float(np.prod(spacing))
    metadata = {
        "method": "ncc_to_lv_myocardium_boolean_bridge_v2",
        "status": "candidate_for_manual_qc",
        "candidate_voxels": int(selected.sum()),
        "candidate_volume_mm3": float(selected.sum() * voxel_volume),
        "candidate_center_ras_mm": center_ras.tolist(),
        "ncc_endpoint_ras_mm": ncc_endpoint.tolist(),
        "myocardium_endpoint_ras_mm": myocardium_endpoint.tolist(),
        "ncc_to_myocardium_length_mm": bridge_length,
        "candidate_longitudinal_extent_mm": candidate_extent,
        "excluded_space_core_extent_mm": core_extent,
        "ncc_contact_voxels": int(np.count_nonzero(selected & ncc)),
        "myocardium_contact_voxels": int(
            np.count_nonzero(selected & myocardium)
        ),
        "touches_ncc": touches_ncc,
        "touches_myocardium": touches_myocardium,
        "overlaps_lvot": overlaps_lvot,
        "component_count_before_selection": int(component_count_before),
        "component_count_after_selection": component_count_after,
        "component_sizes_voxels": sorted(
            (int(value) for value in component_sizes),
            reverse=True,
        ),
        "spacing_mm": spacing.tolist(),
        "superior_axis_ras": superior_axis.tolist(),
        "bridge_axis_ras": bridge_axis.tolist(),
        "inferior_ncc_projection_threshold_mm": inferior_threshold,
        "config": asdict(config),
        "warning": (
            "This is a spatial candidate derived from model exclusions, not a "
            "validated histologic or clinical segmentation."
        ),
    }
    return CandidateResult(mask=full_mask, metadata=metadata)
