import numpy as np
import pytest
from scipy.ndimage import label

from cta_membranous_septum import CandidateConfig, generate_candidate


def synthetic_inputs():
    shape = (64, 64, 64)
    heart = np.zeros(shape, dtype=np.uint8)
    sinuses = np.zeros(shape, dtype=np.uint8)

    # LVOT and symmetric cusps establish a superior direction along +z.
    sinuses[28:36, 28:36, 24:36] = 1
    sinuses[30:34, 24:28, 40:43] = 4  # NCC
    sinuses[30:34, 36:40, 40:43] = 2  # RCC

    # Superior LV myocardium lies approximately 8 mm inferior to the NCC.
    heart[30:34, 24:28, 30:33] = 1
    affine = np.eye(4)
    spacing = np.ones(3)
    return heart, sinuses, affine, spacing


def test_candidate_is_continuous_and_contacts_both_endpoints():
    heart, sinuses, affine, spacing = synthetic_inputs()
    result = generate_candidate(heart, sinuses, affine, spacing)
    metadata = result.metadata

    assert label(result.mask)[1] == 1
    assert metadata["touches_ncc"]
    assert metadata["touches_myocardium"]
    assert not metadata["overlaps_lvot"]
    assert np.any((result.mask > 0) & (sinuses == 4))
    assert np.any((result.mask > 0) & (heart == 1))
    assert 7.0 <= metadata["ncc_to_myocardium_length_mm"] <= 9.0


def test_missing_ncc_is_rejected():
    heart, sinuses, affine, spacing = synthetic_inputs()
    sinuses[sinuses == 4] = 0
    with pytest.raises(ValueError, match="Non-coronary cusp"):
        generate_candidate(heart, sinuses, affine, spacing)


def test_invalid_radius_is_rejected():
    heart, sinuses, affine, spacing = synthetic_inputs()
    config = CandidateConfig(corridor_radius_mm=0)
    with pytest.raises(ValueError, match="Corridor radius"):
        generate_candidate(heart, sinuses, affine, spacing, config)
