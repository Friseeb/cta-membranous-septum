"""Command-line interface for candidate generation."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import nibabel as nib
import numpy as np

from .candidate import CandidateConfig, generate_candidate
from .qc import save_longitudinal_qc


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ms-septum",
        description=(
            "Generate an NCC-to-LV-myocardium membranous-septum "
            "candidate from cardiac CTA segmentations."
        ),
    )
    parser.add_argument("--ct", type=Path, required=True)
    parser.add_argument("--heart-seg", type=Path, required=True)
    parser.add_argument("--sinus-seg", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--case-id", default="case")
    parser.add_argument("--corridor-radius-mm", type=float, default=1.25)
    parser.add_argument("--contact-cap-mm", type=float, default=0.25)
    parser.add_argument("--inferior-ncc-percentile", type=float, default=10.0)
    parser.add_argument("--maximum-bridge-length-mm", type=float, default=15.0)
    parser.add_argument("--myocardium-label", type=int, default=1)
    parser.add_argument("--lvot-label", type=int, default=1)
    parser.add_argument("--rcc-label", type=int, default=2)
    parser.add_argument("--ncc-label", type=int, default=4)
    return parser


def _load(path: Path) -> tuple[nib.Nifti1Image, np.ndarray]:
    if not path.exists():
        raise FileNotFoundError(path)
    image = nib.load(path)
    return image, np.asarray(image.dataobj)


def main(argv: list[str] | None = None) -> None:
    args = _parser().parse_args(argv)
    ct_image, ct = _load(args.ct)
    heart_image, heart = _load(args.heart_seg)
    sinus_image, sinuses = _load(args.sinus_seg)

    if ct.shape != heart.shape or ct.shape != sinuses.shape:
        raise ValueError("CTA and both segmentations must have matching shapes")
    if not np.allclose(ct_image.affine, heart_image.affine) or not np.allclose(
        ct_image.affine,
        sinus_image.affine,
    ):
        raise ValueError("CTA and both segmentations must have matching affines")

    config = CandidateConfig(
        myocardium_label=args.myocardium_label,
        lvot_label=args.lvot_label,
        right_coronary_cusp_label=args.rcc_label,
        non_coronary_cusp_label=args.ncc_label,
        corridor_radius_mm=args.corridor_radius_mm,
        contact_cap_mm=args.contact_cap_mm,
        inferior_ncc_percentile=args.inferior_ncc_percentile,
        maximum_bridge_length_mm=args.maximum_bridge_length_mm,
    )
    spacing = np.asarray(sinus_image.header.get_zooms()[:3], dtype=float)
    result = generate_candidate(
        heart,
        sinuses,
        sinus_image.affine,
        spacing,
        config,
    )

    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    stem = args.case_id
    mask_path = output_dir / f"{stem}_membranous_septum_candidate.nii.gz"
    metadata_path = output_dir / f"{stem}_membranous_septum_candidate.json"
    qc_path = output_dir / f"{stem}_membranous_septum_longitudinal_qc.png"

    header = sinus_image.header.copy()
    header.set_data_dtype(np.uint8)
    nib.save(
        nib.Nifti1Image(result.mask, sinus_image.affine, header),
        mask_path,
    )
    metadata = dict(result.metadata)
    metadata["case_id"] = stem
    metadata["inputs"] = {
        "ct": args.ct.name,
        "heart_seg": args.heart_seg.name,
        "sinus_seg": args.sinus_seg.name,
    }
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n")
    save_longitudinal_qc(
        qc_path,
        ct,
        heart,
        sinuses,
        result.mask,
        sinus_image.affine,
        metadata,
        myocardium_label=config.myocardium_label,
        lvot_label=config.lvot_label,
        ncc_label=config.non_coronary_cusp_label,
    )

    print(f"mask: {mask_path}")
    print(f"metadata: {metadata_path}")
    print(f"qc: {qc_path}")
    print(
        f"candidate: {metadata['candidate_voxels']} voxels, "
        f"{metadata['candidate_volume_mm3']:.2f} mm3; "
        f"endpoint distance {metadata['ncc_to_myocardium_length_mm']:.2f} mm"
    )


if __name__ == "__main__":
    main()
