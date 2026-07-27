# CTA Membranous Septum

Research software for generating a conservative membranous-septum candidate on
cardiac CTA. The method constructs a continuous bridge from the inferior
non-coronary cusp (NCC) surface to the nearest superior left-ventricular
myocardial surface.

The candidate is intended to initialize manual review in 3D Slicer. It is not a
validated histologic segmentation, clinical measurement, medical device, or
substitute for expert interpretation.

## Method

The algorithm uses two pre-existing multi-label segmentations:

| Segmentation | Default labels used |
|---|---|
| Heart chambers | myocardium `1` |
| Aortic sinuses | LVOT `1`, RCC `2`, NCC `4` |

It:

1. estimates the LVOT-to-cusp superior direction;
2. restricts the NCC endpoint search to the inferior NCC surface;
3. finds the nearest LV myocardial surface point;
4. constructs a narrow physical-space corridor between the endpoints;
5. retains only voxels excluded by both source segmentations in the bridge core;
6. adds thin NCC and myocardial surface contact caps;
7. selects one connected component and verifies NCC contact, myocardial
   contact, and LVOT exclusion.

Every run writes the endpoint distance, candidate extent, contact voxel counts,
connectivity checks, parameters, and warning status to JSON.

## Installation

```bash
git clone https://github.com/Friseeb/cta-membranous-septum.git
cd cta-membranous-septum
python -m venv .venv
source .venv/bin/activate
pip install -e .
```

Python 3.10 or newer is required.

## Usage

```bash
ms-septum \
  --ct cardiac_cta.nii.gz \
  --heart-seg heartchambers_highres.nii.gz \
  --sinus-seg aortic_sinuses.nii.gz \
  --output-dir outputs/example \
  --case-id example
```

Outputs:

```text
example_membranous_septum_candidate.nii.gz
example_membranous_septum_candidate.json
example_membranous_septum_longitudinal_qc.png
```

The CTA and both label maps must have identical shapes and affines. Label values
and geometric limits can be changed through CLI options; run:

```bash
ms-septum --help
```

## Slicer QC

Open the CTA, source segmentations, and candidate in a focused Segment Editor
scene:

```bash
./slicer/open_candidate.sh \
  cardiac_cta.nii.gz \
  heartchambers_highres.nii.gz \
  aortic_sinuses.nii.gz \
  outputs/example/example_membranous_septum_candidate.nii.gz \
  outputs/example/example_membranous_septum_candidate.json
```

The loader leaves the candidate editable and shows the LVOT, NCC, myocardium,
and ventricular guides. Review the candidate in multiplanar and oblique views
before use.

## Quality control

At minimum:

- verify that the candidate contacts the inferior NCC and superior LV
  myocardium;
- verify no gaps across the longitudinal candidate;
- exclude LVOT, blood pool, calcium, valve leaflet tissue beyond the contact
  cap, and deeper muscular septum;
- record not assessable when motion, phase, or partial volume prevents a
  defensible boundary.

The longitudinal PNG is a computational QC view. Final adjudication should be
performed on the source CTA.

## Testing

```bash
pip install -e ".[test]"
pytest
ruff check .
```

Tests use synthetic arrays only. This repository contains no patient images,
segmentations, identifiers, or case-level measurements.

## Scientific context

Cardiac CT literature usually describes membranous-septum length as a
landmark-based measurement from the basal annular level toward the
fibrous-to-muscular transition, particularly in the RCC/NCC region:

- [Membranous septum morphology and conduction abnormalities after
  TAVI](https://pubmed.ncbi.nlm.nih.gov/34338638/)
- [Anatomy of the membranous septum on cardiac
  CTA](https://pubmed.ncbi.nlm.nih.gov/29542191/)
- [Review of membranous septum assessment before
  TAVI](https://pubmed.ncbi.nlm.nih.gov/37367395/)

This repository operationalizes a segmentation candidate from model-excluded
space. That adaptation requires independent validation and should not be
presented as equivalent to published manual measurements.

## License

MIT. See [LICENSE](LICENSE).
