# Operational method

## Inputs

The default implementation expects a contrast-enhanced cardiac CT and two
co-registered label maps:

- heart-chamber segmentation with myocardium label `1`;
- aortic-sinus segmentation with LVOT `1`, RCC `2`, and NCC `4`.

All geometry is evaluated in millimetres using the NIfTI affine.

## Endpoint definition

The superior direction is estimated from the LVOT centroid toward the combined
RCC/NCC centroid. Candidate NCC start points are restricted to the inferior
10% of the NCC surface along this direction. The start point is the inferior
NCC surface point with the shortest physical-space distance to the LV
myocardial surface. Its nearest myocardial point becomes the muscular endpoint.

## Candidate definition

The bridge core contains voxels:

- within a 1.25 mm radius of the endpoint line;
- between the NCC and myocardial endpoints longitudinally; and
- labelled background in both source segmentation tasks.

A 0.25 mm longitudinal surface cap is permitted at each endpoint. Only NCC
surface voxels are allowed at the aortic end and only myocardial surface voxels
at the muscular end. This prevents endpoint gaps without incorporating deeper
cusp or myocardium.

The largest six-connected component is retained. A run fails if the retained
component does not contact both endpoint masks or overlaps the LVOT.

## Required validation

The algorithm provides an anatomical candidate rather than a validated
segmentation. Validation should include:

1. expert correction in multiplanar and oblique views;
2. intra- and inter-rater reproducibility;
3. failure-rate reporting across acquisition phases and reconstruction kernels;
4. comparison with established landmark-based membranous-septum measurements;
5. sensitivity analyses for corridor radius, endpoint percentile, and contact
   cap.
