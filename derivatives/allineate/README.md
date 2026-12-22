# Light-sheet slabs of sub-MITU01, stacked in the space of the MRI

These are overview volumes, one per stain (NN, YO, LEC), of the light-sheet slabs of sub-MITU01. Every slab sits at its place in the MRI of the
same brain, `derivatives/EPIC/sub-MITU01/ses-MRI/anat/sub-MITU01_ses-MRI_flip-2_VFA.ome.zarr`. The voxel size is 0.12 mm.

**Use them** to look at the whole stack and to find a place. For measurements, use the original strips with the matrices in
`docs/models/runs/stack/slabs.json` of https://github.com/sensein/allineate (commit f23c88fed80255ea09b85d34b3502a1d4f84eb92).

**How they were made.** Each slab was fitted to the photo of its section and to the MRI, and a joint fit of all sections gave the planes. The slabs
were corrected for uneven illumination, cut between their two faces and resampled. The method and its checks are in `docs/models/STACK.md` there.

**Limits**

- The fit ran without a person, and no anatomist has checked the places. The error in the plane is about 1.1 mm (median per slab, estimated
  automatically) and above 2 mm in 13 slabs.
- 57, 81, 150, 151, 165 and 166 are not the section in their photo; they are shown where they fit. The JSON file of each volume names these,
  the slabs that may be off by one section, and missing or damaged strips.
- A value of 0 means no tissue or no image. Brightness can't be compared between slabs.

License: CC-BY-4.0. Please cite DANDI:000108 for the light-sheet images and DANDI:000026 for the MRI.
