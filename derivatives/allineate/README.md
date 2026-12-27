# Light-sheet slabs of sub-MITU01, stacked in the space of the MRI

These are overview volumes, one per stain (NN, YO, LEC), of the light-sheet slabs of sub-MITU01. Every slab sits at its place in the MRI of the
same brain, `derivatives/EPIC/sub-MITU01/ses-MRI/anat/sub-MITU01_ses-MRI_flip-2_VFA.ome.zarr`. The voxel size is 0.12 mm.

**Use them** to look at the whole stack and to find a place. For measurements, use the original strips with the matrices in the JSON file of each
volume (`SlabToMRI`).

**How they were made.** Each slab was fitted to the photo of its section and to the MRI, and a joint fit of all sections gave the planes. The slabs
were corrected for uneven illumination, cut between their two faces, bent smoothly within their plane, and resampled. The code of the first
version is in https://github.com/sensein/allineate/tree/f23c88fed80255ea09b85d34b3502a1d4f84eb92/scripts/align; that of the changes below is not public yet.

**What changed on December 27, 2026** (these files replace those of December 22, under the same names)

- 49 slabs have a better place, 0.2 to 0.8 mm from the old one, within their plane. The JSON files name them.
- Each slab is bent within its plane as the labels in `derivatives/labels` are, so the labels fit the images better: the median distance between
  the borders of white matter went from 1.0 to 0.5 mm (NN) and from 1.1 to 0.8 mm (YO).
- Around missing images, the parts of a strip have their own place. The gaps stay empty.
- LEC has slab 104.

**Limits**

- Placed by software, not checked by a person: the fit ran without a person, and no anatomist has checked the places. The distance to the labels is agreement between two
  results of software, not a measured error.
- The bend changes the size of tissue in places. Do not measure sizes in these volumes.
- 57, 81, 150, 151, 165 and 166 are not the section in their photo; they are shown where they fit. The JSON file of each volume names these,
  the slabs that may be off by one section, and missing or damaged strips.
- A value of 0 means no tissue or no image. Brightness can't be compared between slabs.

License: CC-BY-4.0. Please cite DANDI:000108 for the light-sheet images and DANDI:000026 for the MRI.
