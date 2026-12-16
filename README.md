# Light sheet imaging of the human brain

This dataset contains images of 1 mm sections of human brain tissue showing nuclei,
NeuN+ cells and blood vessels. Each tissue section was first SHIELD-processed for
protein protection and delipidated to clear the tissue. The tissues were stained with
YOYO1 (nuclei), anti-NeuN antibody (with Rhodamine Red-X secondary antibody) and
Lectin (blood vessel) for 8 days in total and then optically cleared using ExPROTOS
(a refractive matching solution). The samples were imaged using light sheet microscopy
at a resolution of ~2.5 um x 3.6 um x 2.5 um. Each slab was imaged using multiple
stacks (`chunk-` entity). Offset transforms (`ChunkTransformationMatrix` in the
sidecars, and the OME-Zarr coordinate transformations) place each stack within its slab.

Archive: https://dandiarchive.org/dandiset/000108

## Layout

`sub-<label>/ses-<label>/micr/sub-<label>_ses-<label>_sample-<label>_stain-<label>_run-<index>_chunk-<index>_SPIM.ome.zarr`,
with a JSON sidecar per image and a photo of each sample (`_photo.jpg`).
Images are OME-Zarr multiscale pyramids; each level is the 2x2x2 block mean of the
previous one.

## Illumination-corrected images (`_illum_corr`)

8 images of `sub-MITU01h3`, session `ses-20220219h16m37s36`, sample
`sample-12`, stain `NN` (chunks 1-8) also exist as `..._SPIM_illum_corr.ome.zarr`:
illumination-corrected versions of the `..._SPIM.ome.zarr` image with the same
entities (same array shape). They are kept for reference and listed in `.bidsignore`,
since `illum_corr` is not a BIDS suffix. The correction method is not recorded in the
files.

## Known gaps

Some sidecar values are not available anywhere in the dataset; see `CHANGES` for the
list. Values were never filled in by assumption.
