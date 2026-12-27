# Draft labels on the light-sheet slabs of sub-MITU01

**Made by software, not checked by a person.** They are here so that people who know the anatomy can check them. Do not use them as truth.

All labels are in one OME-Zarr 0.6: `sub-MITU01/micr/sub-MITU01_sample-hemisphere_desc-labels_SPIM.ome.zarr`.

```
sample-hemisphere/labels/{layers,regions,ba4445}       the whole hemisphere, on the MRI
sample-33_ses-<session>/labels/{layers,regions,certainty}   one group per slab; ba4445 where it applies
sample-33_ses-<session>/coordinateTransformations/bend      with the affine in the slab's "scene": the way from the slab to the MRI
OME/segment_properties/{layers,regions,certainty}      names for Neuroglancer
```

| Label image | What |
|---|---|
| `layers` | white matter, infragranular and supragranular layers, from the MRI labels in DANDI:000026 |
| `ba4445` | the same in BA 44/45: drawn by hand on every 10th slice of the MRI, interpolated, touched up |
| `regions` | named regions by the program brainchop (FreeSurfer ids) |
| `certainty` | 1 usual, 2 less certain, 3 tissue without a counterpart in the MRI |

- The root lists all slabs, so nothing has to be searched: `allineate.slabs`. Facts that are the same for all slabs are there too, once: `allineate.same_for_all_slabs`.
- **Open one slab in Neuroglancer:** `zarr://<store>/sample-33_ses-<session>/labels/regions/` as a segmentation layer, with `precomputed://<store>/OME/segment_properties/regions` as a second source for the names. Neuroglancer does not read the colors or the place in the MRI from the file.
- A slab group shows its `certainty` image, because 0.6 wants an image above `labels`. It is the same array, not a copy.
- The bend is in whole micrometers (largest rounding error 0.9 um).

## Know before use

- **Regions that must not be used** are marked "not stable" in `reliability`, with the list in `do_not_use`: cuneus, pericalcarine, frontal pole, CC_Mid_Anterior. The program gives them another place when its input changes a little.
- `border_fit` tells how far label borders lie from visible borders. This is agreement, not accuracy.
- **Slab 83:** the labels of the temporal lobe look wrong.
- Weakest slabs by that number: 97, 98, 107, 92, 91, 101, 77, 65, 102, 76. Slab 50 has only LEC, for which the method was not tested.
- No labels where an image or tissue is missing (`missing`).
- **Place:** each slab holds the place it uses (`scene`). 49 slabs have a newer place than in the overview volumes of `derivatives/allineate`. Labels lie in the space of the slab, after its strips are put in place, so they fit the strips and not those overviews.
- In some strips images are missing in the file, and a viewer that shows the strip as stored shows tissue at another place than the labels. `over_the_strips` lists them with the distance.
- **Held out:** the layer labels come from sub-KC001 of DANDI:000026 and are kept for testing in the anyzoom project. Do not train or tune with them there.

License: CC-BY-4.0. Please cite DANDI:000108 and DANDI:000026.
