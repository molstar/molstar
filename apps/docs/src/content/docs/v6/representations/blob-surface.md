---
title: Blob surface
description: 'The blob-surface structure representation: how atoms become blobs, the grouping methods and blob shapes, the parameters, and what they cost.'
---

A blob surface is a coarse, smooth surface for large structures and simplified depictions. Atoms are grouped into a
small number of clusters, a shape is fitted to each cluster, and the union of the shapes is polygonized. It shows the
overall form of a complex, not its atomic detail, and stays cheap at millions of atoms.

The representation is `blob-surface`. It is part of `DefaultRegistry`; a plugin that composes its own registry adds the
`BlobSurface` entry, which brings its default color theme (`chain-id`) and size theme (`physical`):

```ts
import { BlobSurface } from '@molstar/plugin/registry/structure/blob-surface';

const spec = { plugin: { registry: [/* ... */ BlobSurface] } };
```

```ts
await plugin.builders.structure.representation.addRepresentation(structure, {
  type: 'blob-surface',
  typeParams: { blobSize: 30, blobMethod: { name: 'emeans', params: { epochs: 2 } } },
  color: 'chain-id',
});
```

## How atoms become blobs

1. **Grouping.** Atoms are binned on a grid of `blobSize` Å cells, one group per occupied cell. The `clustering` and
   `emeans` methods then refine the groups: the bins' centres are the seeds, and each atom moves to its nearest cluster
   centre.
2. **Fitting.** Each group gets an ellipsoid from its atoms' covariance, inflated by their radii, or a
   spherical-harmonics radial boundary that can follow non-ellipsoidal shapes.
3. **Surfacing.** The blobs' densities are summed on a grid of `resolution` Å cells, and the surface is the isosurface
   of that sum. Each part of the surface is colored by the blob that contributes most there, through the blob's
   representative atom (the one nearest its centre).

## Grouping methods

| `blobMethod` | What it does                                                                   | Parameter       |
| ------------ | ------------------------------------------------------------------------------ | --------------- |
| `grid`       | One blob per occupied grid cell. Fastest; a compact group can be split in two. | none            |
| `clustering` | k-means (Lloyd's algorithm) from the grid bins. The default.                   | `iterations`, 1 |
| `emeans`     | Mini-batch e-means from the grid bins: closest to the best grouping.           | `epochs`, 2     |

How close the grouping comes to the best possible one (k-means run until it converges), measured as the mean squared
distance of the atoms to their cluster centre on structures of 1k to 1M atoms with `blobSize` 30:

| Method and passes | Above the best           | Cost of the whole surface, relative to the default |
| ----------------- | ------------------------ | -------------------------------------------------- |
| `grid`            | more than 1 k-means pass | about 0.4×                                         |
| `clustering`, 1   | 18–29%                   | 1× (1M atoms: about 0.3 s)                         |
| `clustering`, 2   | 10–16%                   | about 1.6×                                         |
| `clustering`, 5   | 5–7%                     | not measured                                       |
| `emeans`, 2       | 1–3%                     | about 2×                                           |

Two e-means epochs give rounder, more even blobs than five k-means iterations, at less cost. Use `grid` for the fastest
update (dragging `blobSize`), `clustering` for the default balance and `emeans` where the blobs' regularity matters.
e-means is deterministic: the same structure and parameters always give the same blobs.

## Parameters

| Parameter          | Default      | What it does                                                                                                                                                                  |
| ------------------ | ------------ | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `blobSize`         | 30           | The grid cell size in Å, and so the size and number of the blobs: larger means fewer, bigger blobs.                                                                           |
| `blobMethod`       | `clustering` | How atoms are grouped (see above).                                                                                                                                            |
| `blobShape`        | `ellipsoid`  | `ellipsoid`, or `sphericalHarmonics` with a `degree` (2; higher follows the atoms more closely) and a `regularization` (0.05; higher relaxes sparse groups towards a sphere). |
| `resolution`       | 1            | The surface grid's cell size in Å.                                                                                                                                            |
| `adjustResolution` | `true`       | Coarsens `resolution` to the blobs' size, which is far larger than an atom's. Turn it off to use `resolution` as it is (costly with large blobs).                             |
| `radiusOffset`     | 0            | Added to the atom radii, in Å.                                                                                                                                                |
| `smoothness`       | 1.5          | Lower is smoother.                                                                                                                                                            |
| `ignoreHydrogens`  | `false`      | Leaves hydrogens out (`ignoreHydrogensVariant`: all of them, or the non-polar ones).                                                                                          |
| `traceOnly`        | `false`      | Uses only the trace atoms (C-alpha for proteins).                                                                                                                             |

The representation's visuals are `blob-surface-mesh` (the default) and `blob-surface-wireframe`; `solidInterior` caps
the surface where the near plane or a clip object cuts it.

## Cost

At 1M atoms with the default parameters, the whole surface takes about 0.3 s, about half of it the k-means pass. A
spherical-harmonics shape costs more as its degree grows, for its fit and the radius table each blob is drawn from: at
1M atoms with `clustering`, about 0.8 s at degree 2 and 1.2 s at degree 4. The surface grid's size is set by
`resolution`, which `adjustResolution` keeps proportional to the blobs.
