## Maps, annotations and downloads

- CCP4/MRC maps: read mode 6 (unsigned 16-bit); fix the values of big-endian maps of modes 1 and 2; wait for the values
  of a map read through a file handle.
- Volume server: pack and serve unsigned 16-bit maps; its API schema lists every value type.
- CryoET Data Portal NDJSON: read instance points; warn about the lines of other types, which are not read.
- `@molstar/model`: add `getDensityServerGrid` (a density server block as samples in a cell, with no `Volume` made), and
  `VolumeServerHeader` with the volume server's header, cell and box URLs (`formats/volume/volume-server`).
- [Breaking] Add `NetworkError` (`code: 'network'`): a download no server answered, or cut off before its end, whole or
  by range. A range read's message in a browser is the generic one, as a whole download's.
