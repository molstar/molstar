# Volume maps: a header, then values in the file's own type

## Intent

A CCP4, MRC or MAP file is read as its header's fields and one typed array of values (`reader/ccp4/`), from bytes held
whole or through a `FileHandle`, so a server packs a map larger than memory by the functions a viewer reads one with.

## Precedents

- The MRC2014 format: taken, the mode as the value type, the machine stamp as the byte order, the extended header's
  length as the values' offset.
- gemmi's and mrcfile's readers: taken, a stamp that is neither order read by the mode's plausibility; not taken, the
  values scaled or converted to one type on reading.

## Decision

- **Header and values are read apart**: the header (its first 1024 bytes) by itself, a run of values by its offset and
  length (`readCcp4Header`, `readCcp4Slices`). Why: a caller reads a slab at a time, or no values at all.
- **A result holds its values**: every read is awaited before the file is returned, and a read that fails is the
  reader's error. Why: a handle's reads may land later, and a map of zeros looks like a map.
- **Values keep the file's type**: the mode gives the array's type. Why: a 16-bit map is half its size as floats, and
  the texture and the statistics read it as it is.
- **One exception, by the header's flags**: a map converted from mode 2 to mode 0 (user flags −128 and 127) is scaled
  back to floats by the header's minimum and maximum. Why: its bytes are codes, not densities.
- **The byte order is the stamp's**, and where the stamp is neither, the order in which the mode reads as a small
  number.

| Mode | Values |
|---|---|
| 0 | signed 8-bit; with the conversion's flags, floats |
| 1 | signed 16-bit |
| 2 | 32-bit floats |
| 6 | unsigned 16-bit |
| 3, 4 | refused: complex |
| 16 | refused: three bytes a voxel |

## Rejected alternatives

- Every mode read as floats: the memory of a large map doubled or more, for a conversion the GPU does on sampling.

## Consequences

- A consumer branches on the array's type once (`getCcp4ValueType`), the volume's builder and the volume server's
  packer both.

## Tensions

- Mode 0 is signed by the format and unsigned in older files: read as the format says.

## Self-check

The claim: a map is its header and its values as stored. Negated: some maps need a conversion to be read. Both hold:
the converted ones say so in their header, and are the one exception.

## In the specs

| Decision | Where |
|---|---|
| Header and values read apart; every read awaited | io › Readers: the contract |
| Values keep the file's type; the exception | io › Readers: the contract |
| The byte order | design-only: the format's own table, read in the parser |
