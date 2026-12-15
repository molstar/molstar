# Sources

What the io work is drawn from (§sources). Each source says what it is, what we take, what we leave and why. Sources
point at the designs, never the other way (§self-contained); the designs restate every idea taken as the package's own
(manifest, §io-host-invariant).

## The table

| Source | What it is | What we take | What we leave, and why |
|---|---|---|---|
| **The package's code on `master`** (`81016e152`) | `reader/ccp4/`, `reader/cryoet/`, `common/typed-array.ts`, `common/file-handle.ts`, and their consumers in `@molstar/model`'s `formats/` and `servers/volume` | what a reader gives today, the needs below | — |
| **The MRC2014 format** | the map format of CCP4, MRC and MAP files | its modes (0, 1, 2, 6), the stamp, the extended header's length | modes 3, 4 and 16: no consumer of complex or color values; mode 12 (half floats) and 101 (4-bit): a need of their own |
| **The CryoET Data Portal's annotation files** | NDJSON point annotations: `point`, `orientedPoint`, `instancePoint` | the three record types and their fields | the segmentation masks (volumes) and the metadata files: other formats |
| **Zarr (v2 and v3) and OME-Zarr** | chunked, compressed n-dimensional arrays in a store of keys, and the multiscale image convention on them | read at I4's Gate 0, before its draft | writing; non-image conventions |

## Needs restated

Each need as the package's own, with where it stands on `master` (**there**, **partly**, **missing**) and the work
folder that answers it. Line numbers are `master` at `81016e152`.

| # | Need | Evidence | Stands | Work |
|---|---|---|---|---|
| I1 | **A mode 6 map (unsigned 16-bit) is read.** | `reader/ccp4/parser.ts:149–152`: `case 6` names the type without a `return`, so it falls to mode 16's error; reproduced: "mode 16 unsupported". The types below and above it are there (`common/typed-array.ts`, `TypedArrayValueType.Uint16`; model's `formats/volume/ccp4.ts`, `getTypedArrayCtor`). Open: whether `servers/volume` packs it | partly | `slice-1` |
| I2 | **A map read through a `FileHandle` is returned with its values.** | `reader/ccp4/parser.ts`, `parseInternal`: `readCcp4Slices` is called without `await`, so the file is returned before a read that is not immediate lands, and a failed read is an unhandled rejection, not a `ReaderResult.Error`. Reproduced with a handle whose reads are deferred: zeros at the return, the values later | missing | `slice-1` |
| I3 | **The NDJSON reader gives instance points, and says how many lines it did not read.** | `reader/cryoet/ndjson.ts:15–40`: a union of `orientedPoint` and `point`; a line of another type is dropped in silence (`:63–66`) | partly | `slice-1` |
| I4 | **A Zarr and OME-Zarr reader**: arrays and groups of v2 and v3, chunks and shards by key, the multiscales, and the codecs (Blosc, zlib and gzip, Zstandard, CRC-32C). | none in `io`, `model` or the extensions; core inflates zlib (`core/util/zip`), and no package holds Blosc or Zstandard | missing | none yet: no reader in this repository needs it |
