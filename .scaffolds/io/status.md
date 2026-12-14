# @molstar/io: status

`@molstar/io` is Mol\*'s file formats as plain data, specified in `packages/io/_spec/`. This scaffold is partial and
new: its designs describe two readers as they stand. `slice-1` is planned, at its Gate 0.

## Built

| Area | What stands | Read |
|---|---|---|
| scaffold | the instance, its manifest, its checks | [principles/README.md](principles/README.md), [AGENTS.md](AGENTS.md) |
| sources | the code read, the formats, four needs restated (I1–I4) | [sources/README.md](sources/README.md) |
| designs | volume maps, annotation lines: each as it stands | [design/README.md](design/README.md) |

## Covered and not covered

Covered: the CCP4/MRC reader with the typed-array reads under it, the CryoET Data Portal NDJSON reader. Not covered
yet, each to join when a work builds in it: CIF and BinaryCIF, BGZF and tabix, the other readers, the writers,
MessagePack and NetCDF, images; the package's `AGENTS.md` and `TODO.md` (neither exists; the scaffold's pointer is the
root table's alone).

## Open

| Work | Items | Folder |
|---|---|---|
| `slice-1` (at Gate 0) | a mode 6 map read (I1); a deferred read awaited (I2); instance points and unread lines (I3) | `execution/slice-1/` |

## Next

`slice-1`'s Gate 0. Then I4, the Zarr reader, a work of its own: its sources read and a draft before any code.
