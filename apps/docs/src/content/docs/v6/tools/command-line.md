---
title: Command-line tools
description: 'The mvs-render, cif2bcif and cifschema commands: installing and running them.'
---

The commands are packages of their own. Install one in a project and run it with `npx`.

## mvs-render

Renders MolViewSpec files (`.mvsj`, `.mvsx`) to PNG or JPEG images. It needs `gl` and `canvas`:

```sh
npm install @molstar/mvs-render-cli@dev gl canvas
npx mvs-render -i 1cbs.mvsj -o 1cbs.png --size 800x600
```

| Argument                | What                                                           |
| ----------------------- | -------------------------------------------------------------- |
| `-i`, `--input`         | one or more `.mvsj` or `.mvsx` files                           |
| `-o`, `--output`        | one output path per input; `.png` or `.jpg`                    |
| `-s`, `--size`          | `{width}x{height}`                                             |
| `-m`, `--molj`          | also save the Mol\* state (`.molj`) beside each image          |
| `-n`, `--no-extensions` | do not apply Mol\*'s MVS loading extensions, only the standard |

## cif2bcif

Converts CIF to BinaryCIF and back:

```sh
npm install @molstar/cif2bcif-cli@dev
npx cif2bcif 1cbs.cif 1cbs.bcif
```

The arguments, the config file and the filter file are as in v5: see
[Convert CIF to BinaryCIF](/docs/v5/data-access-tools/convert-to-bcif/).

## cifschema

Generates a schema from a CIF dictionary (mmCIF, CCD, BIRD, SF or CIF core presets), as TypeScript for Mol\* or as JSON:

```sh
npm install @molstar/cifschema-cli@dev
npx cifschema --preset mmCIF --out mmcif.ts
```

`npx cifschema --help` lists the options. The generated TypeScript imports `@molstar/core/data` (`--moldataImportPath`
to change it).
