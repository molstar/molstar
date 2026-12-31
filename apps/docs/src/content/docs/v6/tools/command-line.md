---
title: Command-line tools
description: 'The molstar-app, mvs-render, cif2bcif and cifschema commands: installing and running them.'
---

The commands are packages of their own. Install one in a project and run it with `npx`.

## molstar-app

Packs an HTML page that uses Mol\*, with Mol\*, its data and its own scripts, into something that opens with no network:

```sh
npm install @molstar/app-cli@dev
npx molstar-app new my-app
npx molstar-app pack my-app -o my-app.zip
```

| Command | What                                                                                                                        |
| ------- | --------------------------------------------------------------------------------------------------------------------------- |
| `new`   | writes a page to go on from; `--scene` starts it from a MolViewSpec file or a scene saved in Struct\*                       |
| `pack`  | makes a folder, a `.zip` or one `.html`, by the name after `-o`; of an app, a MolViewSpec file or a scene saved in Struct\* |
| `check` | opens the result in a browser with no network, and says what is drawn and what is missing                                   |
| `find`  | says what the installed Mol\* has for a need, and how it is imported                                                        |

```sh
# before you write it yourself
npx molstar-app find hydrogen bonds
# runs the app once, and packs what it read
npx molstar-app pack my-app -o my-app.zip --record
# presses that, and says what the picture shows then
npx molstar-app check my-app --press 'Show the pocket'
# as on a phone
npx molstar-app check my-app --width 390
```

`check` needs an installed Chrome, Chromium or Edge. `npx molstar-app --help` lists the rest,
`npx molstar-app pack --help` one command's. What to make for whom, and where to put it:
[Send a page, or put it on the web](/docs/v6/start/on-the-web/).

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
