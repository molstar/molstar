---
title: Apps and releases
description: 'Building and deploying the Mol* apps, and how a release is made.'
---

## Building and deploying apps

Apps and browser examples are built by one esbuild script (`scripts/esbuild/app.mjs`) from what the `molstar` field of
their `package.json` says: the entry, the output, ES module or a single script with a global, themes, workers and files
to copy. `pnpm build:apps` builds them all; each also has its own `build` and `dev` scripts.

`pnpm build:distribution` assembles the `molstar` package: the Viewer and MVS Stories script-tag builds, and the browser
ES modules with their import map.

`pnpm deploy:local` builds everything and prepares the GitHub Pages folder in `deploy/data`, with the Viewer, the
Struct\* viewer (`struct-viewer/beta/`), the demos and the UI Storybook (`ui-storybook/`). A static server checks it:
`npx http-server deploy/data`.

## Releases

Every public package has the same version, set in the root `version.json`. `pnpm version:sync` writes it into the
packages, and `pnpm version:check` finds drift. Workspace dependencies are `workspace:*` and become the exact release
version when packed.

Before a release:

```sh
pnpm check:publish     # format, lint, quick and medium tests, a clean build, full type check, workspace checks,
                       # packing, and the Node, types, source and CLI consumer checks
pnpm --dir smoke smoke # the consumer checks, browsers included, on freshly packed packages
```

`pnpm pack:workspace` packs every public package into `build/packages` and checks their versions and entry points. v6
pre-releases are published to npm with the `dev` tag.
