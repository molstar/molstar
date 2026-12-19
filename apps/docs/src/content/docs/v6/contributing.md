---
title: Contributing
description: 'Working in the Mol* v6 repository: the pnpm workspace, building and running apps, tests and their lanes, and releases.'
---

The v6 repository is a [pnpm](https://pnpm.io) workspace. Each package, app, example, extension, CLI and server is a
folder with its own `package.json`, which declares its dependencies and exports. The root `AGENTS.md` has the rules for
every change; this page is the overview.

## Setting up

You need Node 22.13 or later and the pnpm version in the root `package.json` (`packageManager`). With
[mise](https://mise.jdx.dev), `mise install` sets up both, and `mise tasks` lists tasks that wrap the scripts below.

```sh
pnpm install
pnpm build           # libraries, apps and the distribution
```

## The workspace

| Folder                                     | What                                                                     |
| ------------------------------------------ | ------------------------------------------------------------------------ |
| `packages/core`, `io`, `model`, `graphics` | the library layers                                                       |
| `packages/plugin/{core,ui,headless}`       | `@molstar/plugin`, `@molstar/plugin-ui`, `@molstar/plugin-headless`      |
| `packages/mvs/{builder,runtime}`           | `@molstar/mvs-builder`, `@molstar/mvs`                                   |
| `packages/query-language`, `packages/ui`   | the query languages; the shared UI of Struct\* and Seq\*                 |
| `packages/struct/*`, `packages/seq/*`      | Struct\* and Seq\*                                                       |
| `packages/extensions/*`                    | the extensions                                                           |
| `apps/`, `examples/`                       | the apps (Viewer, Struct\* viewer, Mesoscale Explorer, ...) and examples |
| `cli/`, `servers/`                         | command-line packages and servers                                        |
| `distributions/molstar`                    | the `molstar` browser distribution                                       |
| `smoke/`                                   | checks of the packed packages as an outside consumer would use them      |
| `apps/docs`, `storybook/`                  | this site, and the UI Storybook                                          |

Imports go one way, `plugin → graphics → model → io → core`. A package imports only what its `package.json` declares,
through the other package's exports, never by a path into its `src/`. Inside the workspace, the `molstar-src` export
condition resolves packages to their TypeScript sources, so tests and app builds need no library build first. A new
package goes into `scripts/workspace/inventory.json` and the root `tsconfig.json` references; `pnpm check:workspace`
checks the boundaries, the exports and the inventory.

## Everyday commands

```sh
pnpm dev:apps -- viewer          # an app in watch mode, from source; several names share one server
pnpm dev:examples -- slim-plugin # the same for examples; --help lists them
pnpm dev                         # every app and example
pnpm lint                        # Biome
pnpm format                      # Biome (code, JSON) and Prettier (Markdown, YAML, SCSS)
pnpm test                        # lint and the quick tests
npx tsc -b                       # type-check every project
pnpm check:workspace             # package boundaries, exports, imports, the inventory
```

`pnpm clean` removes generated `lib/` and `build/` output; `pnpm rebuild` cleans, then builds. `tsc -b` does not delete
the output of removed sources, so clean before packing.

Every source file starts with the Mol\* copyright header and its authors. A change to a file extends the copyright years
to the current year and adds its author's `@author` line.

## Tests

Tests are run by [Vitest](https://vitest.dev) and live in `_test/` folders next to the code. They never reach the
network. A test is in one of three lanes:

| Lane   | What                                                                                 | Command            |
| ------ | ------------------------------------------------------------------------------------ | ------------------ |
| quick  | deterministic, small fixtures, well under a second a test                            | `pnpm test:unit`   |
| medium | tagged `medium`: a second or more, large fixtures, whole sweeps, the native GL suite | `pnpm test:medium` |
| heavy  | tagged `heavy`: wall-clock bounds, scaling, full-size fuzzing, CLIs, Chrome          | `pnpm test:heavy`  |

CI runs the quick and medium lanes on every push; the heavy lane runs nightly. `pnpm test:unit packages/ui` runs one
folder; `pnpm test:watch` runs in watch mode.

The native backends (`gl`, `canvas`, `webgpu`) are not installed by `pnpm install`. Install them into an ignored cache
when you need them:

```sh
pnpm native:install                # gl
pnpm native:install -- --canvas    # gl and canvas, for mvs-render
pnpm native:install -- --webgpu    # gl and webgpu
pnpm test:native                   # the quick and medium lanes with the native backend
pnpm native:run -- node cli/mvs-render/lib/mvs-render.js --help
```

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
