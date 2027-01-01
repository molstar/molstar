---
title: The workspace
description: 'Working in the Mol* v6 repository: setting up, the pnpm workspace and its rules, everyday commands.'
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

| Folder                                     | What                                                                                                                                                                                   |
| ------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `packages/core`, `io`, `model`, `graphics` | the library layers                                                                                                                                                                     |
| `packages/engine/{core,headless}`          | `@molstar/engine`, `@molstar/engine-headless`: the plugin engine and Node capture                                                                                                      |
| `packages/ui/{core,v5}`                    | `@molstar/ui`, the shared UI of Struct\* and Seq\*; `@molstar/plugin-ui-v5`, the classic React UI                                                                                      |
| `packages/struct/*`, `packages/seq/*`      | Struct\* and Seq\*; with Struct\*, the structure query languages (`query-language`) and MolViewSpec (`mvs/{builder,runtime}`), libraries that the layers and the classic stack use too |
| `packages/extensions/*`                    | the extensions                                                                                                                                                                         |
| `apps/`, `examples/`                       | the apps (Viewer, Struct\* viewer, Mesoscale Explorer, ...) and examples                                                                                                               |
| `cli/`, `servers/`                         | command-line packages and servers                                                                                                                                                      |
| `distributions/molstar`                    | the `molstar` browser distribution                                                                                                                                                     |
| `smoke/`                                   | checks of the packed packages as an outside consumer would use them                                                                                                                    |
| `apps/docs`, `storybook/`                  | this site, and the UI Storybook                                                                                                                                                        |

An area gets a folder once it has more than one package (`packages/<area>/<package>`, `core` for its base package); the
layers stay flat until one grows a second. Folders can move in any release; package names are published.

Imports go one way, `engine → graphics → model → io → core`. A package imports only what its `package.json` declares,
through the other package's exports, never by a path into its `src/`. Inside the workspace, the `molstar-src` export
condition resolves packages to their TypeScript sources, so tests and app builds need no library build first. A new
package goes into `scripts/workspace/inventory.json` and the root `tsconfig.json` references; `pnpm check:workspace`
checks the boundaries, the exports and the inventory.

A prebuilt WebAssembly binary comes from an npm package of its own, which the package or app that uses it depends on:
none is committed here, and the build compiles none. That package says what the binary is built from (the source and its
version), the command that builds it and its licence, so anyone can build it again and compare. An app copies the
`.wasm` beside its entries with `molstar.copy` in its `package.json`; the build adds the package's licence to the app's
`THIRD-PARTY-LICENSES.txt`.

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
pnpm clean:stale                 # what lib/ folders still have of sources that are gone
```

`pnpm clean` removes generated `lib/` and `build/` output; `pnpm rebuild` cleans, then builds. `tsc -b` does not delete
the output of removed sources: `pnpm clean:stale` does, after a pull or a rename.

## Vulnerable dependencies

CI checks the dependencies against the GitHub Advisory Database (`.github/workflows/security.yml`): a pull request fails
on a vulnerable version it adds, and the whole lockfile is audited nightly. `pnpm audit` runs the same audit locally. To
fix a finding, raise the version in `pnpm-workspace.yaml`: in the catalog, or as an override for a transitive
dependency, with a comment that says when the override can go. When the ranges already allow the fixed release,
`pnpm update -r --depth Infinity --no-save <package>` moves the lockfile alone.

Every source file starts with the Mol\* copyright header and its authors. A change to a file extends the copyright years
to the current year and adds its author's `@author` line.
