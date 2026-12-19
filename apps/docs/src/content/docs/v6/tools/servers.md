---
title: Servers
description: The Mol* v6 server packages and their commands; what they serve is as in v5.
---

The servers are Node packages of their own in v6, each with its commands. What they serve, their APIs and their options
are unchanged from v5, so the v5 pages remain the reference for those. Install a server in a project and run its
commands with `npx`, or with `node` and the command's path in `node_modules/.bin`.

| Package                                | Commands                                                        | Details                                                                |
| -------------------------------------- | --------------------------------------------------------------- | ---------------------------------------------------------------------- |
| `@molstar/model-server`                | `model-server`, `model-server-query`, `model-server-preprocess` | [Model server](/docs/v5/data-access-tools/model-server/)               |
| `@molstar/volume-server`               | `volume-server`, `volume-server-query`, `volume-server-pack`    | [Volume server](/docs/v5/data-access-tools/volume-server/)             |
| `@molstar/plugin-state-server`         | `plugin-state`                                                  | [Plugin state server](/docs/v5/data-access-tools/plugin-state-server/) |
| `@molstar/membrane-orientation-server` | none; run `lib/server.js`                                       | below                                                                  |

```sh
npm install @molstar/model-server@dev
npx model-server --help
```

Where a v5 page runs a script from the `molstar` package's `lib/` folder (`node lib/commonjs/servers/model/server`), use
the command above instead; its arguments are the same. Node 22.13 or later.

## Model server

```sh
npx model-server --cfgTemplate > config.json   # a configuration to start from
npx model-server --cfg config.json
```

`model-server-preprocess` adds custom data to CIF files and converts them to BinaryCIF, and `model-server-query` runs a
query from the command line without a server.

## Volume server

`volume-server-pack` packs density data (X-ray `2fofc` and `fofc` maps, or an EM map) into the server's format,
`volume-server` serves it, and `volume-server-query` queries packed files locally.

```sh
npx volume-server-pack --help
npx volume-server --idMap em './em/${id}.mdb' --idMap x-ray './xray/${id}.mdb'   # where packed files are, by type
```

The server needs at least one `--idMap`.

## Plugin state server

Stores and serves plugin states for the Viewer's state sharing:

```sh
npx plugin-state --working-folder ./states --port 1339
```

## Membrane orientation server

Computes membrane orientations with the ANVIL algorithm (`@molstar/anvil-extension`) over HTTP:

```sh
npm install @molstar/membrane-orientation-server@dev
npx membrane-orientation-server --help
```

Its options include `--defaultPort`, `--apiPrefix` and `--bcifSource`, where it loads structures from.
