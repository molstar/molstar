# @molstar/mvs

MolViewSpec runtime for Mol*: load MVSJ and MVSX documents into a plugin as state snapshots

Loads MolViewSpec documents (MVSJ, MVSX) into a Mol* plugin as plugin state snapshots, including animations. The format
and the builder are in `@molstar/mvs-builder`, which this package re-exports as `@molstar/mvs/mvs-data`. Plugin and app
authors use `@molstar/mvs/load`.

## Install

```sh
npm install @molstar/mvs@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/struct/mvs/runtime>
- Licence: MIT
