# @molstar/mvs

MolViewSpec runtime for Mol*: load MVSJ and MVSX documents into a plugin as state snapshots

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Loads MolViewSpec documents (MVSJ, MVSX) into a Mol* plugin as plugin state snapshots, including animations. The format
and the builder are in `@molstar/mvs-builder`, which this package re-exports as `@molstar/mvs/mvs-data`. Plugin and app
authors use `@molstar/mvs/load`: `loadMVS` opens a document or a story and replaces what is shown. `loadMVSDocument`
(`@molstar/mvs/load-document`) is for a document an app writes again as its state changes: an update writes what the
document says differently from the last one, and leaves what people and the app changed or added. Give a node that is
updated often, or that the app builds on, a `ref`: it is then never taken for one that looks alike.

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
