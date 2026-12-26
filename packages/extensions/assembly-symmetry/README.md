# @molstar/assembly-symmetry-extension

Mol* extension for assembly symmetry: RCSB PDB annotation, axes in 3D and cluster colouring

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Shows the symmetry annotation of a PDB assembly (from RCSB PDB, or PDBe when configured), its axes in 3D, and a colour
theme by symmetry cluster. Entries: `@molstar/assembly-symmetry-extension` for the classic plugin, `/ui`, and lazy
Struct* entries `/struct-plugin` and `/struct-viewer`.

## Install

```sh
npm install @molstar/assembly-symmetry-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/model@dev @molstar/engine@dev @molstar/plugin-ui-v5@dev @molstar/struct-query-language@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

Its Struct\* entry (`@molstar/assembly-symmetry-extension/struct-plugin`) also needs `@molstar/struct-plugin`,
`@molstar/struct-viewer`, `@molstar/ui`: optional peers, installed only by an app that uses Struct\*.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/assembly-symmetry>
- Licence: MIT
