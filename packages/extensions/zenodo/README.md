# @molstar/zenodo-extension

Mol* extension that imports a Zenodo record's files into the plugin

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Zenodo Import: lists a record's files (by id, DOI or link) and loads them as structures, trajectories, volumes or ZIP
archives. Entries: `@molstar/zenodo-extension` for the classic plugin, `/ui`, and `/struct-plugin`, `/struct-viewer` for
Struct*.

## Install

```sh
npm install @molstar/zenodo-extension@dev @molstar/core@dev @molstar/engine@dev @molstar/plugin-ui-v5@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

Its Struct\* entry (`@molstar/zenodo-extension/struct-plugin`) also needs `@molstar/struct-plugin`,
`@molstar/struct-viewer`, `@molstar/ui`: optional peers, installed only by an app that uses Struct\*.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/zenodo>
- Licence: MIT
