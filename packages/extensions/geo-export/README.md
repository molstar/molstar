# @molstar/geo-export-extension

Mol* extension that exports the scene's geometry as GLB, OBJ and similar mesh files

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Exports the geometry of the scene's render objects to mesh files; the sources include GLB and OBJ exporters. Entries:
`@molstar/geo-export-extension` for the classic plugin, `/ui`, and `/struct` for Struct*.

## Install

```sh
npm install @molstar/geo-export-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/io@dev @molstar/engine@dev @molstar/plugin-ui-v5@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

Its Struct\* entry (`@molstar/geo-export-extension/struct-plugin`) also needs `@molstar/struct-plugin`: optional peers,
installed only by an app that uses Struct\*.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/geo-export>
- Licence: MIT
