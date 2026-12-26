# @molstar/debug-helpers-extension

Mol* extension with canvas debug helpers: bounding spheres, clip objects, normals and edges

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Draws v5's five canvas helpers over the scene (bounding spheres, clip objects, mesh normals, image edges, direct-volume
edges), switched on in the settings. Entries: `@molstar/debug-helpers-extension` for the classic plugin, and
`/struct-plugin` and `/struct-viewer` for Struct*. For developers debugging rendering.

## Install

```sh
npm install @molstar/debug-helpers-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/engine@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

Its Struct\* entry (`@molstar/debug-helpers-extension/struct-plugin`) also needs `@molstar/struct-plugin`,
`@molstar/struct-viewer`, `@molstar/ui`: optional peers, installed only by an app that uses Struct\*.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/debug-helpers>
- Licence: MIT
