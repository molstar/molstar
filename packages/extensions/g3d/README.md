# @molstar/g3d-extension

Mol* extension that reads the G3D genome 3D model format

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Reads `.g3d` genome-model files and offers an action to load one from a URL, with query symbols for haplotype,
chromosome and region. It has a Struct* entry, `@molstar/g3d-extension/struct-plugin`.

## Install

```sh
npm install @molstar/g3d-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/io@dev @molstar/model@dev @molstar/engine@dev @molstar/struct-query-language@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

Its Struct\* entry (`@molstar/g3d-extension/struct-plugin`) also needs `@molstar/struct-plugin`: optional peers,
installed only by an app that uses Struct\*.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/g3d>
- Licence: MIT
