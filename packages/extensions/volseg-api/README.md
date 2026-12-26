# @molstar/volseg-api-extension

Mol* client code for the volumes and segmentations (VolSeg) API

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Data types and helpers for the VolSeg API, such as choosing a detail level. Used by the VolSeg and mesh extensions; has
no UI of its own.

## Install

```sh
npm install @molstar/volseg-api-extension@dev @molstar/core@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/volseg-api>
- Licence: MIT
