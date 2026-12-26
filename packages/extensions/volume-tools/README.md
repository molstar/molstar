# @molstar/volume-tools-extension

Mol* extension for volume tools: masks, segmentation and soft masks

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Tools for volumes: a mask behaviour, a segmentor, candidate computation, view selection, soft masks and voxel labels.
Entries: `@molstar/volume-tools-extension/mask`, `/segmentor` and others.

## Install

```sh
npm install @molstar/volume-tools-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/model@dev @molstar/engine@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/volume-tools>
- Licence: MIT
