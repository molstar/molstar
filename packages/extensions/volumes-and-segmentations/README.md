# @molstar/volumes-and-segmentations-extension

Mol* extension for volumes and segmentations (VolSeg) entries and their UI

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Loads and shows volume and segmentation entries, with entry data and parameters for loading them. Entries:
`@molstar/volumes-and-segmentations-extension` and `/ui`.

## Install

```sh
npm install @molstar/volumes-and-segmentations-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/io@dev @molstar/model@dev @molstar/engine@dev @molstar/plugin-ui-v5@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/volumes-and-segmentations>
- Licence: MIT
