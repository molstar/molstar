# @molstar/dnatco-extension

Mol* extension for DNATCO nucleic-acid annotations: NtC confal pyramids and tube

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Shows DNATCO's NtC annotations read from the mmCIF file: the confal pyramids and the NtC tube, with colour themes and
presets. Entries: `@molstar/dnatco-extension` for the classic plugin and `/struct-plugin` for Struct*.

## Install

```sh
npm install @molstar/dnatco-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/io@dev @molstar/model@dev @molstar/engine@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

Its Struct\* entry (`@molstar/dnatco-extension/struct-plugin`) also needs `@molstar/struct-plugin`: optional peers,
installed only by an app that uses Struct\*.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/dnatco>
- Licence: MIT
