# @molstar/plugin-extension

Mol* plugin extension: the programmatic loaders and view model behind the Viewer API

Holds the loaders (model and coordinate URLs and similar), interactivity helpers and a view model with a React entry
(`@molstar/plugin-extension/react`). Viewer authors use it to load data and drive selection and highlight from code.

## Install

```sh
npm install @molstar/plugin-extension@dev @molstar/core@dev @molstar/model@dev @molstar/mvs@dev @molstar/mvs-builder@dev @molstar/plugin@dev @molstar/plugin-ui@dev @molstar/query-language@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/plugin>
- Licence: MIT
