# @molstar/model-archive-extension

Mol* extension for Model Archive quality: pLDDT and QMEAN themes and predicted aligned error

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Shows a model's quality metrics (pLDDT, QMEAN from ModelCIF) as colour themes, and the predicted aligned error read from
ModelCIF, Model Archive or AlphaFold DB. Entries: `@molstar/model-archive-extension` for the classic plugin, and
`/struct-plugin` and `/struct-viewer` for Struct*.

## Install

```sh
npm install @molstar/model-archive-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/io@dev @molstar/model@dev @molstar/engine@dev @molstar/struct-query-language@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each. The classic UI's plot (`quality-assessment/pairwise/ui`) also needs
`@molstar/plugin-ui-v5@dev` and `react`.

Its Struct\* entry (`@molstar/model-archive-extension/struct-plugin`) also needs `@molstar/struct-plugin`,
`@molstar/struct-viewer`, `@molstar/ui`: optional peers, installed only by an app that uses Struct\*.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/model-archive>
- Licence: MIT
