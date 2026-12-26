# @molstar/engine-headless

Make images of molecules in Node, without a browser.

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Runs a Mol* plugin in Node with a canvas host, for rendering images from scripts and tools. It provides the headless
plugin context and a screenshot helper; the native GL and canvas modules are supplied by the caller. Used by Node
scripts and the command-line renderers.

## Install

```sh
npm install @molstar/engine-headless@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/engine/headless>
- Licence: MIT
