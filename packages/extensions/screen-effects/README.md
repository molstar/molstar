# @molstar/screen-effects-extension

Mol* extension with screen effects for the canvas, written on graphics' effect API

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Screen effects of the canvas, such as chromatic aberration, written outside `@molstar/graphics` on its public
`ScreenEffect` API. Each is a descriptor the canvas lists, with a plugin registry entry. For app authors who want extra
post-processing.

## Install

```sh
npm install @molstar/screen-effects-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/engine@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/screen-effects>
- Licence: MIT
