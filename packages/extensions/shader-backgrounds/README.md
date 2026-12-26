# @molstar/shader-backgrounds-extension

Mol* extension for canvas backgrounds drawn by a fragment shader, with presets

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Backgrounds drawn by a fragment shader, a choice of presets an app can extend, with the time, pointer and camera as
inputs. Built as an underlay effect on the canvas's effect API with a program written at runtime.

## Install

```sh
npm install @molstar/shader-backgrounds-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/engine@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/shader-backgrounds>
- Licence: MIT
