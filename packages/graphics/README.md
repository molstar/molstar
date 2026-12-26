# @molstar/graphics

Mol* graphics: WebGL and WebGPU rendering, geometry, themes, representations and the Canvas3D

A layer under the viewers. For a molecule in a web page, start with
[`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

The canvas, its passes and effects, and the GL layer under them (WebGL and WebGPU), with geometry, themes and
representations on top. It is the layer between `@molstar/model` and `@molstar/engine`, for plugin and app authors who
need the renderer directly. Main entries include `@molstar/graphics/canvas3d/canvas3d` and
`@molstar/graphics/gl/context`.

## Install

```sh
npm install @molstar/graphics@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/graphics>
- Licence: MIT
