# @molstar/engine

Mol* plugin engine: PluginContext, the state tree, transforms, formats, builders and behaviors; Struct* and the classic
UI run on it

A layer under the viewers. For a molecule in a web page, start with
[`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

The plugin runtime: `PluginContext`, its registries, state transforms, builders and behaviors, with the default plugin
spec. It has no UI of its own; app and extension authors compose it explicitly, and `@molstar/plugin-ui-v5` and
`@molstar/engine-headless` build on it. Import from subpaths that follow its source folders, e.g.
`@molstar/engine/context`.

## Install

```sh
npm install @molstar/engine@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/engine/core>
- Licence: MIT
