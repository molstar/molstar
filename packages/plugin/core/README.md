# @molstar/plugin

Mol* plugin runtime: the plugin context, state, behaviors, builders and the default registry and spec

The plugin runtime: `PluginContext`, its registries, state transforms, builders and behaviors, with the default plugin
spec. It has no UI of its own; app and extension authors compose it explicitly, and `@molstar/plugin-ui` and
`@molstar/plugin-headless` build on it. Import from subpaths that follow its source folders, e.g.
`@molstar/plugin/context`.

## Install

```sh
npm install @molstar/plugin@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/plugin/core>
- Licence: MIT
