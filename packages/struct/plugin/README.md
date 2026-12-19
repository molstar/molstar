# @molstar/struct-plugin

Struct*: the headless structure plugin over the Mol* plugin engine

Struct*'s headless plugin, built on `@molstar/engine`'s `PluginContext`: ports, models, commands and features, composed
from an explicit spec. Main entries are `@molstar/struct-plugin` (`createStructPlugin`, the minimal spec),
`@molstar/struct-plugin/default` (the default spec and optional features) and `@molstar/struct-plugin/loci`. For app
authors and for Node scripts that drive a structure plugin without a UI.

## Install

```sh
npm install @molstar/struct-plugin@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/struct/plugin>
- Licence: MIT
