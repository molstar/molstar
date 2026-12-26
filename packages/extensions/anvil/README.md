# @molstar/anvil-extension

Mol* extension for ANVIL membrane orientation, with entries for Struct*

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Computes a structure's membrane orientation locally with the ANVIL algorithm and draws the membrane. It has a Mol*
plugin behavior and lazy Struct* entries, `@molstar/anvil-extension/struct-plugin` and `/struct-viewer`. Also used by
`@molstar/membrane-orientation-server`.

## Install

```sh
npm install @molstar/anvil-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/model@dev @molstar/engine@dev @molstar/struct-query-language@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

Its Struct\* entry (`@molstar/anvil-extension/struct-plugin`) also needs `@molstar/struct-plugin`,
`@molstar/struct-viewer`, `@molstar/ui`: optional peers, installed only by an app that uses Struct\*.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/anvil>
- Licence: MIT
