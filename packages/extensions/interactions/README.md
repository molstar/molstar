# @molstar/interactions-extension

Mol* extension that computes and shows molecular interactions, from the structure or custom data

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Contains the code for computing interactions, a model for them (also loadable from custom data), state transforms and
visuals. For plugin authors who want interactions as a representation.

## Install

```sh
npm install @molstar/interactions-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/model@dev @molstar/engine@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/interactions>
- Licence: MIT
