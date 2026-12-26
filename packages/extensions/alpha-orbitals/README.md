# @molstar/alpha-orbitals-extension

Mol* extension for molecular orbitals and electron density computed from basis-set data

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Computes molecular orbitals and electron density from basis-set data (collocation, spherical functions, a GPU path) so
they can be shown as volumes. For plugin authors who add quantum-chemistry data to a viewer.

## Install

```sh
npm install @molstar/alpha-orbitals-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/model@dev @molstar/engine@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/alpha-orbitals>
- Licence: MIT
