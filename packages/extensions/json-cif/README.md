# @molstar/json-cif-extension

Mol* extension for a JSON encoding of CIF, for editing molecule graphs

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

A JSON encoding of the CIF data format, with a parser and encoder, aimed at molecule editing. It includes
`JSONCifLigandGraph`, which edits molecular graphs held in `atom_site` and `molstar_bond_site` categories.

## Install

```sh
npm install @molstar/json-cif-extension@dev @molstar/core@dev @molstar/io@dev @molstar/model@dev @molstar/engine@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/json-cif>
- Licence: MIT
