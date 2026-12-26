# @molstar/wwpdb-extension

wwPDB integration for the Mol* plugin: chemical component dictionary preset and struct_conn connections

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Adds the chemical component (CCD) preset and shows a structure's connections from `struct_conn`. Entries:
`@molstar/wwpdb-extension` paths such as `/struct-conn`, and `/struct-plugin` for Struct*.

## Install

```sh
npm install @molstar/wwpdb-extension@dev @molstar/core@dev @molstar/model@dev @molstar/engine@dev @molstar/struct-query-language@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

Its Struct\* entry (`@molstar/wwpdb-extension/struct-plugin`) also needs `@molstar/struct-plugin`: optional peers,
installed only by an app that uses Struct\*.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/wwpdb>
- Licence: MIT
