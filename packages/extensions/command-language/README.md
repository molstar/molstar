# @molstar/command-language-extension

Mol* extension that runs PyMOL and VMD commands in Struct*

Lets people type PyMOL or VMD commands (`show sticks, ligand`, `mol addrep top`) in Struct*, doing the same thing in
Mol* or saying that it cannot. The language layer imports only `@molstar/core` and `@molstar/struct-query-language`.
Entries: `/struct-plugin`, `/struct-viewer` and `/struct/console-view`.

## Install

```sh
npm install @molstar/command-language-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/model@dev @molstar/engine@dev @molstar/struct-query-language@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

Its Struct\* entry (`@molstar/command-language-extension/struct-plugin`) also needs `@molstar/struct-plugin`,
`@molstar/struct-viewer`, `@molstar/ui`: optional peers, installed only by an app that uses Struct\*.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/command-language>
- Licence: MIT
