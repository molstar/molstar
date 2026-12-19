# @molstar/sb-ncbr-extension

SB NCBR extension for Mol*: partial charges and tunnels

Shows the partial charges a file carries, with a colour theme and preset, and tunnels. Entries:
`@molstar/sb-ncbr-extension` for the classic plugin, `/struct-plugin` and `/struct-viewer` for Struct*.

## Install

```sh
npm install @molstar/sb-ncbr-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/io@dev @molstar/model@dev @molstar/plugin@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

Its Struct\* entry (`@molstar/sb-ncbr-extension/struct-plugin`) also needs `@molstar/struct-plugin`,
`@molstar/struct-viewer`, `@molstar/ui`: optional peers, installed only by an app that uses Struct\*.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/sb-ncbr>
- Licence: MIT
