# @molstar/kinemage-extension

Mol* extension that reads and draws the kinemage (.kin) format

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Reads kinemage files (`.kin`) and draws their lists as shapes. Entries: `@molstar/kinemage-extension` for the classic
plugin, `/ui`, and `/struct-plugin`, `/struct-viewer` for Struct*.

## Install

```sh
npm install @molstar/kinemage-extension@dev @molstar/core@dev @molstar/graphics@dev @molstar/io@dev @molstar/model@dev @molstar/engine@dev @molstar/plugin-ui-v5@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers: install them at the same version, so the
app has one copy of each.

Its Struct\* entry (`@molstar/kinemage-extension/struct-plugin`) also needs `@molstar/struct-plugin`,
`@molstar/struct-viewer`, `@molstar/ui`: optional peers, installed only by an app that uses Struct\*.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/kinemage>
- Licence: MIT
