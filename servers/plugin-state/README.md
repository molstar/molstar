# @molstar/plugin-state-server

Server that stores and serves Mol* plugin states for the Viewer's state sharing

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

A small Express server that stores and serves plugin states, used for the Viewer's state sharing. Start it with the
`plugin-state` command, e.g. `plugin-state --working-folder ./states --port 1339`.

## Install

```sh
npm install @molstar/plugin-state-server@dev
```

Commands: `plugin-state` (`npx plugin-state --help` once installed).

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/servers/plugin-state>
- Licence: MIT
