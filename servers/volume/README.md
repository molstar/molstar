# @molstar/volume-server

Mol* Volume Server: serves X-ray and EM density data over HTTP, with packing tools

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

The Mol* Volume Server, which serves density data (X-ray maps and EM maps) over HTTP. It provides `volume-server`,
`volume-server-query` (query packed files locally) and `volume-server-pack` (pack density data into the server's
format). For people running their own density data service.

## Install

```sh
npm install @molstar/volume-server@dev
```

Commands: `volume-server`, `volume-server-query`, `volume-server-pack` (`npx volume-server --help` once installed).

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/servers/volume>
- Licence: MIT
