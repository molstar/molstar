# @molstar/model-server

Mol* Model Server: serves structure data and queries over HTTP, with preprocessing tools

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

The Mol* Model Server, which serves structures and query results over HTTP. It provides the commands `model-server`,
`model-server-query` (run a query without a server) and `model-server-preprocess` (add custom data and convert to
BinaryCIF). For people running their own structure data service.

## Install

```sh
npm install @molstar/model-server@dev
```

Commands: `model-server`, `model-server-query`, `model-server-preprocess` (`npx model-server --help` once installed).

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/servers/model>
- Licence: MIT
