# @molstar/common-server

Shared helpers for the Mol* servers: file access, id normalisation, cloud storage and Swagger UI

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Code the Mol* data servers have in common: file handles and reading, id normalisation, Google Cloud Storage access, and
a Swagger UI entry (`@molstar/common-server/swagger-ui`). Used by the server packages, not an end-user tool.

## Install

```sh
npm install @molstar/common-server@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/servers/common>
- Licence: MIT
