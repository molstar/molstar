# @molstar/membrane-orientation-server

Server that computes membrane orientations with the ANVIL algorithm over HTTP

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

An HTTP server for membrane orientation, using the ANVIL algorithm from `@molstar/anvil-extension`. The package has no
command; run `lib/server.js` with Node (`--help` lists the options). For deployments that want orientations computed
server-side.

## Install

```sh
npm install @molstar/membrane-orientation-server@dev
```

Command: `membrane-orientation-server` (`npx membrane-orientation-server --help` once installed).

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/servers/membrane-orientation>
- Licence: MIT
