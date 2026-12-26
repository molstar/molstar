# @molstar/mvs-render-cli

Command-line tool that renders images from MolViewSpec files (`mvs-render`)

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Provides the `mvs-render` command, which renders images from MolViewSpec files in Node, and a converter from MVSJ to
MVSX. It needs the native `gl` and `canvas` packages installed alongside. For scripts and pipelines that produce images
without a browser.

## Install

```sh
npm install @molstar/mvs-render-cli@dev
```

Commands: `mvs-render` (`npx mvs-render --help` once installed).

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/cli/mvs-render>
- Licence: MIT
