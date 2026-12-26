# @molstar/cifschema-cli

Command-line tool that generates Mol* schemas from CIF dictionaries (`cifschema`)

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Provides the `cifschema` command, which reads a CIF dictionary and writes a schema, using the dictionary's version and
namespace. For maintainers and tool authors who need CIF schemas for custom categories.

## Install

```sh
npm install @molstar/cifschema-cli@dev
```

Commands: `cifschema` (`npx cifschema --help` once installed).

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/cli/cifschema>
- Licence: MIT
