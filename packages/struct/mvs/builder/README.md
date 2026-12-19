# @molstar/mvs-builder

MolViewSpec builder for Mol*: build, validate and export MVS documents without a plugin

The standalone MolViewSpec package: the format's trees and schema, a builder for MVS documents, MolScript validation and
export (MVSJ, MVSX). It has no plugin dependency and ships the `mvs-validate` and `mvs-print-schema` commands. Used by
Node scripts and web apps that write MolViewSpec; `@molstar/mvs` loads such documents into a plugin.

## Install

```sh
npm install @molstar/mvs-builder@dev
```

Commands: `mvs-validate`, `mvs-print-schema` (`npx mvs-validate --help` once installed).

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/struct/mvs/builder>
- Licence: MIT
