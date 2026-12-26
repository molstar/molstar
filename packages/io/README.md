# @molstar/io

Read and write molecular file formats in JavaScript: mmCIF, BinaryCIF, PDB, SDF, MOL2, CCP4, XTC and more.

A layer under the viewers. For a molecule in a web page, start with
[`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Parses and writes file formats as plain data (a parsed CIF file, a format's own tables and columns) and never builds
models from it; that is `@molstar/model`. It covers CIF and BinaryCIF reading and writing, schemas and BGZF with TBI and
CSI indexes, and depends on `@molstar/core` only. Import from its subpaths, e.g. `@molstar/io/reader/...` and
`@molstar/io/writer/...`.

## Install

```sh
npm install @molstar/io@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/io>
- Licence: MIT
