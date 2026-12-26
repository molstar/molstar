# @molstar/model

Molecular structures as data in JavaScript: chains, residues, assemblies, secondary structure, contacts, surface areas,
queries.

A layer under the viewers. For a molecule in a web page, start with
[`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Molecular data without graphics: files become models (atoms, coarse elements, coordinates), models become structures
(units, operators, assemblies, bonds), and loci and queries select their parts. It also holds volumes, particle lists,
sequences and the custom-property framework. It depends on `@molstar/core`, `@molstar/io` and
`@molstar/struct-query-language`, never on graphics or the plugin; import from subpaths such as
`@molstar/model/model/...` and `@molstar/model/formats/...`.

## Install

```sh
npm install @molstar/model@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/model>
- Licence: MIT
