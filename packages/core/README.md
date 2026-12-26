# @molstar/core

Mol* core: data structures, math, tasks, reactive state and the state tree, shared by every layer

A layer under the viewers. For a molecule in a web page, start with
[`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

The base layer of Mol*, imported by the other packages and importing none of them. It holds data structures (tables,
integer sets, intervals), maths, sequence alignment, reactive states, tasks, the state tree and `repr`, the tree core
that languages are written on. Library and plugin authors import from its folders, e.g. `@molstar/core/state`,
`@molstar/core/reactive` and `@molstar/core/repr/tree`.

## Install

```sh
npm install @molstar/core@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/core>
- Licence: MIT
