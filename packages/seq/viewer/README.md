# @molstar/seq-viewer

Seq*: the sequence viewer with DOM-free models, Canvas2D and SVG backends, and a default UI

The Seq* viewer, composed from an explicit spec of registry entries, behaviours, bindings and ports. Interaction state
lives in DOM-free models on `@molstar/core/reactive`; it draws `@molstar/seq-core`'s draw lists on a Canvas2D, and its
default UI is built on `@molstar/ui`. Entries include `@molstar/seq-viewer/models`, `/behaviors`, `/canvas` and
`/ports`.

## Install

```sh
npm install @molstar/seq-viewer@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/seq/viewer>
- Licence: MIT
