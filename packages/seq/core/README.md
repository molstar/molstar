# @molstar/seq-core

Sequence views as data: describe tracks and alignments, read FASTA, GFF3, BED, VCF, bigWig, GenBank, write SVG.

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

The sequence viewer's core, free of any DOM: the SeqViewSpec language and builder, the coordinate model, the source
protocol and data store, queries, the resolve passes and draw lists, and the SVG and recording backends. Entries include
`@molstar/seq-core/lang`, `@molstar/seq-core/resolve` and `@molstar/seq-core/query`. Used by anything that reads or
renders a Seq* spec.

## Install

```sh
npm install @molstar/seq-core@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/seq/core>
- Licence: MIT
