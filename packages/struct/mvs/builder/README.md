# @molstar/mvs-builder

Write MolViewSpec documents: molecular scenes and stories as JSON that Mol* shows.

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

```js
import { MVSData } from '@molstar/mvs-builder';

const mvs = MVSData.createBuilder();
const structure = mvs
  .download({ url: 'https://models.rcsb.org/1cbs.bcif' })
  .parse({ format: 'bcif' })
  .assemblyStructure();
structure.component({ selector: 'polymer' }).representation({ type: 'cartoon' }).color({ color: 'steelblue' });
structure.component({ selector: 'ligand' }).representation({ type: 'ball_and_stick' });

const data = mvs.getState();
console.log(MVSData.validationIssues(data) ?? MVSData.toMVSJ(data)); // what is wrong, or the document
```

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
