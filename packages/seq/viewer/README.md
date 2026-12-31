# @molstar/seq-viewer

Show sequences, alignments and genome tracks in a web page: features, variants, conservation, trees; zoom from a
chromosome to a letter.

```js
import { mountSequence } from '@molstar/seq-viewer/mount-sequence';

const view = mountSequence('app', 'MPNFSGNWKIIRSENFEELLK'); // an element or its id; letters, or a SeqViewSpec
const { ok, issues } = await view.ready;
if (!ok) console.warn(issues);
```

## You need this, use that

| You need                                                                                         | Use                                                                                                          |
| ------------------------------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------ |
| letters, or a view described as a SeqViewSpec                                                    | `mountSequence` of `/mount-sequence`; `view.update(…)` shows another                                         |
| the sequence of a structure in the page, linked with it                                          | `mountSequence('app', view)` of `@molstar/struct-viewer/mount-sequence`, or of `molstar`                     |
| a viewer you compose, its commands and models                                                    | `createSeqViewer`                                                                                            |
| only some of what it draws                                                                       | `LettersRegistry` of `/headless` as its `registry`, `RingsPart` and others of `/parts/…` in its `extensions` |
| a SeqViewSpec written in code, or its picture as SVG                                             | `createSeqSpec` of `@molstar/seq-core/lang`, `renderSvg` of `@molstar/seq-core/render/render-svg`            |
| what the view says: several chains on one axis, alignments, maps, groups, rings, colors by place | the map of needs in the README of `@molstar/seq-core`: look there before you build it of your own            |
| tracks named beside a structure in Struct\*                                                      | `config: { sequence: { trackNames: true } }` and `data.load-svs`                                             |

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
