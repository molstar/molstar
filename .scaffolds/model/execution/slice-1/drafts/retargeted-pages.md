# Draft: a page given other targets is retargeted

For [slot-lists](../../../design/slot-lists.md); folded into it when agreed.

## R1: the class

`ParticlePagesChange` gains `retargeted`: the pages of the new version that replace a page at the same start whose
particles are the same and whose targets alone changed. "The same particles": the new page's list is of the same line
of moves as the old one's (`Particle.getMove` defined) with the identity move, and of the same count; its
`targetMapping` another (`withTargets`). Why: what a consumer keeps by slot (store pages, layers, marks) stays valid;
only what it keys by target changes, and it is told which pages so.

| Replacement at the same start | Class |
|---|---|
| the same page object | none (unchanged) |
| the same poses' line (`withPoses`), targets the same | `posed` |
| the same particles, identity move, other targets (`withTargets`) | `retargeted` |
| both posed and given other targets | `posed` (written again, its targets with it) |
| anything else | `removed` and `added` |

## R2: its consumer

The one consumer (the graphics page store, `target/paged.ts`, its update's page changes) takes `retargeted` as no
page change: the page's slots, poses and layers are the same. A changed `ParticleTarget` of a known id is the store's
own concern (it resets there until the graphics `slice-3` replaces the member in place).

## R3: the spec

`model.md` §5, Slot lists: the classes of a version's change and their rule, as the table.
