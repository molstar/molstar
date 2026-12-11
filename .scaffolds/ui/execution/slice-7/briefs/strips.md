# Lane STRIPS: a cap per edge, a band's header, contributions by state

**Model**: strong. Branch `ui7/strips`. Beside you: STAGE (placements, `region-view.tsx`, `stage/stage.tsx`, its own
members in `shell-model.ts`/`shell-types.ts`), LINE (`stage/toolbar-line*`, `status/`), COUNT (core). Put your members
of `shell-model.ts` and `shell-types.ts` in blocks of their own (after the existing members, a comment line before
them) so the orchestrator's merge is clean.

**Why**: shell design D10's "A cap per edge" and "A band's header", D7's "Contributions by state".

**Read first**: `.scaffolds/ui/design/shell.md` D7, D10; `shell/_spec/README.md` § 2 (Visible flags) and § 2.1 (Bands);
the code: `shell/bands.ts`, `shell/band-view.tsx` (`BandEnd`), `shell/view-registry.ts`, `shell/give-way.ts`,
`shell/shell-types.ts` (`ShellViewDef.band`, `order`, `visible`), `shell/dock-tree.tsx` (tabs order).

**You own**: `shell/bands.ts`, `shell/band-view.tsx` and its css, `shell/view-registry.ts`, `shell/give-way.ts`, your
members in `shell-model.ts`/`shell-types.ts`/the labels, their tests and stories; shell spec § 2 and § 2.1's bands.

**Items**, a commit each (pinning tests first: a band's fold, its menu and Struct\*'s band as built):

1. **`ShellOptions.band.maxOpen`** (per edge, reactive): opening one more folds the edge's oldest opened (session
   order); `place`'s result `{ ok: true, changed, folded?: ViewRef[] }` (`PlaceResult` is STAGE's file: add `folded`
   in the type file, where `PlaceResult` is declared, in your block, and fill it in `bands.ts`; if `place` itself must
   change, make the smallest change and name it); a lower cap folds the oldest at once.
2. **`band.header?: BandHeader`** (`subtitle?` a state, `controls?(): Child`): a 28 px line, the icon and name, the
   controls, the edge's bands as one icon menu (those that may lie there, ticked while open; a row opens or folds),
   the fold (folded: the header line alone, the body away), the close (hidden in place); the end chrome's fold not
   drawn with a header; labels in `ShellLabels`. Keys and focus after close tested.
3. **`order` as a state** (`MaybeReactive<number>`): a change moves the tab and rail button only (active view, fold,
   sizes kept); a view hidden then shown comes back in its place with its fold, size and body's scroll kept (a test
   each; the scroll by `scrollTop` kept on its kept body).
4. **A header over a dark stage**: a band with a header keeps the surface's tone and ink (its words read over a dark
   ground; a story with a dark stage).
5. **Contributions that come and go, the shell's points**: views, bands and rail items take a registration that
   returns its undo (`registerViews` already adds: give it its undo, and the same for bands and rail items), a
   module that registers nothing draws nothing; unregistered, the view leaves as a hidden one does (its group shows
   the next). LINE builds the line's points the same way: keep one shape (if LINE's report is not yet in, pick
   `register(...): () => void` and say so). Spec lead "Contributions that come and go" in shell spec § 2.
6. **Spec and stories**: shell spec § 2.1 bold lead "A cap per edge" and "A band's header", § 2 bold lead
   "Contributions by state"; a story `Shell/Bands/Headers` (three bands at the top with headers, a cap of two, the
   edge menu) and an order-by-state story.

**Budget**: the shell view at most +5 kB together with STAGE (274.1 kB at the start): yours about +2 kB.

**Checks**: also `pnpm test:medium` (Struct\*'s band).
