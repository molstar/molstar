# Remarks: comments and a tool's data ride on any node, kept by every spelling and patch, outside the meaning hash and inside a second one

## Intent

A spec written by hand has comments; a spec an editor keeps has its tool's data (a fold, a cursor, a layout hint).
Both must survive a save through any spelling and any edit, and neither may change what the spec means: a comment
edited must not re-run what a holder computed from the tree, nor fail a replay keyed on its hash. So the tree carries
**remarks** beside its meaning, and two hashes: the **meaning hash** (`hashNode`) and a **remark hash** over
the remarks. A holder that computes reads the first; a holder that saves or diffs reads both (R5).

## Precedents

- rewrite-clj and Roslyn's trivia: taken, comments as data attached to the syntax they precede, kept through edits;
  not taken, whitespace as data (the printing is canonical).
- Jupyter's cell metadata and VS Code's notebook outputs: taken, a tool's data beside the content, outside its
  identity for execution; not taken, outputs (derived data stays out of the tree, §derived-data-outside).
- Git's content addressing: taken, a revision whose content changed is a revision even when nothing a build reads
  changed; the build's key is another hash.

## Decision

### M1 A remark and where it sits

```ts
// tree/node.ts
export interface Node { /* kind, id, params, custom, children, args */ readonly remarks?: readonly Remark[] }
export interface Remark {
  /** A word: `comment` is the text spellings' `;`; any other is a tool's (`editor`, `ext:layout`). */
  readonly type: string;
  readonly text?: string;          // a comment's text, lines joined by `\n`
  readonly data?: ValueRecord;     // a tool's data: any value, kept, never validated
  readonly at: RemarkAnchor;
}
export type RemarkAnchor =
  | 'head' | 'tail'
  | { readonly key: string; readonly where?: Where }   // before a param (default) or a custom key
  | { readonly arg: number };                          // before a data form's positional value
```

- **`head`**: before the node's own form (a comment line above a child is the child's head remark, so it travels with
  the child on a move); **`{ key, where? }`**: before a param or a custom key; **`{ arg }`**: before a data form's
  positional value; **`tail`**: after the node's last item. Order among remarks with one anchor is kept.
- **Any node carries remarks**: an addressed node, a node in a slot, a data form in a list or in args (the authors, 2026-12-08: "Agree all four").
- **An anchor stays as written**: a remark whose `{ key }` is unset or whose `{ arg }` is gone keeps its anchor, and
  the printers place it at the tail; set the key again and it is back in place. No op moves a remark, so every
  inverse restores the remarks with the rest.
- **Never validated, never normalized, never a ref**: an address atom in a remark's data is data (a remark holds no
  meaning, so nothing follows it).
- **`type`, not `kind`**: a remark is no node, and the JSON and MessagePack readers take any object with `kind` for
  one.

### M2 Two hashes, and equality by revision

- **The meaning hash is `hashNode`, unchanged**: it skips `remarks` everywhere (a slot's node included), so every
  hash stored without remarks stands and a tree's meaning hash is the same with or without its remarks.
  `nodesEqual` and `valuesEqual` stay meaning equality.
- **The remark hash** (`hashRemarks(node)`, the same function and seed): over the node's remarks grouped by anchor
  (type, text, data and order within an anchor; the text spellings print remarks by anchor, so an order across
  anchors is no meaning), nodes inside a remark's data by both their hashes, and its children's and its values' nodes' remark hashes in order; `''` for a subtree with none.
  It is computed in `hashNode`'s walk and cached beside it, so whether a subtree has remarks is known at no cost past
  its meaning hash.
- **A revision is named by both**: `revisionOf(root)` is the meaning hash when the remark hash is empty, else
  `<meaning>+<remarks>`. A patch's `base` and `result` are revisions in that sense, so a remark-only patch is not
  "already applied", and a revision with no remarks is named by its meaning hash alone.
- **What decides "no change" compares revisions**: `applyPatch`'s `changed`, an op's no-op test (a `set` of an equal
  value, a `replace` "equal by hash"), `diff`'s skip of an equal subtree or param and `merge3`'s equal-change
  collapse compare by meaning and remark hash (`sameRevision(a, b)`), never by `nodesEqual` alone. Otherwise a change
  only in remarks would be dropped as a no-op.

### M3 Patches

- **One op**: `{ op: 'remark', at, path?, remarks }` sets the remark list of the node at `at` whole, or, with `path`,
  of a node inside one of its values (`['params', 'q']`, `['args', 0]`: a slot's node, a data form). Its inverse sets
  the old list. On the root too.
- **Every other op keeps remarks**: `set`, `unset` and `move` (its rename included) keep a node's remarks with their
  anchors; `replace` writes the new node's (a writer that keeps them copies them); `remove` takes them with the
  subtree; a `set` writes the remarks inside the value it sets.
- **`Changes.remarks`**: the nodes (with their `path`) whose remark list changed, in the new root; nothing else in
  `Changes` moves for a remark-only patch (validation, link integrity and the validators see no change).
- **`diff`** descends where either hash differs and emits `remark` ops; `merge3` treats a node's remark list as one
  key (two different lists conflict, kind `remark`; equal ones once).

### M4 Spellings

- **JSON and MessagePack**: a node's `remarks` key, after `args` (`{ kind, …, args?, remarks? }`), a list of
  `{ type, text?, data?, at }`, `at` as `"head"`, `"tail"`, `{ "key": …, "where"?: … }`, `{ "arg": … }`; the
  readers take the key's entries as remarks by position, never as nodes. A reader without remarks refuses the key
  (`repr.tree.node.shape`): no reader of the tree is released, so none is kept.
- **CBOR**: the node's map gains the same key ([spellings](spellings.md), S1).
- **S-expression**: one `comment` remark at an anchor prints as `;` lines there, and a run of `;` lines reads back as
  one comment remark (blank `;` lines kept as empty lines in its text); a second comment at the same anchor, a comment
  with `data`, and any other remark print as `(@type "text" :key value …)` at the anchor and read back as written.
- **An anchor position cannot show** (a key unset, an argument gone, an argument that is itself a form): the remark
  prints as `(@type … :$at (:key "k"))` and reads back to its anchor.
- **The default reader skips `(@…)` forms too**, so the printer's default output reads back.
- **Reading comments is the stored codec's** (the authors, 2026-12-08: "Agree all four"): `sexprCodec({ stored: true })` reads `;` runs and `(@…)` forms as
  remarks; the people's reader skips `;` comments, as it does, so a text read by a composer today keeps its
  revision. Both printers print remarks unless `remarks: false`; the people's printing may drop tool remarks
  (`remarks: 'comments'`).

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| Remarks printed (`PrintOptions.remarks`) | all | a stored text loses nothing | `comments` (people's view), `false` |

## Rejected alternatives

- **Remark children with a reserved kind** (a remark as a node among children): every walker of children (the child
  index, the unaddressable rule, diff's matching, merge's orders, the ref index, validation's parent rules) would have
  to skip them, and an id-less child makes a parent's inserts unaddressable today.
- **Remarks in `custom`**: `custom` is hashed with the meaning; a comment edited would change what a holder computes.
- **Comments dropped outside the text spelling**: a hand-written spec loses them at its first save by a tool.
- **One hash over both, with a flag**: a holder would recompute on every comment edit, or never notice a remark-only
  revision.

## Consequences

**Fits**: the node shape (one optional field, as `custom` and `args` were added), the cached Merkle hash, net
`Changes`, the patch tree (`patchToNode` gains `(remark :at … …)`), the conformance suites.

**Changes a public API**: `Node.remarks`, `Remark`, `RemarkAnchor`, `hashRemarks`, `revisionOf`, `sameRevision`
(`repr/tree`); the `remark` op, `Changes.remarks`, the `remark` conflict kind (`repr/patch`, `repr/schema`); `PrintOptions.remarks`
(`codecs/sexpr`). The spec's "A revision is an immutable root named by its `hashNode`" becomes "named by
`revisionOf`". No composer's behaviour changes until it writes a remark.

**Order**: after [atoms](atoms.md) (a remark's data holds any value), before [spellings](spellings.md) (the stored
S-expression reads comments) and [change classes](change-classes.md) (the `remark` class).

**Risks**:

- *Identity*: a code path that rebuilds a node field by field (normalize, the draft's finalize, the decoders, the
  builder) drops `remarks` silently. Guarded by a property test: a seeded tree with remarks at every anchor survives
  each codec, `normalize`, `applyPatch` of each op kind, `diff`+apply and `merge3`, with both hashes equal.
- *Revision names*: a holder comparing `base` to `hashNode` directly breaks for a tree with remarks. The sites:
  Seq\*'s viewer spec model (`packages/seq/viewer/src/models/spec.ts`, four comparisons) and Seq\*'s ref patches
  (`packages/seq/core/src/lang/refs.ts`, `base: hashNode(root)`); each moves to `revisionOf` in the lane, with a test
  of a remark-only edit through it.
- *No-op tests*: every "equal by hash" in `patch/work.ts` (`set`, `replace`), `patch/diff.ts` and `patch/merge.ts`
  moves to `sameRevision`; the property test below plants a remark-only difference at each.
- *Diff cost*: the remark hash is computed in `hashNode`'s walk and cached with it, so a subtree's "no remarks" costs
  nothing past its meaning hash; a tree with none costs one string comparison more a node (measured).

**Performance representatives**: `diff` of two 10^5-node revisions with no remarks within 5 % of today (heavy);
`hashRemarks` of a tree with none: one walk, no allocation past the cache entries.

## Tensions

- **A tool's data in the document against the document's meaning**: an editor's folds saved in a shared spec are
  noise to others. Carried: which tool data a holder strips before sharing is the holder's.
- **`replace` and remarks**: a replace writes the new node's remarks; a writer that forgets them drops comments.
  Settled: the op is literal; a convenience that copies them is a holder's.

## Self-check

- **The claim**: remarks can ride on the tree, through every spelling and edit, without any meaning hash or revision
  name stored today changing.
- **Negated**: if a remark changed the meaning hash, every comment edit would re-run a holder's work and break exact
  replay; if it changed nothing at all, a remark-only save would be lost as "already applied".
- **What the negated world explains**: why two hashes and a revision name over both, and why a tree with no remarks
  keeps today's names. Built here; tool-data stripping carried.

## In the specs

| Decision | Where |
|---|---|
| A remark, its anchors (kept as written, printed at the tail when gone), on any node, never validated | repr › The tree |
| The meaning hash skips remarks; the remark hash; `revisionOf`; no-change tests by `sameRevision` | repr › Identity |
| The `remark` op, `Changes.remarks`, diff and merge of remarks | repr › Patches |
| Remarks in JSON, MessagePack and the S-expression; comments read by the stored codec only | repr › Codecs |
