# repr: patches

Part of the [`repr` spec](README.md): revisions, patches, `diff`, the patch language and its conformance suite.

## Patches

`repr/patch` (`patch/`; entry `repr/patch.ts`). Git's model: revisions are the truth, patches derived.

- **A revision** is an immutable root named by `revisionOf` (Identity: both hashes; its `hashNode` when it has no
  remarks). A patch is what `diff(a, b)` says takes `a` to `b`, or what a writer asks for; applying one gives a
  revision, and the revision is what a history records (its patch from a parent is `diff(parent, root)` when wanted).
  The core has no commit type and no undo stack: a holder's history is its own. The hash (MurmurHash3) names revisions
  and is no security boundary.
- **A patch**: `{ ops, base?, result? }`, no metadata (that is its holder's). Checks in order: `result` equal to the
  root's revision is already applied (`changed: false`, the caller's root, no inverse); else a `base` that is not the
  root's revision is `repr.patch.stale` (never rebased automatically); else, with `requireBase`, no `base` is
  `repr.patch.base`. `changed` and the result's `revision` are by `revisionOf`: a remark-only patch is a change, not
  already applied.
- **Eight ops** by address of ids (`[]` the root; an applied op never targets a form or `/*`): `set` and `unset` one key
  (`where` params by default, or custom; a record param set whole; an equal value, by `sameRevision`, or an absent key
  is a no-op keeping the node; a reserved key `repr.patch.key`); `insert` a node with an id unique among its new
  siblings at a `place` (after a sibling, first with `after: null`, or last); `remove` a subtree; `move` to a parent and
  place, `rename` giving a new id (never under itself: `repr.patch.cycle`); `replace` a whole node keeping its id, its
  kind free (equal by both hashes: a no-op keeping the old object; equal by meaning only: the `remark` ops between the
  two, the node kept, reported in `Changes.remarks` alone); `remark` (`{ at, path?, remarks }`) sets the remark list of
  the node at `at` whole, or with `path` of a node inside its values (`['params', 'q']`, `['args', 0]`, deeper through
  lists, records and a node's `params`, `custom` and `args`, and `['children', i]` to a child without an id (one with an
  id is reached by its address: `repr.patch.op`); never through `remarks`); an empty list takes them all, an equal one
  is a no-op, its inverse sets the old list; a malformed list or path `repr.patch.op`, a path to no node
  `repr.patch.target`. Every other op keeps a node's remarks with their anchors (`set`, `unset`, `move` and its rename);
  `replace` writes the new node's (a writer that keeps them copies them), `remove` takes them with the subtree, a `set`
  writes those inside its value. No op moves a remark, so every inverse restores them with the rest. On the root: `set`,
  `unset`, `set-rows`, `replace` and `remark` only (`repr.patch.op`). Under a parent with any child without an id,
  `insert`, `remove` and `move` are `repr.patch.unaddressable`: a position after a sibling cannot be restored among
  siblings with no names, so that parent changes by `replace`.
- **The override patch language** (`patchLanguage(language, { override: true })`, the object `schema` memoizes, id
  `<language id>.override`): a use's `set`, a stored patch with no `base` or `result` whose `at` and `parent` are
  relative to the instance's root (`.`, `./a/b`) and may end in one exposed step (`./x/(<exposed> n)`).
  `overrideFromNode` reads it (inside core, as `applyOverride`: `repr/patch` exports `patchLanguage` only), an exposed
  step resolved to its ids by a lookup before the op applies, so an applied op never targets a form; one reader of an
  address's form (`overrideForm`, `schema/ops.ts`) serves it and the skeleton's dry run. `applyOverride` applies it to
  an instance, normalized and validated, all or nothing, with link integrity relaxed: `allowDangling` and `allowRebind`
  set and their issues dropped (the instance is part of no tree, so its refs name nodes of the tree it is placed in,
  judged by that tree's apply through the use). A malformed address (from the root, `..`, `/*`, a form other than one
  exposed step last) is `repr.patch.op` at its path, as validation says it; an op whose exposed step names nothing is
  left out (`repr.patch.target` at `applyOverride`). Normalization, validation, the ref pass and the codecs resolve
  `<id>.override` with no registration. Why: an override list is a list of ops, with the patch work's refusals and
  inverses; addresses from the instance let one `set` mean the same at every use.
- **`set-rows`** (`{ at, key, where?, path?, rows, values }`, `patch/rows.ts`) writes some rows of a column, its length
  kept: the column at `key`, or with `path` one inside its value (a table's or record's, through records and lists,
  never a node; `valueAtPath`, the one path walker of `repr`); `rows` a range `{ from, count }` or sorted unique
  `{ rows: Int32Array }`; `values` one a row in their order, a column of the column's element type (with a language, a
  plain list the column declared at the path types). A category takes a category's values (every code in its dictionary
  or -1); written floats' NaN is the canonical NaN. `repr.patch.rows`: no column there, another element type, a row out
  of the column, rows not sorted and unique, values of another length, a category code out of its dictionary, a list
  that does not fit the declared column; malformed rows, a path, or values not a column where no declared column types a
  list (without a language, or under a union or `any`) `repr.patch.op`. A length change, or another element type, is a
  `set` of the whole column. Why: a few rows of a large column travel as those rows, and their inverse as the rows
  overwritten. Its inverse is a `set-rows` at the same rows with the values it overwrote. A `set-rows` whose rows
  already hold its values is a no-op (no copy, no inverse): a numeric column by bytes (NaN canonical: -0 is not 0), a
  category by its strings.
  - **Categories are canonical** (Values): `set-rows` assumes it. A column built with `new CategoryColumn` with unused
    or repeated dictionary entries is misuse: its no-op test and its inverse read strings, so the inverse gives the
    values back but not the hash.
  - **Copy once a patch**: the first `set-rows` of a patch on a column copies it into the draft (the tree never mutates
    a column it owns), held with where it is; its later ones write that copy in place (a category's new strings at the
    end of its dictionary). The copy stays out of the caches until it is the tree's: a `finalize` of its node or above
    (a `replace` or `remove` above it, the end), or a `set` or `unset` of its key, seals it (the op reads it whole,
    hashes or keeps it), a category made canonical then, once (O(rows of the column)), and a later `set-rows` copies
    again. A move's height check reads the draft without sealing. Why: hashes are cached per column object, and one
    taken before a write would stay wrong for good.
  - **Cost**: an apply pays one copy and the new column's hash; the compare only when the hashes agree (`changes()`).
    1,000 rows into a 10^7-row float32 column, dense or sparse, about 23.5 ms (a copy 1–3 ms, a hash 22 ms), against
    22–36 ms for a whole `set` of the same rows plus the writer's copy; a 10^7-row category about 30 ms for one write or
    ten in a patch (`rows.heavy.test.ts`, which counts one whole-column copy and one hash).
- **All or nothing** (`patch/work.ts`): a draft over the root holds the nodes along the touched paths, each knowing its
  origin (the old root's node and address, or made). Every op is checked whole before it changes anything, and the first
  refused op refuses the patch: the caller's root is never touched. `finalize` shares every untouched subtree. Bounds:
  `maxOps` (10,000; `Infinity` for a diff, so law 1 holds on any diff, `repr.patch.limit`), and depth(parent) +
  height(node), a value's nesting counted, at most `MaxDepth` (`repr.patch.depth`). A materialized parent keeps its kids
  by id in a `Map` (the first of two with one id) and a count of kids without one, so a lookup, a taken id, a place and
  the addressable check are O(1) and many ops on one wide parent are not quadratic (a splice stays O(fan-out)).
- **The inverse** is each op's inverse against the state just before it, in reverse order, with `base` the new revision
  and `result` the old.
- **With a language** (`ApplyOptions.language`, slots through `validate.languages`), in order after the ops (refs
  following, the index and link integrity run without one too, on address atoms):
  - **Normalization** of what the patch made: an inserted or replaced node by `normalize`, a `set` value against its
    kind's param by `normalizeValue`, a `set-rows`'s values by the column declared at its key and path (a plain list to
    its typed array; a category's missing values typed, for validation to say). It costs what the patch made. Without a
    language nothing is normalized.
  - **Refs follow a move or a rename**, op by op, so a ref an earlier op wrote follows a later move. A ref is an address
    atom anywhere (params, custom data, `any`, lists, records, maps, tables, data forms' args and slots), with or
    without a language; and, with one, an address string in a value typed `ref` (not with `in`) in params, inside lists,
    records, maps, unions (the member validation would choose), tables, data forms' args and slots. A string anywhere
    else is never a ref, and nothing in remarks is (a node's remarks are never walked, nor a stored `remark` op's
    `remarks` in an untyped place). With a language, a value whose type cannot hold an atom in a valid tree
    (`list<number>`, a record of strings: not a plain ref, `any`, a slot, a table or a container of one) is not walked,
    so an atom there (refused by validation) is no ref; a large typed number list costs nothing (20 lists of 10,000
    numbers: 0.009 ms). A ref matches by its leading id run, forms after it kept; addresses nested in its forms follow
    too. A rewritten atom stays an atom, a rewritten string a string, printed canonically; an untouched one keeps its
    spelling. Without a language only atoms are rewritten, and the result says so: `refs: 'rewritten'` when a move
    rewrote one, else `refs: 'not-rewritten'`; with one, no `refs`. It speaks of atoms only: in a tree not normalized
    (refs as strings in typed slots) a move without a language leaves the string refs naming the old addresses under
    either value, so a caller holding such a tree normalizes it first or applies with the language.
  - **Relative refs** resolve against their holder (Addresses) in the ref index and link integrity. A move taking
    exactly one of a ref's holder and target makes it the minimal relative address from holder to target, even where its
    old text still resolves; one taking both or neither keeps it while it names the same node, else makes it minimal.
    Why: it follows what it named, and a move and its reverse give a minimal ref back (the inverse sets nothing back).
    With no holder or above the root it names nothing: written, `repr.patch.dangling`, its message naming the cause. A
    stored patch's `at` and `parent` are from the root: a relative one is `repr.patch.op` (only an override patch
    language reads them relative).
  - **A stored patch** (a slot of a patch language) is walked by its own rule, not by its params' types: `at` and
    `parent`; the refs of an embedded node, by the target language; a `set` value when the target language types its key
    as a ref in any kind that has it. Typing reads the language alone, never the spec: whether a value is a ref never
    changes under a patch, so a move takes along the same refs forward and back, and no edit walks the steps again. The
    dry run (the spec with the step's earlier ops applied) decides only what a ref names: `at` and `parent` before their
    op, an embedded node's and a `set` value's refs through it. A stored patch inside an op's node or value has its own
    dry run, started from that op's state. So a step that inserts a node and sets a key on it is not dangling, and a
    stored patch follows renames and counts in link integrity as any ref: left dangling or rebound, it refuses. An op of
    a step that does not apply after the edit (its target gone, its sibling renamed, its own move refused) is the step's
    to report, never a refusal of the edit that caused it. `place.after` (a bare sibling id) is not rewritten. Without a
    language a stored patch's atoms are refs too (its strings are not), and with no target language to run its steps
    they resolve against the spec's root: an atom naming a node its own earlier op inserts dangles without a language
    (refused unless `allowDangling`) and is accepted with one, and merge's dependencies read it the same way.
  - **The ref index** (`patch/ref-index.ts`, internal): `RefIndex` answers `under(prefix)` and `dangling()`, on plain
    `Map`s, cached per root, language (or none: atoms only) and options. Why plain maps: at 10,000 refs a persistent
    `HashMap` (`data/immutable`) buys nothing. A site is keyed in its node by where it is: a param's key, custom data's
    and a data form's args' marked apart (`siteKey`), so a set, an unset and a rewrite of custom data or args are
    tracked as a param's are. Its sites are kept in chunks by node object (a node's own sites, a chunk per child that
    has any): `derive` walks only the paths the ops changed and shares every chunk of a node that is the same object at
    the same position (a subtree without sites is skipped at any position; no site reads the root, a stored patch's
    included; `derive` is by identity and position and reads no `Changes`). Cost: on 10,000 refs, deriving about 0.3 ms
    against 4.5 ms to build.
    - **Pending**: `applyPatch` leaves the new root's index pending when the old root has one: the nearest index that
      exists, never another pending one, derived when the next apply (or a read) needs it, so a chain of applies builds
      once and a run of sets that read no index walks nothing. Why: walking every step on each set costs 3–30 ms on a
      10,000-ref spec. A pending entry keeps that index alive (its root, chunks and caches): one revision, however long
      the run.
    - **Lookups**: `under` groups the sites by first id on the first query with a prefix. The caches hit only for the
      same `validate` object a caller passes (held weakly). A site's `path` holds child indices, so an insert or remove
      in a wide parent rebuilds the sites of its later siblings (nothing reads `path`).
    - **An apply's refs** (`LiveRefs`), derived across its ops: the old root's index for what the ops left alone (a site
      counts while its node is where the moves so far put it, still the old root's, and its key untouched), and an
      overlay, by the draft that holds it, for each key an op set or a rewrite changed and each node an op made. The old
      root's index is built only when an op changes an address (a move to another parent, a rename, an insert, a remove,
      a replace); a patch of sets and reorders builds none. It is built with or without a language (without one it reads
      atoms only). Cost: normalized refs add about 5% to the build.
  - **Validation** (`validateChanges` in `repr/schema`, on the net `Changes`): a made node whole (its subtree, kept
    children under a changed kind included, its parent rule, a root's kind); a node whose params changed, for the
    changed keys and that no unset key is required (a key `set-rows` alone changed: its written rows only, never the
    whole column, a category's missing values by row; a table's key column, or a column no declaration types at its path
    (a union, `any`), the whole value, as a `set` of it); a moved node, for its parent rule; a changed child list, for
    the uniqueness of the ids the change brought. A path copy is checked for nothing, so an error present before is
    never reported again and only what the patch introduced refuses it.
  - **Link integrity**, the old root against the new, never op by op, with or without a language (without one, of atoms
    only: setting a dangling atom is refused unless `allowDangling`). Read through the apply's index: the refs the ops
    wrote, made or rewrote, and the old root's under an address the patch changed (removed, made, moved from or to). A
    stored patch's ref under none of them is not judged, though an edit may change its dry run: that is an op of the
    step not applying after the edit, the step's to report.
    - Dangling: a ref naming no node that named one in the old root or was written by the patch (made, or a key an op
      set), `repr.patch.dangling`, a warning with `allowDangling`. A ref in made content that was in the old root with
      the same value at the same place and dangled there is not written: a replace that keeps it is not refused. A node
      without an address is placed by its nearest addressed ancestor and the child positions below it.
    - Rebound: a ref the patch did not change whose target changed identity, `repr.patch.rebound` unless `allowRebind`:
      it named no node and names one now, or the node it named was removed or moved away and its address names another
      node. A ref a move rewrote is judged the same way, by what it named before and names now. Identity is lineage: the
      old root's node a draft descends from; a replacement is an edit in place (its node, and below it a node at an id
      the old node had, keep the old identity), an inserted node has none. So a remove then an insert at the address a
      ref names rebinds it, and one below what a ref names passes.
  - **Through uses** (`patch/def-refs.ts`, with definitions): a ref whose id run passes a use names by the use's def's
    skeleton, its `set` applied, on the surface only (schema.md); an exposed step after a use names by the name; a use's
    override addresses (`at`, `parent`) name in its instance. They are held with the def's referrers (the uses in the
    ref index, then the uses of the defs whose bodies hold those, to `maxNesting` levels), so an edit of a def reaches
    them through its uses, never by a walk of the tree (the revision's ref index, built once when absent, is the one
    read of it). Why: a ref from outside names what the use's def promises, and an edit of a def must not break a use no
    op touched.
    - Judged, the old root against the new, for the uses an edit of a def reaches and the uses whose keys changed, and
      for each ref through a use the patch wrote or that sits under an address it changed: one that named a node and
      names none is dangling (one that was off the surface too), one written must name one; one now off the surface is
      `repr.schema.def.surface`, an error `allowDangling` never relaxes; one naming another node is rebound, an override
      address too (`repr.patch.rebound` unless `allowRebind`); one off the surface that a new exposure puts on it names
      the same node, not another. Identity is lineage, as above, read through the instances (`schema/trace.ts`).
    - Removing or renaming an exposed name a ref or an override reaches, or removing its node, is refused as dangling,
      `repr.patch.dangling` (the map's own ref dangles too; re-validation leaves an override's to it, never
      `repr.schema.def.surface`); a name nothing reaches goes freely.
    - Removing a def in use dangles its uses' `def`; renaming it rewrites them (refs follow moves).
    - A rename or a move inside a body rewrites, in the same patch and op by op, each override address, each ref through
      a use and each relative ref in a use's overrides that named what moved, transitively: read in the instance before
      the move, found again after it; a relative one printed again from the node its op writes now. A name follows by
      its map. One whose node is removed or leaves the body is not rewritten: it dangles. Why: uses keep naming what a
      def's author renames.
    - An address a def resolver answers names its def: a tree node appearing there is rebound unless `allowRebind`.
    - A relative ref in an override's value or embedded node names from the node the op writes, inside the instance (the
      use's address, then the op's ids): through the use. One leaving the instance is `repr.schema.def.outward`
      (validation), inside a body or not. Why: the instance is what the op writes into.
    - **Re-validation**: the uses an edit of a def reaches, transitively, are checked whole as validation checks a use
      (its arguments, its `set`'s surface, its parent rule by its def root's kind), and a def whose `parameters` changed
      has its body checked again (its holes); each in both roots, only what the edit made wrong refusing it. Why: an
      issue a use had before is not the edit's; the cost is the uses and those bodies.
  - **The language's validators** (`validators`), last: `(before, after, changes) => issues`, an error refusing.
- **The result check**: a `result` other than the new revision is `repr.patch.result`.
- **`Changes`** (declared in `repr/schema`, re-exported here) is net: one entry a node whatever ops reached it; `made`
  and `children` in the new root, `removed` in the old (the top of each removed subtree, and a node moved into it from
  elsewhere at its own old address), `moved` from old to new; a made node is not also in `params` or `children`; a node
  removed after other ops changed it is only in `removed`; a reorder is in `children`, never `moved`; ref rewrites are
  `params` (or custom keys). `reordered` (absent when none): the parents whose kept children (under them in both roots,
  renamed or not) changed their relative order, `{ at, kind }` in the new root, each in `children` too; membership alone
  (an insert, a remove, a move in or out) is no reorder. `ParamChange.rewritten` (absent when none): the keys of `keys`
  only a ref rewrite changed, no `set`, `unset` or `set-rows` (a key set before or after its rewrite is not one), and
  whose refs a rewrite changed all name a node at the end (one whose node a later op removed is a value change: link
  integrity reads it). Both are recorded by the draft from the nodes it touched (a parent's kept kids against its
  origin's child ids), never a walk of the tree. A key `set-rows` alone changed has `rows` in its entry
  (`ParamChange.rows`, `ColumnRows` a column: its key, path, and the union of the rows written, by `OrderedSet` inside
  the apply, as a range or sorted rows); a key an op set, unset or rewrote whole, before or after, is in `keys` alone. A
  rewrite no key names (in a node's args, or in a node without an address) is an entry at the nearest addressed node
  with no keys, or, when that node has an entry already, `relinked: true` on it. `moved` is net: a node back under its
  old parent (by lineage) with its old id is no move, whatever address its parent's move gave it. `remarks` (absent when
  none): the nodes not made whose remark list changed, in the new root, `{ at }` or `{ at, path }` for a node in its
  values (a `set` that changed only the remarks inside a value: `[where, key]`; a remark op's path into a key a later
  `set` or `unset` wrote is not one). Nothing else moves for a remark-only patch: validation, link integrity and the
  validators see no change.
- **Change classes** (`classifyChanges(changes, { language? })`, `patch/classes.ts`): what kind of change, read from
  `Changes` alone in time proportional to them, so every holder that redoes the least after a patch reads the same
  classes. `ClassedChange`: `{ class, at, was?, keys?, where?, rows?, removed? }`, in this order of `Changes`:
  - `structural`: each node made (`made`) and each removed (`removed`, at its old address, `removed: true`): rebuild
    there. A node removed and another made at its address are two entries, told apart by `removed`. A node replaced and
    moved is one entry with `was`, its old address, and no move of its own: a holder drops the old state and rebuilds
    once.
  - `value`: a `params` entry's keys an op changed (`keys` but `rewritten`), with `where` and its `rows`.
  - `relink`: its `rewritten` keys (what they name is the same node at another address: re-key, recompute nothing); an
    entry of no keys or `relinked` (a rewrite in args or below a node without an address) is a keyless relink, no `keys`
    named and no `where`. Never one key in both. A keyless relink stays one when its ref names nothing at the end
    (`Changes` cannot say which ref).
  - `rename` and `reparent`, each `moved` entry at its new address, `was` its old: a rename when the old parent,
    followed through the nearest of its own or its ancestors' moves (none when one nearer was removed), is the new
    parent and nothing between that move's new address and the parent was made (a replaced parent is itself, by lineage;
    a parent inside a replaced node's new content is another; what sits above the move's new address says nothing of
    it); else a reparent (what it inherits is the holder's to read).
  - `order`: each `reordered` parent; `structural` instead when the language given declares its kind `ordered` (Schema).
  - `remark`: each node in `remarks`, once (its own list and its values' at once).

  One entry a node, class and `where`; a parent in `children` only for its children's sake has none. An edit inside a
  def's body is classed at its address, as any: the classes never read definitions. A holder maps it to the instances by
  `usesOf` (definitions.md "Expansion"), the uses the def's edit reaches; a use's own entry moves nothing when its def
  changes (it holds an address). Why: one rule for every change, and the uses are the holder's to recompute. `diff`
  infers no move across parents and no rename, so its patches (and `merge3`'s changes) class such a change `structural`,
  with a `value` for a ref it sets, where the written patch would class `reparent` and `relink`. A node moved away from
  an address and another put back at it (its old parent removed, a new one inserted) is no move in `Changes`: the same
  address. A resource that resolves to other bytes, or a declaration of another version, is no change here: it is the
  holder's.

- **The inverse's restoring sets**: every ref the inverse's moves would take along without the forward patch having
  rewritten it gets a `set` of its key's old value at the end of the inverse. Each ref is followed from where the
  inverse has it (the new root, the op restoring its key, or the content a remove or replace restores, by lineage)
  through the inverse's later moves; one that would not end as the old root has it is set back: its key (a param, a
  custom key) set to its old value. A ref no op can set (in a node's args, or in a node without an address, a data form
  child) is set back by one replace of the node, or of its nearest addressed ancestor, as the old root has it, each of
  its refs followed from the op that restores it; that content's refs are judged against the old root (`inverseNeeds`).
  So a move back never drags a ref the move forward did not touch. Content the inverse restores is walked whole, its
  anonymous descendants too: a ref there that dangled in the old root makes the inverse need `allowDangling`.
- **The allowances turned around** (`inverseNeeds`): a patch that left refs dangling has an inverse that rebinds them
  (`allowRebind`); one that rebound refs, an inverse that needs both. The inverse also needs `allowDangling` when it
  writes a ref that dangled in the old root (a restoring set, or content it restores: an inverse's restored content is
  made, and the old root of the inverse does not hold it, so the "same place" exception cannot see it), each key it
  writes judged as the old root holds it (a restored step may hold an `at` a move rewrote, so its own dry run is not the
  old root's), and `allowRebind` when it makes again content an old root's ref named (from the inverse's side, a node it
  made). Law 3 holds with these only: the patch's own allowances are not the inverse's.
- **Issue paths**: an issue about the spec has the new root's path and address; one about an op the patch tree's
  (`['children', i, 'params', key]`, as `patchToNode` lays it out). Codes: `repr.patch.*` (`PatchIssues`).
- **`diff(a, b)`** (`patch/diff.ts`): `base` and `result` the two revisions. Merkle descent (equal revisions skipped,
  `sameRevision`: a subtree equal by meaning and other in remarks is descended into); children matched by id within a
  parent; a kept id with a changed subtree descended into. Fallbacks: a kind change, a `replace` of that node; duplicate
  ids or a child without an id among either side's children, a `replace` of the parent (the nearest node with an
  address); a root of another kind or id, a `replace` of the root. Moves within a parent are the fewest that keep the
  longest run in order (a longest increasing subsequence, O(n log n)). Emission, so every `place` is valid in order:
  removes, then `b`'s children left to right (each not in the kept run placed after its predecessor in `b`), then the
  descents. Changes of parent and renames come out as a remove and an insert. Where only remarks differ it emits
  `remark` ops: a node's own list at its address; a value equal by meaning (a param, a custom key, a data form's args)
  walked to each node whose list differs, at its path; children equal by meaning under a parent with a child without an
  id, per child (`['children', i]`) rather than a `replace`. Remarks are compared only after the meaning is equal.
- **The patch as a tree** (`patch/language.ts`): `patchToNode` lays a patch out as `(patch :base … op …)`, one child per
  op, `at` and `parent` plain address strings, a place as `:after id`, `:first true` or `:last true`, an embedded node a
  slot; `(remark :at … :path [...] :remarks [...])`, each remark a record (`type`, `text`, `data`, `at`), both `any` (a
  stored remark op's `at` follows renames as any op's; its remarks are no refs, with a language);
  `(set-rows :at … :key … :from … :count … :values …)` or `:rows (:$column int32 …)` (a list of integers read as one),
  `:where`, `:path` and `:values` (a column or a plain list) `any`. `patchLanguage(language)` describes it for a
  language (memoized; id `<id>.patch`, embedded nodes slots of the language); `AnyPatchLanguage` over none (embedded
  nodes `any`). `patchFromNode` reads it back, a malformed op `repr.patch.op` at its path.
- **The conformance suite** (`patch/conformance.ts`, `@molstar/core/repr/patch/conformance`; the atom cases in
  `conformance-atoms.ts`, `set-rows`'s in `conformance-rows.ts`: every element type dense and sparse, paths, refusals;
  the change classes' in `conformance-classes.ts`: each class, an ordered kind, and the sequences that must land in one
  class; definitions' in `conformance-defs.ts`, in a language of their own: overrides, refs through uses, exposed names,
  a resolver, re-validation): `PatchCases`, each with its options, and `checkPatches(apply, cases?)`. A case with a
  language is written as text reads and checked on its roots normalized (a ref slot's address string its atom). It
  checks the result and its codes as expected, the root by hash, the `changes`, their `classes` (with the case's
  language), `inverseNeeds` and `refs` where a case gives them, the caller's root unchanged, and every inverse giving
  the root back applied with its `inverseNeeds` only (the case's allowances stripped). A language runs it with its own
  cases.
