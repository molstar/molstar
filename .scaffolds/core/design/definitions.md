# Definitions: a named subtree with typed parameters, used by address with arguments and overrides, expanded by a bounded pass

## Intent

Anything a spec uses more than once (a look, a recipe, a template of parts) is written once and used by name. Without it, a
language on `repr` copies the subtree or invents its own reuse; each copy edited apart drifts, and each language's
reuse differs. `repr` gives one mechanism: a **definition** holding one body root, with typed parameters and exposed
names; a **use** that names it by address with arguments by name and overrides in an **override patch language**
relative to the instance; one override rule; and an **expansion** pass whose result a holder computes from, while
patches edit only what is written (R10, R11).

## Precedents

- USD's inherits and specializes, with its composition arcs: taken, a definition's edit reaches every use, an override
  at a use wins; not taken, strength ordering between arcs (one tree, one writer a value, so one rule suffices).
- Nix's overridable attribute sets and CSS custom properties: taken, overrides by path, the outer winning over the
  inner; not taken, computed overrides (a definition holds no computation).
- `repr`'s stored patches: taken, a list of ops is an override list, and it follows renames and counts in link
  integrity.
- Mol\*'s state templates (builders that write a subtree with parameters): taken, parameters typed as params are;
  not taken, templates as code.

## Decision

### D1 A definition and a use

- **Kinds, forms and keys the language names**: `Language.definitions?: DefinitionsSpec`; a language without it has no
  definitions. The keys below are written by their role (`parameters`, `exposes`, `def`, `with`, `set`); a language
  names each, so no word of `repr`'s sits in its tree.

  ```ts
  // @molstar/core/repr/schema
  export interface DefinitionsSpec {
    readonly def: string;          // the kind of a definition
    readonly use: string;          // the kind of a use
    readonly param: string;        // the hole: a data-form kind the language declares, (<param> <name>)
    readonly exposed: string;      // the address step naming an exposed node, (<exposed> <name>): a step only
    readonly keys: DefinitionKeys;
    readonly maxNesting?: number;  // the default bound on nested uses, else 32 (D4)
    readonly maxNodes?: number;    // the default bound on placed values, else 10^7 (D4)
  }
  export interface DefinitionKeys {
    readonly parameters: string;   // on a def: a record from a name to a ParamSpec as data
    readonly exposes: string;      // on a def's body root: a record from a name to a relative address (D5)
    readonly def: string;          // on a use: the def's address
    readonly with: string;         // on a use: the arguments, by name
    readonly set: string;          // on a use: the overrides, a slot of the override patch language (D5)
  }
  export interface ResolvedDef { readonly def: Node; readonly hash: string }
  export type DefResolver = (address: Address) => ResolvedDef | undefined;
  ```

  `checkLanguage` requires the def kind to take an id and declare `parameters` (`any` or a `map` of `any`: a record
  with fields holds no free names), the use kind `def` (a plain `ref`), `with` (`any` or a `map` of `any`) and `set` (a `node` slot of `<language id>.override`, D5), and the `param` kind to be a data form (`KindSpec.data`, one
  positional, a `string`: the name); the exposed word no kind of the language, the keys ids, the bounds positive
  integers; a language naming a kind, form or key twice, or a kind it does not have, is refused
  (`repr.schema.language.definitions`).
- **A def** node: its id the definition's name; `parameters` a record from a name to a `ParamSpec` as data (its
  type, `required` or a `default`: a parameter is one or the other), validated as data: the shape
  (`repr.schema.def.parameter`) and a default that fits its type (`repr.schema.def.default`). **One child, the body
  root, with an id**: none, more than one, or an id-less root is `repr.schema.def.body`. The body root may carry
  `exposes` (D5) whatever its kind declares, read by its role; the instance does not.
- **A use** node (a child, or a node in a slot): `def` an address atom naming a def, `with` a record of arguments by
  parameter name, `set` an override patch (D5). Content that stays without an address in the tree (a node in a slot, a
  use in a slot and its instance, a node with no id and what is under it, a data form's args, a node an override writes
  in a value) holds no relative ref: one in its params or args is `repr.tree.address.relative` (D2); a patch's op
  forms are not such content (D2), and custom data and an untyped value held at an address are link integrity's, as
  every untyped place is (D6).
- **The instance is the body root**: expanded, a use is replaced by its def's body root (its kind, params and
  children), carrying the use's id at the use's place; the root's children keep their ids. Its params are the body
  root's overlaid by the use's own params other than the definition keys, the use's winning; its custom data the
  body root's overlaid by the use's the same way, the use's winning on a key both hold; its remarks are the body
  root's, then the use's (after them, at their anchors); the derived hash follows both. Its holes filled and the
  use's `set` applied (D4). A chain is a body root that is itself a use: its instance is the inner def's root, so the
  outer instance's surface holds the inner root's params. The use's own params stay as written, never normalized by
  the root's kind (validation types them by it): as `with`, a tree's hash never depends on resolving its defs.
- **Validation reads a use as its def root's kind**: a use fits where a node of that kind fits (a parent rule, a
  kind-typed slot), and it has no children (its content is its `set`). Following a chain of uses through their roots
  is bounded: a cycle is `repr.schema.def.cycle`, a chain past `maxNesting` `repr.schema.def.nesting`. A use whose
  def is found nowhere (the tree holds none and no resolver answers) is `repr.schema.def.unresolved`, a warning: its
  parent rule, params and arguments are not checked; its `set`'s shape, holes and outward refs are. A param the
  chain's roots write is not required of the use. A def that only reaches a cycle is said once, at a use outside every
  body. Validation counts each def's and each use's placed values against `maxNodes` (a use's arguments once, at the
  use, where they land being `expand`'s to count): past it is `repr.schema.def.nodes`, an error; the whole derived tree is `expand`'s to bound.
- **The instance skeleton** (internal, `repr/schema`): a def's body as written, its chain followed, its inner uses'
  `set`s dry-run over ids (inserts, removes, moves, renames), holes left unfilled. `schema` declares the ops' shapes
  (the patch language's kinds as data) and an ids-only reader of the patch tree; `patch` re-exports them and builds on
  them, as `Changes` is. Validation
  (the surface and parent rules), the ref index (the names and ids a `set` or a ref reaches) and `expand` read the same
  skeleton, built once a def a validation or lookup call (it depends on the defs its uses name; across calls it is
  `expand`'s cache, D4). A test checks that its id dry run matches `applyPatch` on ids.
- **The uses of a def, transitively** (internal, `repr/schema`): the def's referrers among uses, and theirs through
  chains and nested exposed paths, bounded by `maxNesting`. It takes the direct referrers as a function,
  `(def: Address) => readonly Address[]`: patching passes the ref index's, `usesOf` (D4) builds one by a walk or
  reuses a cached one. Re-validation (D5) costs the uses, never the tree.
- **A def by address**: the tree's def at the address, else the **def resolver**'s (`ValidateOptions.resolve`, carried
  to patching by `ApplyOptions.validate`, and `ExpandOptions.resolve`; call-stable: the same resolver answers the same
  address alike in one call). An address where the tree holds a node of another kind is no def, and the resolver is
  not asked. A `def` spelled as a pattern or a form is `repr.schema.ref.address`. An address the resolver answers counts as naming for link integrity, so a tree node
  appearing at it later is a rebind (`repr.patch.rebound` unless `allowRebind`): a resolver def's uses resolve
  through the resolver only. An address neither answers dangles as any ref.
- **Where definitions live** is the language's (a container kind, a library slot). Def nodes stay in the derived tree
  as written, their bodies unexpanded (a use inside a body is expanded at each instance, never in place); a holder
  skips the def kind as any kind it does not compute from.

### D2 Relative addresses

- **Grammar**: `relative = ("." ("/" step)* | ".." ("/" "..")* ("/" step)*) ["/*"]`: `.`, `./a/b`, `../c`, `../../c`. The whole
  grammar is built for refs outside bodies, the forms no written case uses (`..`) proved by core's conformance cases.
  A relative address inside a form of an absolute address, or a resolution above the root, is
  `repr.tree.address.relative`.
- **One base**: every relative atom resolves against its holder, the node whose value holds it. `exposes` sits on the
  body root, so its `./a` is from the body root; content that stays without an address in the tree
  (D1's list) has no base: a relative atom in its params or args is `repr.tree.address.relative`.
- **In a patch's ops**, in any patch language, ordinary or override, a relative atom in an op's value resolves against
  the node the op writes, at its place in the dry run: for `set`, `unset` and `remark` the op's target; for `insert`
  and `replace` the embedded node itself, its descendants each against themselves. "No base without an address" never
  applies to an op's forms.
- **Atoms**: an address atom whose pattern is relative (`AddressPattern.up`: absent for an absolute address, else the
  count of `..` steps, `.` is 0) ([atoms](atoms.md), A3); printed canonically. `resolveRelative(pattern, holder)`
  (`repr/tree`) gives the absolute pattern or the issue. An unresolved relative pattern is no exact address
  (`isExactAddress` false, `exactAddress` undefined) and is `repr.tree.address.relative` in `selectAddress`.
- **Read only when asked**: `parseAddress(text, { relative: true })` (`ParseAddressOptions`) reads relative text; every
  other caller gets `repr.tree.address.relative`. The tree's own readers ask (the codecs, normalization, `address()`),
  so a reader of absolute patterns never sees `up`. `printPattern` prints a pattern, relative or not, canonically;
  `isRelativeWord` is the word rule's test (D7).
- **Cost**: building the ref index with relative refs costs +16 % (the scale spec) and +13 % (10k refs) against
  absolute ones, past a 10 % budget (the holder found and the resolution cached per holder); accepted by the authors
  (2026-12-08, "Accept them").
- **A stored patch's `at` and `parent` are absolute**: a relative one is refused (`repr.patch.op`); only the override
  patch language reads them relative (D5), and there an absolute one is `repr.patch.op`.
- **Moves**: a relative ref whose holder and target move together is unchanged; one whose target or holder moves
  apart is rewritten as the minimal relative address from its holder's place to its target's; one whose holder and
  target both move, or neither, keeps its text while it names the same node, else is made minimal. Link integrity reads it through
  its resolution.
- **Refs stay inside a body**: a relative ref inside a body that leaves the body root, or one in a `set` value that
  leaves its use's instance (inside a body or not: the authors, 2026-12-09), is `repr.schema.def.outward`, and so are a relative `def` and a relative ref argument inside a body. Why: no case writes
  one, and a shared instance would mean a different thing at each place it sits. An absolute ref inside a body names
  the same node from every instance.

### D3 Parameters inside a body

- **`(<param> <name>)`**: the hole, a data form of the kind the language declares (`definitions.param`), its one
  positional value the parameter's name (normalized to a string). A body writes it where a value goes: a typed slot
  inside the body takes it where every value of its parameter's type fits the slot (otherwise
  `repr.schema.def.hole_type`; an optional parameter with no default fits no required slot: the def gives a default
  or makes it required); a name the def does not declare is `repr.schema.def.hole_unknown`. A hole outside a
  body is `repr.schema.def.hole_outside`.
- **A default lives only in the parameter's declaration** (`ParamSpec.default`); a hole carries no default. A
  language that spells a default at the hole lowers it into the declaration.
- **A use's arguments are a record by name** (`with`); a language with positional spellings maps them to names. An
  argument may be a hole of an enclosing def (a body passing its parameter to a nested use). `with`'s fields are
  untyped for the codecs and normalization, so always tagged and lossless; validation types them by the parameters.
- **A ref argument** (`ref` type) takes an address atom; a relative one (outside a body: D2) is resolved against the
  use that holds it, and the argument is keyed and substituted as that absolute address, so it names the same node
  wherever the body places it.
- **Validation of a def** checks its body as written (its holes by their parameters' types; the body root's parent
  rule is read at each use, D1); a **use** checks its arguments against the parameters (a missing required one
  `repr.schema.def.arg_missing`, an unknown one `repr.schema.def.arg_unknown`, a type) and its `set` against the
  surface (D5).

### D4 Expansion

```ts
// @molstar/core/repr/def
export interface ExpandOptions {
  readonly maxNesting?: number;     // default: language.definitions.maxNesting, else 32
  readonly maxNodes?: number;       // placed values; default: language.definitions.maxNodes, else 10^7
  readonly resolve?: DefResolver;   // defs outside the tree (repr/schema's); absent: the tree's only
  readonly cache?: ExpandCache;     // instances kept across calls; absent: within the call
  readonly languages?: (id: string) => Language | undefined;
}
export interface Expansion {
  readonly root?: Node;             // absent only past a bound (nesting, nodes, depth) or on a cycle
  readonly issues: readonly Issue[];
  readonly nodes: number;           // placed values
  readonly exposed: ReadonlyMap<string, Address>;  // an outside (<exposed> n) ref, by its resolved absolute text, to its id path
}
export function expand(language: Language, root: Node, options?: ExpandOptions): Expansion;
export function expandCache(): ExpandCache;
export function usesOf(language: Language, root: Node, def: Address, options?: ExpandOptions): readonly Address[];
```

- **The derived tree**: every use outside a def body replaced by its instance (D1); holes filled top-down (the
  argument, else the parameter's default), instances built bottom-up, the uses' `set`s applied inner to outer, so an
  outer use's override wins over an inner one's and an override at a use wins over the definition. Uses in the nodes a
  `set` inserts and in node-typed arguments are expanded too, and counted for cycles, nesting and the node bound as any
  use. The derived tree is never stored and never patched; holders compute from it.
- **Refs into an instance from outside**: the instance root keeps the use's id and its children theirs, so an outside
  ref to a surface node is a plain id path (`/host/u/c`) that resolves in the derived tree as written. A ref through an
  exposed step names a descendant no written id path reaches: `Expansion.exposed` maps each such ref, by its resolved
  absolute text, to the instance's id path. A ref inside a body holds no exposed step (`repr.schema.def.outward`), so
  the table covers outside refs only. `expand` never rewrites a ref: the derived tree keeps refs as written, and the table maps them.
- **A `set` applied**: op by op, through a skip mode of the patch work: an op whose target is gone from the body, off the
  surface, unreadable or refused by the patch work is `repr.def.set`, a warning, and skipped; no validation or link integrity runs (`repr.def.ref` covers the refs).
- **Bounded**, as each instance is built and before its arguments are keyed: nested uses to `maxNesting`
  (`repr.def.nesting`); the **placed values** (what a caller walks: each node, list item and record field, custom data and a data form's args among them,
  remarks not; a shared instance counted at every place, a node in a slot and an id-less node too) to `maxNodes`
  (`repr.def.nodes`), summed over the distinct objects, each read once. A use's arguments are bounded on their own
  at the use, so one past the bound is refused even where no hole reads it; a use's `set` too, before it is keyed. A
  value held at many places is read once an object (counted, keyed, filled, normalized, placed), so 2^n places cost
  its n distinct objects; a use's `set` (keyed by revision, applied by the patch work) and a def as written (hashed by
  revision) are read by place, each after it is counted (a def by its body, as its instance counts it, and by its
  parameters, apart), so never past the bound. Validation reads an untyped value once an object too. An argument is counted before it is hashed, so hashing never walks past
  the bound; a wide list or record trips it as many nodes do, since a caller walks either; a derived depth past `MaxDepth` (512)
  `repr.def.depth`; a cycle of definitions `repr.def.cycle`. Both bounds are options of each call, with a default the
  language sets, never a codec's. Past either, or on a cycle, the issues and no derived tree, never a truncation
  (§bounded-work). Distinct nodes are not bounded apart: they are never more than the placed values.
- **The expanded hash**, a cache key only, never stored or pinned: H(the def's revision as written, the expanded hashes
  of the defs its uses name, in its body then in its parameters' defaults, in the order written), a Merkle combination costing O(defs + uses). By
  revision, so a remark-only edit of a def is served fresh. A resolver's hash is opaque and namespaced apart, so it
  never equals a key computed from the tree.
- **Shared**: an instance is keyed by the def's expanded hash, the arguments' hashes (a ref argument by its resolved
  absolute address) and the overrides' hash (its `set`), the arguments and the `set` each with the expanded hashes of
  the defs the uses inside them name, so an edit of such a def never serves a stale instance. Two uses with equal keys share one instance below its root;
  an instance keeps its refs as written (they stay inside the body, D2), so its key is independent of where it sits.
- **The cache** (`ExpandCache`, the caller's): keyed by the language's id and version; each entry keeps its nesting
  depth and placed size, checked against the call's bounds on a hit; two generations, so what the last call hit
  survives and the rest is dropped. After an edit only the changed instances are rebuilt, and the written tree is
  walked once.
- **Severities**: past a bound (`repr.def.nesting`, `repr.def.nodes`, `repr.def.depth`) and a cycle (`repr.def.cycle`)
  are errors and drop the root; every other issue of `expand` is a warning that keeps it: a use whose def is found
  nowhere or has no body root (`repr.def.unresolved`, the use kept as written), a `set` op whose target is gone (`repr.def.set`, the op
  skipped), a ref inside an instance that dangles or leaves it (`repr.def.ref`, kept as written). An issue is said at
  the nearest addressed node: a use held in a slot at its holder's address, a node under an id-less one at its nearest
  addressed ancestor's, an issue inside an instance at the use outside every body that places it.
- **`usesOf`** wraps the transitive walk (D1): the uses a def's edit reaches, through chains and nested exposed paths;
  a use in a slot by its holder's address, one under an id-less node by its nearest addressed ancestor's.

### D5 Overrides, the surface, exposed names and integrity

- **The override patch language** (`patchLanguage(language, { override: true })`, `repr/patch`; its id
  `<language id>.override`): a stored patch with no `base` or `result`, whose `at` and `parent` are relative to the
  instance's root and may name an exposed node (`./(<exposed> n)`); its dry run starts from the instance (the
  skeleton, D1). `schema` builds and memoizes it, and `patchLanguage(l, { override: true })` returns that same object. `checkLanguage`
  checks the `set` slot by its id; normalization, validation, apply and the codecs' `languages` resolve it with no
  registration, so the nodes an override `insert` embeds are normalized and a read tree and a built tree hash alike
  (`repr.schema.slot.language` never fires for it). An override's reading resolves an exposed step to its id path before the op applies (an
  exposed step naming nothing refuses the override): an applied op never targets a form.
- **The surface** of an instance is what a use's `set` and a ref from outside may address: the instance root's own
  params and children, always (overridable as a kind's params are), and the descendants its def exposes. At the root
  itself (`.`) only `set`, `unset` and `remark` apply; an insert under it is on the surface. A `set` op whose `at` (or
  an insert's or move's `parent`) names a node that exists off the surface, or any other op at `.`, is
  `repr.schema.def.surface`, an error (an unknown exposed name too); a malformed one (absolute, `..`, a subtree, a
  form, an exposed step not last or naming no single name) is `repr.patch.op` at validation as at apply, a use's def
  unresolved or not. An op whose node is not there is no surface issue (it dangles). What an inserted node holds is on
  the surface, an inserted use's own instance on its own surface only; through a use on the surface, that use's own
  surface. A node an earlier op of the same `set` inserts is on it, as is one a
  chain's `set` inserts: a child of the instance root. A use's `set` is
  otherwise an override patch of any op (a host adds children to its instance, removes or replaces a root child).
- **`exposes`**: on the body root, a record from a name to a relative address from it; absent, the surface is the
  root's. A nested exposure is written `./x/(<exposed> y)`: the node `y` the use `x`'s def exposes. A chain inherits
  the inner def's `exposes`, and the outer body root's own add to them (the outer's wins on a name both hold); an
  `exposes` on a body root that is a use resolves through the skeleton. Past a nested use a name reaches that use's
  surface only (`repr.schema.def.surface`); an address from the root is `repr.schema.ref.address`, one with `..`
  `repr.schema.def.outward`, a value not a record `repr.schema.param.type`. A rename inside the body rewrites the map
  (its values are refs, which follow moves) and uses keep the name; a name follows the `set`s' moves, and one whose
  node is removed names nothing.
- **`(<exposed> <name>)`**: an address step, its kind the language's (`definitions.exposed`); `repr` provides its
  resolver (`exposedResolver(language, resolve?)`, `repr/schema`, for `SelectOptions.resolvers`) for selection over
  the written tree. It resolves on a use, or on a node holding one use in a slot (`/host/(<exposed> tip)`); a use
  holding another use in a `with` slot is itself the one. A use held in a slot gets no entry in `Expansion.exposed`:
  its instance has no id path of its own a ref could be mapped to without naming another node. It returns `{ kind: 'other', type: 'exposed', value }`, the value the targets it reaches
  (`ExposedTarget`: the use and the path inside its instance, read by name sites), so a step
  after it is `repr.tree.address.resolver` (a matched use whose def has no instance, by a cycle or a bound, is
  `repr.schema.def.surface`); its skeletons and the def resolver's answers are kept per tree root for the resolver
  object's life: the step ends an address, and a ref through it is judged by its use and its
  name. A holder reading the derived tree maps it by `Expansion.exposed` (D4).
- **Refs through a use, in the written tree**: an id path past a use resolves by its def's skeleton, on the surface
  only; past the surface it is `repr.schema.def.surface`, as a `set` op is. Its site is keyed by that use, so a change
  to the use's `def` or `set` (a `set` removing a root child a ref names) re-judges it. These refs are held with the
  def's referrers, as a `set`'s ids are: renaming a surface node in the body rewrites them and removing one dangles
  them, transitively (D1). `allowDangling` relaxes a dangling one, never one past the surface (an error). A ref off the
  surface that a new exposure puts on it names the same node: no rebind. A use's `set` addresses and the relative
  refs in its values are judged for a rebind as any ref, and rewritten on a move or rename inside the body.
- **Name sites**: each exposed name a `set` or a ref reaches is a site, found through the def's uses (its transitive
  uses, then the refs under each; a ref by a name runs through its use), so the cost is the uses and what is under
  them. A `set` or `unset` of `exposes` runs the integrity check: removing a name (or renaming its key)
  that a site reaches is refused, as a dangling ref is (`repr.patch.dangling`); removing an exposed node dangles the
  map's ref.
- **Ids a `set` names**: a use's `set` addresses resolve through its def's skeleton, so the ref index holds them with
  the def's referrers. Renaming a body node a `set` names by id rewrites it in the same patch; removing one dangles it.
  The rewrites follow the uses transitively (D1).
- **Removing a def in use** dangles its uses' `def` refs: refused as any dangling ref; the uses are its referrers in
  the ref index. **Renaming** it rewrites every use's ref in the same patch (refs follow moves).
- **Re-validation of uses**: an apply that changes a def passes its uses, transitively (D1), to validation, which
  re-checks each use's arguments, its `set`'s surface and its parent rule, and a def whose `parameters` changed has its
  body's holes checked again; each is checked in both roots and only what the edit made wrong refuses. The cost is
  bounded by those uses (one skeleton a def, shared across them), never the tree; the revision's ref index is built
  once where absent.
- **Merge and diff**: a use's `set` is one key, as a column is: `diff` writes it whole, and two different edits of it
  conflict. No mechanism of its own: a test proves it.
- **An edit of an instance** is a holder's command that writes an override at its use (`set` ops), never an op on
  the derived tree.
- **Change classes** stay read from `Changes` alone: an edit inside a def is classed at its address; a holder maps it
  to the instances by `usesOf` (D4).

### D6 Plainness by place

- **A column or an address atom is plain or tagged by its place**, in JSON and the S-expression (the codecs that take
  a language): an encoder decides on its walk, by the type declared where it stands, so one object held at a declared
  column or plain `ref` place and at an untyped one (custom data, `any`, an undeclared param or arg, `with`) is
  written plain at the first and tagged at the second. MessagePack and CBOR always tag. The codecs' conformance cases
  pin it: a tree built with shared objects and the same tree built without print alike.
- **Why**: `expand` shares one instance among the uses with equal keys, and a holder prints or stores what it built;
  a printing by object identity would depend on how a tree is built, never on what it is.
- **Stored texts**: a stored text holding a shared object prints as its copy does; its hashes read the tree, never
  the bytes.
- **The walk** is each encoder's own: JSON's encoder its walk, the S-expression the declared-order printer's. The
  identity map (`declaredColumnPlaces`, `ColumnPlaces`) is no codec's input and leaves `repr/schema`.

### D7 Spellings

- **The hole** is a data form the language declares, so `dataFormsOf` gives it to every codec; the exposed step is an
  address step only, read by the address grammar.
- **The word rule**: a word `.`, `..`, `./…` or `../…` reads as `/a/b` does: a string under `strings`, an address
  atom under `typed` and in a ref slot. The change is under `typed` alone: `.`, `..`, `./…` and `../…` read as
  address atoms, not symbols. `.5` stays a number. Inside a form, a bare `.` or `..` stays a word (a blank code, a
  form's own value), and `./…` or `../…` there is refused: a form holds no relative address. A `string` or `symbol`
  slot takes `.` and `..` as the string or symbol they were.
- **Relative text in the binary and tagged spellings**: JSON's `$addr`, MessagePack's `0x1d` and CBOR's address tag
  accept relative text.
- Each is a case of the codecs' conformance suite.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `Language.definitions` | absent (no definitions) | a language opts in, naming its kinds, forms and keys | fixed words in core: a language's words in the tree |
| `ExpandOptions.maxNesting` (`DefinitionsSpec.maxNesting`) | 32 | nested templates are shallow (3 to 4 deep) | `MaxDepth` (512): a cycle found late |
| `ExpandOptions.maxNodes` (`DefinitionsSpec.maxNodes`) | 10^7 placed values: nodes, list items, record fields (the authors, 2026-12-08: "Agree, maxNodes 10^7"; 2026-12-09: values counted, "Agree all four") | a hundred times a large written document; per-copy data is columns, never uses | 10^6: ten times a realistic document |
| The def resolver (`ValidateOptions.resolve`, `ExpandOptions.resolve`) | absent: defs in the tree only | a library is the host's | a global registry: state outside the call |
| `ExpandOptions.cache` | absent: shared within the call | the caller holds what outlives a call | a module cache: leaks |
| `exposes` | absent: the root only (its params and children) | a def's inner body can change | the whole body exposed: brittle |

## Rejected alternatives

- **Definitions as a language's own pass**: every language would write expansion, overrides and cycle checks again,
  and their refs would not follow moves through `repr`'s index.
- **Expansion stored in the tree**: the spec would hold derived data (§derived-data-outside) and an edit to a def
  would be many edits.
- **Overrides as a record of paths**: a stored patch has addresses that follow renames, an inverse and a merge; a
  record of paths would need all three again.
- **A strength order among overrides**: one rule (outer over inner, use over def) answers every case one writer a
  value can produce.
- **A `def` parameter type** (a definition passed as an argument): no case writes one; a later slice adds it when a
  language does.
- **A default at the hole**: two places for one default, and holes of one parameter disagreeing.
- **Relative refs leaving a body**, and a relative `def` or ref argument inside one: no case writes one, and a shared
  instance would mean a different thing at each place.
- **`exposes` on the def node**: a second base for relative addresses beside the holder.
- **A list of ids as `exposes`' shorthand**: a second spelling of one record; a language lowers its own.
- **The expanded hash stored or pinned**: it is a key for a cache, and a pinned one would make its combination a hash
  version.
- **A bound on distinct nodes**: the placed ones bound what a caller walks, and are never fewer.
- **`expand` rewriting outside refs into instances**: the derived tree would hold refs no written tree holds; the
  table maps them.
- **`with` typed for the codecs when the def is found**: a text would read differently with and without its library.
- **Computed repetition** (a block repeated per item of an argument), **recursive named expressions** (evaluated) and
  **override lists over a subtree with form steps** (a selection, not a node): the language's. `repr` holds no
  computation and an applied op never targets a form.
- **Exposure required for every override**: the plainest def would expose its whole body to let a use set a root
  param.

## Consequences

**Fits**: the schema's slot and ref types, the ref index's referrers, stored patches walked by their own rule, the
resolver table (`exposed`), the spec's reserved "Definitions wait" and "Relative addresses are not read".

**Changes a public API**:

- `repr/schema`: `Language.definitions`, `DefinitionsSpec`, `DefinitionKeys`, `DefResolver`, `ResolvedDef` (here
  only), `ValidateOptions.resolve`, `exposedResolver`, the ops' shapes (declared here, re-exported by `repr/patch`), the
  override language `<id>.override` (built and memoized here),
  `repr.schema.def.*` codes; `declaredColumnPlaces` and `ColumnPlaces` leave it (no composer reads them;
  §repr-unreleased).
- `repr/tree`: `AddressPattern.up`, `resolveRelative`, `printPattern`, `isRelativeWord`, `ParseAddressOptions`
  (`parseAddress`'s `relative`), relative address atoms and the grammar.
- `repr/patch`: `patchLanguage(language, { override: true })`; the eight ops' rule reads "an applied op never targets
  a form".
- `@molstar/core/repr/def`, an entry above `patch` (`patch` ← `def`): `expand`, `ExpandOptions`, `Expansion`,
  `ExpandCache`, `expandCache`, `usesOf`, `repr.def.*` codes.

**Not additive for a reader of patterns**: relative atoms reach any language's tree through the codecs, defs or no
defs. Every reader of `pattern.segments`, found by grep, in core and Seq\*, meets a pattern with `up`. RELATIVE either
resolves patterns before they reach a reader, or each reader handles `up` or refuses a relative pattern, in the same
change. Everything else is additive for a composer that names no definitions.

**Order**: relative addresses first (every later part reads them, with their spellings); then `schema/validate.ts`
split along its seams; then definitions and uses in schema; then their integrity in patches; then expansion with
plainness by place. Needs [atoms](atoms.md) (address atoms, relative ones) and stored patches as overrides.

**Followups, not built**:

- **A kind with a fallback body** (a kind's declaration naming a def as its body, expanded only for a reader without
  the kind's implementation): built when a language asks; the def resolver is its hook.
- **A written-to-derived memo** (a written node mapped to its derived one across calls), so an edit walks less than the
  written tree: built when a measurement asks.

**Risks**:

- *Identity*: a use's hash does not move when its def changes (it holds an address): a holder keying on the use's
  hash alone recomputes nothing. The cache key holds the def's expanded hash; a holder keys on the derived subtree's
  hash, which moves. Stated in the spec, tested.
- *Refs through instances*: a ref from outside passes through a use's skeleton (an id path on its surface) or an exposed
  step (a name site), never by an id run alone; a use's `set` addresses read through its def's skeleton. Tested by the
  patch conformance cases.
- *The skeleton against the apply*: two dry runs over ids could disagree; a test holds them equal.
- *Performance*: expansion of 10^3 uses of one def with equal arguments builds one instance and a root per use; the
  bounds cost a walk of the uses, never a build; after an edit, the changed instances and one walk of the written
  tree.

## Tensions

- **Exposure against convenience**: a descendant's override needs an exposed name, so a quick override of an inner
  value means editing the def. Settled: the root's params and children are always the surface, which covers the
  plainest defs; deeper is exposed by name, which survives renames inside the body.
- **`exposes` on a body root of any kind**: the body root carries a key its kind may not declare. Settled: validation
  reads it on a def's body root by its role, and the instance drops it.
- **A def's edit reaching every use**: a person editing a def may not see its uses. Settled for the tree: the uses are
  its referrers, re-validated by the apply and listed by `usesOf`; showing them is a holder's.
- **Sharing against identity-keyed reads**: a shared instance is one object at many places. Settled: what depends on
  place (plainness, D6; relative refs, D2) reads the place on the walk, never the object, and relative refs stay inside
  a body.
- **Refs leaving a body, and relative refs in content with no address**: a template that points at its surroundings by
  a relative path cannot be written, nor a node in a slot by one. Carried: no case writes either; a slice that needs it
  keys an instance by where it sits.

## Self-check

- **The claim**: one reuse mechanism in the tree serves every language, keeps patches on what is written, and costs a
  holder only what an edit changes.
- **Negated**: if reuse were expansion stored in the tree, edits to a definition would be edits to every copy, and two
  copies could disagree; if an instance were keyed by its def's written hash, an inner def's edit would leave an outer
  instance stale; if a use could address any node of its body, a def's body could never change; if a relative ref
  could leave a body, one shared instance would name a different node at each place; if outside refs into instances
  were rewritten, the derived tree would hold refs no one wrote.
- **What the negated world explains**: why expansion is derived, keyed by the expanded hash and cached by its inputs'
  hashes; why overrides are a patch language on a surface of the root and exposed names; why relative refs stay inside
  a body, an instance keeps its surface's ids, and plainness reads the place. Built in slice-2; the fallback body and
  the written-to-derived memo are followups; refs leaving a body are carried above.

## In the specs

| Decision | Where | Lane |
|---|---|---|
| Relative addresses: grammar, one base, atoms, resolution, unresolved patterns, no base without an address; the "not read" line removed | repr › Addresses › Relative addresses | RELATIVE |
| Relative refs in moves and link integrity; a stored patch's `at` absolute | repr-patches › Patches › Relative refs | RELATIVE |
| The word rule | repr-codecs › Atoms' spelling | RELATIVE |
| Relative text in `$addr`, `0x1d` and CBOR's address tag | repr-codecs › Codecs | RELATIVE |
| `schema/validate.ts` along its seams, no behaviour change | design-only: a split with no decision of its own | SPLIT-V |
| Definitions and uses, their kinds, forms and keys named by the language; the body root; a use read as its root's kind; the skeleton and the ops' shapes; the transitive uses; the def resolver in validation; the "No definitions" line removed | repr-schema › Schema › Definitions | DEFS-SCHEMA |
| Holes, defaults in the declaration, arguments by name, `with` untyped | repr-schema › Schema › Parameters inside a body | DEFS-SCHEMA |
| The surface, `exposes`, the exposed step and its resolver | repr-definitions › Definitions › The surface | DEFS-SCHEMA |
| Refs inside a body stay inside it | repr-schema › Schema › Parameters inside a body › Relative refs inside a body stay inside it | DEFS-SCHEMA |
| The override patch language; an applied op never targets a form | repr-patches › Patches › The override patch language | DEFS-INTEGRITY |
| Integrity: refs through a use, name sites, ids a `set` names, removing and renaming a def, re-validation of uses, the resolver's addresses | repr-patches › Patches › Through uses | DEFS-INTEGRITY |
| A use's `set` one key to merge and diff | design-only: a test DEFS-INTEGRITY writes, no mechanism | DEFS-INTEGRITY |
| Expansion: the override rule, refs into instances and the exposed table, applying a `set`, bounds, the expanded hash, sharing, the cache, severities | repr-definitions › Definitions › Expansion | EXPAND |
| Change classes from `Changes` alone; `usesOf` | repr-patches › Patches › Change classes | EXPAND |
| Plainness by place in JSON and the S-expression | repr-codecs › Codecs › Where a column is plain and where tagged | EXPAND |
| The `repr.def.*` and `repr.schema.def.*` namespaces | repr › repr: the tree core › Issues | DEFS-SCHEMA, EXPAND |
| The folder table's `def/` row; `patch` ← `def` | repr › repr: the tree core | EXPAND |
| The `./repr/def` export | design-only: `packages/core/package.json`, the orchestrator's at EXPAND's merge | orchestrator |
| The bounds' defaults, the resolver, the cache, `exposes` absent | repr › Configuration | DEFS-SCHEMA, EXPAND |
