# Definitions: a named subtree with typed parameters, used by address with arguments and overrides, expanded by a bounded pass

## Intent

Anything a spec uses more than once (a look, a recipe, a template of parts) is written once and used by name. Without it, a
language on `repr` copies the subtree or invents its own reuse; each copy edited apart drifts, and each language's
reuse differs. `repr` gives one mechanism: a **definition** holding one body root, with typed parameters and exposed
names; a **use** that names it by address with arguments by name and overrides by **relative address**; one override
rule; and an **expansion** pass whose result a holder computes from, while patches edit only what is written (R10,
R11).

## Precedents

- USD's inherits and specializes, with its composition arcs: taken, a definition's edit reaches every use, an override
  at a use wins; not taken, strength ordering between arcs (one tree, one writer a value, so one rule suffices).
- Nix's overridable attribute sets and CSS custom properties: taken, overrides by path, the outer winning over the
  inner; not taken, computed overrides (a definition holds no computation).
- `repr`'s stored patches: taken, a list of ops with relative `at` is an override list, and it follows renames and
  counts in link integrity.
- Mol\*'s state templates (builders that write a subtree with parameters): taken, parameters typed as params are;
  not taken, templates as code.

## Decision

### D1 A definition and a use

- **Kinds the language names**: `Language.definitions?: DefinitionsSpec`; a language without it has no definitions.

  ```ts
  // @molstar/core/repr/schema
  export interface DefinitionsSpec {
    readonly def: string;        // the kind of a definition
    readonly use: string;        // the kind of a use
    readonly arg: string;        // the data form a body writes for a parameter
    readonly maxDepth?: number;  // expand's default, else 32 (D4)
    readonly maxNodes?: number;  // expand's default, else 10^7 (D4)
  }
  ```

- **A def** node: its id the definition's name; `params.parameters` a record from a name to a `ParamSpec` as data (its
  type, `required` or a `default`: a parameter is one or the other); `params.exposes` (D5); **one child, the body
  root** (none, or more than one, is `repr.schema.def.body`).
- **A use** node (a child, or a node in a slot): `params.def` an address atom naming a def; `params.with` a record of
  arguments by parameter name; `params.set` a stored patch whose ops address the instance (D5).
- **The instance is the body root**: expanded, a use is replaced by its def's body root (its kind, params and
  children), carrying the use's id at the use's place, its parameters substituted and the use's `set` applied (D4).
  A chain is a body root that is itself a use: its instance is the inner def's root, so the outer instance's surface
  holds the inner root's params.
- **Validation reads a use as its def root's kind**: a use fits where a node of that kind fits (a parent rule, a
  kind-typed slot), and its children are none (a use's content is its `set`). A use whose def the tree does not hold
  and no resolver gives (D4) is not kind-checked.
- **Where definitions live** is the language's (a container kind, a library slot); `repr` finds a def by its address.
  Def nodes stay in the derived tree where written; a holder skips the def kind as any kind it does not compute from.

### D2 Relative addresses

- **Grammar**: `relative = ("." | "..") ("/" "..")* ("/" step)* ["/*"]`: `./a/b`, `../c`, `../../../c`, `.`; the whole
  grammar is built, and the forms no written case uses (`../`, `/*` after a relative start) are proved by core's
  conformance cases. Resolved against the address of the node that holds the value (a param's node); inside a def's
  `exposes` and a use's `set`, against the instance's root. Above the root is `repr.tree.address.relative`.
- **Atoms**: an address atom whose pattern is relative (`AddressPattern.up`: absent for an absolute address, else the
  count of `..` steps, `.` is 0) ([atoms](atoms.md), A3); printed canonically (`./a`, never `./x/../a`). `resolveRelative(
  pattern, holder)` (`repr/tree`) gives the absolute pattern or the issue.
- **Moves**: a relative ref whose holder and target move together is unchanged; one whose target or holder moves
  apart is rewritten as the relative address from its holder's place to its target's. Link integrity reads it through
  its resolution.
- **Inside a body**: a relative ref resolves per instance. Link integrity of the written tree judges one whose target
  lies inside the body; one that leaves the body is the instance's to resolve, and `expand` reports it when it names
  nothing (`repr.def.unresolved`).

### D3 Parameters inside a body

- **`(<arg> <name>)`**: a data form of the kind the language names (`definitions.arg`), its one positional value the
  parameter's name. A body writes it where a value goes: any typed slot inside the body takes it in place of a value,
  checked against the parameter's type (a slot of another type is `repr.schema.def.arg_type`; a name the def does not
  declare `repr.schema.def.arg_unknown`).
- **A default lives only in the parameter's declaration** (`ParamSpec.default`); a form at a hole carries no default.
  A language that spells a default at the hole lowers it into the declaration.
- **A use's arguments are a record by name** (`params.with`); a language with positional spellings maps them to names.
  An argument may be an `(arg …)` of an enclosing def (a body passing its parameter to a nested use).
- **A ref parameter** (`ref` type) takes an address atom; a relative one is resolved against the use that holds it
  and substituted as that absolute address, so it names the same node wherever the body places it.
- **Validation of a def** checks its body as written (its `(arg …)` forms by their parameters' types; the body root's
  parent rule is read at each use, D1); a **use** checks its arguments against the parameters (a missing required one
  `repr.schema.def.arg_missing`, an unknown one `repr.schema.def.arg_unknown`, a type) and its `set` against the
  surface (D5).

### D4 Expansion

```ts
// @molstar/core/repr/def
export interface ResolvedDef { readonly def: Node; readonly hash: string }
export type DefResolver = (address: AddressAtom) => ResolvedDef | undefined;   // declared in repr/schema, re-exported
export interface ExpandOptions {
  readonly maxDepth?: number;       // default: language.definitions.maxDepth, else 32
  readonly maxNodes?: number;       // default: language.definitions.maxNodes, else 10^7
  readonly resolve?: DefResolver;   // defs outside the tree; absent: the tree's only
  readonly cache?: ExpandCache;     // instances kept across calls; absent: within the call
  readonly languages?: (id: string) => Language | undefined;
}
export interface Expansion {
  readonly root?: Node;             // absent when an error is among the issues
  readonly issues: readonly Issue[];
  readonly nodes: number;           // distinct nodes made
}
export function expand(language: Language, root: Node, options?: ExpandOptions): Expansion;
export function expandCache(): ExpandCache;
```

- **The derived tree**: every use replaced by its instance (D1), `(arg …)` substituted (the argument, else the
  parameter's default), the use's `set` applied: inner uses first, then outer, so an outer use's override wins over an
  inner one's and an override at a use wins over the definition. The derived tree is never stored and never patched;
  holders compute from it.
- **A def by address**: a use's `def` names a def in the tree; one the tree does not hold is asked of the **def
  resolver** (`ExpandOptions.resolve`: an address to a def and its hash); neither is `repr.def.unresolved`. The
  resolver's hash stands for the def's expanded hash (a def whose meaning differs gives another hash).
- **Bounded**: nested uses to `maxDepth` (`repr.def.depth`), the distinct nodes made to `maxNodes`
  (`repr.def.nodes`; an instance shared by N uses counts once, the root each use carries its id on counts per use), a
  cycle of definitions `repr.def.cycle`. Both bounds are options of each call, with a default the language sets
  (`Language.definitions`), never a codec's. Past either, issues and no derived tree, never a truncation
  (§bounded-work).
- **Shared**: an instance is keyed by the def's **expanded hash** (the def with its inner uses expanded, computed
  bottom-up and cached, so an edit of an inner def of a chain moves the outer's key), the **arguments' hashes** (a ref
  argument by its address, as every ref) and the **overrides' hash** (its `set`). Two uses with equal keys share one
  instance below its root; the cache (`ExpandCache`) keeps instances across calls, so an edit elsewhere re-expands
  nothing and an edit of one use's override re-expands that instance (Merkle). An instance keeps its refs as written,
  so its key is independent of where it sits.
- **A use's `set` op that does not apply** on the instance (its target gone from the body) is `repr.def.set`, a
  warning: the op is skipped, as a stored patch's step reports its own ops.

### D5 The surface, exposed names and integrity

- **The surface** of an instance is what a use's `set` and a ref from outside may address: the instance root's own
  params and children, always (overridable as a kind's params are), and the descendants its def exposes. A `set` op
  whose `at` (or an insert's or move's `parent`) names a node off the surface is `repr.schema.def.surface`; a node an
  earlier op of the same `set` inserts is on it. A use's `set` is a stored patch of any op (a host adds children to its
  instance, removes or replaces a root child).
- **`exposes`**: a record from a name to a relative address into the body, resolved against the body root (`.`); a
  list of ids is its shorthand (`[a, b]` is `{ a: ./a, b: ./b }`). Absent, the surface is the root's. A rename inside
  the body rewrites the map (its values are refs, which follow moves) and uses keep the name.
- **`(exposed <name>)`**: an address step that names an exposed node; `repr` provides its resolver
  (`exposedResolver`, `repr/schema`, for `SelectOptions.resolvers`). It resolves on a use, or on a node holding one use
  in a slot (`/host/(exposed tip)`), and ends the address: a step after it is `repr.schema.def.exposed`, so a ref
  through it is judged by its use and its name. In a use's `set`, `./(exposed <name>)` names the node the def exposes;
  `expand` resolves it to its id path before the op applies.
- **Integrity**: a use's `set` addresses resolve through its def, so the ref index holds them with the def's
  referrers. Removing an exposed name (or its key renamed) that a use's `set` or a ref reaches is refused, as a
  dangling ref is (`repr.patch.dangling`); removing an exposed node dangles the map's ref. Renaming a body node a use's
  `set` names by id rewrites it in the same patch; removing one dangles it.
- **Removing a def in use** dangles its uses' `def` refs: refused as any dangling ref; the uses are its referrers in
  the ref index. **Renaming** it rewrites every use's ref in the same patch (refs follow moves).
- **An edit of an instance** is a holder's command that writes an override at its use (`set` ops), never an op on
  the derived tree.
- **Change classes**: an edit inside a def is classed at the def's address; the holder maps it to the instances it
  expanded (their uses are the def's referrers).

### D6 Plainness by place

- **A column or an address atom is plain or tagged by its place**, in JSON and the S-expression (the codecs that take
  a language): an encoder decides on its walk, by the type declared where it stands, so one object held at a declared
  column or plain `ref` place and at an untyped one (custom data, `any`, an undeclared param or arg) is written plain
  at the first and tagged at the second. MessagePack and CBOR always tag. The codecs' conformance cases pin it: a tree
  built with shared objects and the same tree built without print alike.
- **Why**: `expand` shares one instance among the uses with equal keys, and a holder prints or stores what it built;
  a printing by object identity would depend on how a tree is built, never on what it is.
- **The walk** is the one the declared-order printer makes; the identity map (`declaredColumnPlaces`, `ColumnPlaces`)
  is no codec's input and leaves `repr/schema`.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `Language.definitions` | absent (no definitions) | a language opts in, naming its kinds | fixed kinds `def`/`use` in core: a language's words in the tree |
| `ExpandOptions.maxDepth` (`DefinitionsSpec.maxDepth`) | 32 | nested templates are shallow (3 to 4 deep) | `MaxDepth` (512): a cycle found late |
| `ExpandOptions.maxNodes` (`DefinitionsSpec.maxNodes`) | 10^7, distinct nodes made (the authors, 2026-12-08: "Agree, maxNodes 10^7") | a hundred times a large written document; per-copy data is columns, never uses | 10^6: ten times a realistic document |
| `ExpandOptions.resolve` | absent: defs in the tree only | a library is the host's | a global registry: state outside the call |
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
- **A `def` parameter type** (a definition passed as an argument, so a use's `def` is an `(arg …)`): no case writes
  one; a later slice adds it when a language does.
- **A default at the hole** (`(arg name default)`): two places for one default, and a use reading one hole's default
  where another hole of the same parameter has none.
- **The resolved targets of a body's outward refs in the cache key**: no case needs them; an instance keeping refs as
  written is independent of where it sits.
- **Computed repetition** (a block repeated per item of an argument), **recursive named expressions** (evaluated) and
  **override lists over a subtree with form steps** (a selection, not a node): the language's. `repr` holds no
  computation and an op never targets a form.
- **Exposure required for every override**: the plainest def would expose its whole body to let a use set a root
  param.

## Consequences

**Fits**: the schema's slot and ref types, the ref index's referrers, stored patches walked by their own rule, the
resolver table (`exposed`), the spec's reserved "Definitions wait" and "Relative addresses are not read".

**Changes a public API**: `Language.definitions`, `DefinitionsSpec`, `(arg …)`, `exposedResolver`, `DefResolver`,
`ResolvedDef` and `repr.schema.def.*` codes (`repr/schema`); `AddressPattern.up`, `resolveRelative`, relative address
atoms and the grammar (`repr/tree`); `expand`, `ExpandOptions`, `Expansion`, `ExpandCache`, `expandCache` and
`repr.def.*` codes (`@molstar/core/repr/def`, an entry importing `tree`, `schema` and `patch`); `declaredColumnPlaces`
and `ColumnPlaces` leave `repr/schema` (no composer reads them; §repr-unreleased). Additive for every composer that
names no definitions.

**Order**: slice-2: relative addresses first (every later part reads them), then definitions and uses, then
expansion with plainness by place; needs [atoms](atoms.md) (address atoms, relative ones) and stored patches as
overrides.

**Followup, not built**: **a kind with a fallback body** (a kind's declaration naming a def as its body, expanded only
for a reader without the kind's implementation): built when a language asks; the def resolver (D4) is its hook.

**Risks**:

- *Identity*: a use's hash does not move when its def changes (it holds an address): a holder keying on the use's
  hash alone recomputes nothing. The cache key holds the def's expanded hash; a holder keys on the derived subtree's
  hash, which moves. Stated in the spec, tested.
- *Refs through instances*: a ref from outside passes through `(exposed …)`, which link integrity reads by its use and
  its name, never by an id run alone; a use's `set` addresses read through its def. Tested by the patch conformance
  cases.
- *Performance*: expansion of 10^3 uses of one def with equal arguments shares one instance (nodes made: one
  instance's, and a root per use); re-expansion after an edit outside every def makes nothing.

## Tensions

- **Exposure against convenience**: a descendant's override needs an exposed name, so a quick override of an inner
  value means editing the def. Settled: the root's params and children are always the surface, which covers the
  plainest defs; deeper is exposed by name, which survives renames inside the body.
- **A def outside the tree, in validation and link integrity**: `expand` takes the resolver, but a use whose def the
  tree does not hold is not kind-checked (D1), and its `def` ref names no node. Carried, settled at the design's
  review; recommended: `ValidateOptions` and the patch options take the same resolver, and a `def` ref it answers is
  not dangling.
- **A def's edit reaching every use**: a person editing a def may not see its uses. Settled for the tree: the uses are
  its referrers; showing them is a holder's.
- **Sharing against identity-keyed reads**: a shared instance is one object at many places. Settled: what depends on
  place (plainness, D6; relative refs, D2) reads the place on the walk, never the object.

## Self-check

- **The claim**: one reuse mechanism in the tree serves every language, keeps patches on what is written, and costs a
  holder only what an edit changes.
- **Negated**: if reuse were expansion stored in the tree, edits to a definition would be edits to every copy, and two
  copies could disagree; if an instance were keyed by its def's written hash, an inner def's edit would leave an outer
  instance stale; if a use could address any node of its body, a def's body could never change.
- **What the negated world explains**: why expansion is derived, keyed by the expanded hash and cached by its inputs'
  hashes; why overrides are stored patches on a surface of the root and exposed names; why plainness reads the place.
  Built in slice-2; the fallback body is a followup; a def outside the tree in validation and link integrity is
  carried above.

## In the specs

| Decision | Where |
|---|---|
| Relative addresses: grammar, atoms, resolution, moves, refs inside a body | repr › Addresses › Relative addresses |
| Relative refs in moves and link integrity | repr › Patches › Refs follow a move or a rename |
| Definitions and uses, their kinds named by the language; the instance as the body root; a use read as its root's kind | repr › Schema › Definitions |
| Parameters and `(arg …)`; defaults in the declaration; arguments by name | repr › Schema › Parameters inside a body |
| Expansion: the override rule, the def resolver, bounds, the cache key, sharing | repr › Definitions › Expansion |
| The surface, `exposes`, `(exposed …)` | repr › Definitions › The surface |
| Integrity: exposed names, a use's `set`, removing and renaming a def | repr › Patches › Link integrity |
| Edits of an instance as overrides; change classes at a def | repr › Patches › Change classes |
| Plainness by place in JSON and the S-expression | repr › Codecs › Where a column is plain and where tagged |
| The bounds' defaults, the resolver, `exposes` absent | repr › Configuration |
