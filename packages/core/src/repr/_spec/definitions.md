# repr: definitions

Part of the [`repr` spec](README.md): what a use may name inside its instance, and expansion. Definitions, uses and
holes as a language names them are [schema](schema.md)'s.

## Definitions

An **instance** is a use's def's body root at the use's place: its kind, params and children, carrying the use's id, the
root's children keeping theirs, the use's `set` applied. Its ids are read from the instance skeleton
([schema.md](schema.md) "Definitions", The instance skeleton).

### The surface

- **The surface of an instance** is what a use's `set` and a ref from outside may name: the root itself and its
  children, always (overridable as a kind's params are); the descendants its def exposes; a node an earlier op of the
  same `set` inserted, or a chain's `set` (the content of the instance root, as a nested use's inserts are), and what is
  below it (an inserted use's own instance on its own surface only); and, through a use on the surface, that use's own
  surface. Why: a def's body beyond its surface may change without breaking its uses, and the plainest def needs no
  exposed name for a use to set its root's params.
- **A `set` on the surface**: at the root (`.`) only `set`, `unset` and `remark` apply, and a `remove` or `move` with
  `child` (`.` then a parent: the instance root holds children as any parent); an insert under it is on the surface. A
  child with an id taken by index is judged on the surface as by its address. An op whose `at` (or an insert's or move's
  `parent`) names a node that exists off the surface, or any other op at `.`, is `repr.schema.def.surface`, an error; so
  is a well-formed address the skeleton cannot follow: an exposed step after a node that is no use, or a name the def
  does not expose. A malformed one (from the root, stepping above the instance with `..`, a subtree, a form other than
  one exposed step, an exposed step not last or not naming one name) is `repr.patch.op` at validation as at apply, on an
  unresolved use too: the form needs no instance. Why: one input, one code; `def.surface` says the address is off the
  surface, not unreadable. An op whose node is not there is no surface issue: expansion skips it. Otherwise a `set` is a
  stored patch of any op (a host adds children to its instance, removes or replaces a root child). Ops are judged in
  order over the skeleton, so an earlier op's insert, move or rename is what a later op sees.
- **`exposes`**, on a def's body root whatever its kind declares (read by its role; anywhere else a param the kind
  lacks): a record (or a node of the record kind: [schema.md](schema.md) "Definitions", Record kinds) from a name to a
  relative address from the body root, `./a/b`, or through a use inside it, `./x/(<exposed> y)`; normalized to address
  atoms, so they are refs and follow a rename inside the body while uses keep the name. A value that is no record is
  `repr.schema.param.type`; an address from the root there `repr.schema.ref.address`, one with `..`
  `repr.schema.def.outward`. Past a use inside the body (or the inner use of a chain), a name reaches only that use's
  surface; an address off it, or one the skeleton cannot read (a form other than one exposed step last, an exposed step
  after a node that is no use), is `repr.schema.def.surface` and names nothing. Why: a def cannot promise what its inner
  use does not. Absent: the surface is the root's. A **chain** (a body root that is a use) inherits the inner def's
  names and adds its own body root's, the outer's winning on a name both hold, each resolved through the skeleton (the
  inner use's `set` applied). A name follows the moves and renames of the `set`s it passes through; a name whose node an
  op removed names nothing.
- **`(<exposed> <name>)`**: an address step only, its word the language's (`definitions.exposed`), never a node's kind.
  `exposedResolver(language, resolve?)` is its form resolver for selection over the written tree
  (`SelectOptions.resolvers`): on a use, or on a node holding one use in a slot (a use holding another use in `with` is
  itself the one), it names the node the use's def exposes, after the use's `set`. Its result is
  `{ kind: 'other', type: 'exposed', value }`, `value` one exported `ExposedTarget` (`at` the use's address, `name`,
  `path` the node's ids below the use) a matched use: the name sites of a ref through a use read it, so a step after it
  is `repr.tree.address.resolver`: the step ends an address, and a ref through it is judged by its use and its name. A
  matched node with no use is passed over (`repr.schema.def.surface` when every one is); a name not exposed is
  `repr.schema.def.surface`; a slot's use naming its def by a relative address `repr.tree.address.relative`; a use whose
  def is found nowhere `repr.schema.def.unresolved`, a warning, and no target; a use whose def has no instance (a cycle,
  nesting or nodes past the bound) `repr.schema.def.surface`. A resolver keeps the defs' skeletons and the def
  resolver's answers per tree root for its own life, so the def resolver it is given must answer alike over that life.
  Why: one selection's steps, and the selections over one tree, read one structure, built once.
- **Refs through a use, in the written tree**: an id path past a use resolves by its def's skeleton, the use's `set`
  applied, on the surface only; a node past the surface is `repr.schema.def.surface`; an exposed step after a use names
  by the name. Why: a ref from outside names what the use's def promises, as a `set` does, and an id the def may move or
  rename is never reached by an id run alone. How an edit re-judges them is link integrity's ([patches.md](patches.md)
  "Patches", Through uses).
- **Paths inside a record-kind node**: an issue or a ref site inside a node of the record kind at `parameters`, `with`
  or `exposes` is at the record's path with the node's `params` step (`['params', 'with', 'params', 'x']`), as the
  untyped walk of a node gives it. An op's path stops at the key: a `set` of the whole key is a value change of it; a
  `remark` reaches inside as into any node. Why: the path is where the value is written, read the same by every walk.

### Expansion

`expand(language, root, options?)` (`@molstar/core/repr/def`) gives the **derived tree** a holder computes from; it is
never stored and never patched. `ExpandOptions`: `maxNesting`, `maxNodes`, `resolve` (the def resolver), `cache`,
`languages`. `Expansion`: `root` (absent only past a bound or on a cycle), `issues`, `nodes` (placed), `exposed`.

- **The derived tree**: every use outside a def body replaced by its instance; def nodes kept as written, their bodies
  unexpanded (a use inside a body is expanded at each instance, never in place). Uses in a slot, in a node argument
  where it lands and in a node an override inserts are expanded too, and count for cycles, nesting and the node bound as
  any use. Why: a holder reads one tree with no definitions left in it, and the written tree stays what patches edit.
- **Holes filled top-down**: a hole takes its argument, else its parameter's default; an optional parameter with neither
  leaves no value (the key unset, the list item or arg left out); a name the def does not declare is kept as written
  (validation's), whatever the use's arguments hold. A body passing its hole to a nested use's arguments or overrides
  fills them from its own. The filled body is normalized, so an argument takes its slot's type. Why: `with` is untyped
  for the codecs, and the instance's values are its slots' whatever its arguments.
- **The instance at its place**: its root carries the use's id; its params are the root's overlaid by the use's own
  (other than the definition keys), its custom data the root's overlaid by the use's (the use's winning on a key both
  hold), its remarks the root's then the use's; the body root's `exposes` is dropped. A relative ref argument outside a
  body is made absolute against the use, so it names one node wherever the body places it.
- **Overrides applied inner to outer**: instances are built bottom-up, each use's `set` applied after its inner uses',
  so an outer override wins over an inner one and an override over its def; a use's own params are overlaid before its
  `set`, so a root override of the same key wins over them. **A `set` applied** op by op, each as `applyPatch` applies
  it: each address read in the instance the earlier ops left (an exposed step to its ids first: an applied op never
  targets a form); an op whose node is gone, that names a node off the surface, that cannot be read or that `applyPatch`
  would refuse is `repr.def.set` and skipped, the rest applied. No validation, no link integrity and no ref following:
  an instance keeps its refs as written. Why: what validation reports is validation's, and expansion of an invalid tree
  still gives what it can.
- **Refs into an instance**: the instance root keeps the use's id and its children theirs, so an outside ref to a
  surface node is an id path that resolves in the derived tree as written. `Expansion.exposed` maps each outside ref
  through an exposed step (in a node's params, a use's arguments included), by its resolved absolute text, to the
  exposed node's id path: the use's address then the path inside its instance, after its `set`. A use held in a slot
  gets no entry: its instance has no address, and its names' paths read from its holder could name the holder's own
  nodes, so no entry is better than a wrong one. A ref in a node with no address (under an id-less node) is read as any
  outside ref: an absolute one gets its entry, a relative one has no holder (validation's). A nested instance keeps its
  names under an outer override that copies its root or moves it. Only the refs in params are read (a use's arguments
  included), never a `set`'s values, `custom` data or remarks. `expand` never rewrites a ref. Why: the derived tree
  would otherwise hold refs no one wrote.
- **Bounded**, never truncated: nesting past `maxNesting` is `repr.def.nesting`; more **placed** values than `maxNodes`
  `repr.def.nodes`, counted over the whole derived tree under the one cap: a node, the values in its params, its custom
  data and its args, read alike (a node in them, id-less, a data form; each list item and record field, and what it
  holds; a scalar there is its node's) and its children's, a shared instance at every place it sits, a hole's argument
  at each place it lands; remarks are not counted (outside meaning); a derived height past `MaxDepth` `repr.def.depth`;
  a def reaching itself `repr.def.cycle`, through a body, an argument, an override's insert or a parameter's default.
  The bounds are each call's options, defaulting to the language's, never a codec's; distinct nodes are not bounded
  apart, as they are never more than the placed values. A language with no definitions has the written tree as its
  derived tree, its placed values bounded alike (`maxNodes` the call's, else the default, [README.md](README.md)
  "Configuration"; its depth is its reader's). Why: a caller walks placed values, a wide list as surely as many nodes,
  whatever the language.
  - **Where the cap holds**: as each instance is built, so a refusal comes at the first instance past it. A use's
    arguments and its overrides are bounded on their own at the use, counted before they are keyed: a use whose
    arguments or overrides alone pass the cap is refused, whether its body uses them or not, and a refusal never hashes
    what it refuses. Cycles and nesting are refused before an instance is built, a parameter's default holding a use
    with the body. Why: what an instance places is known once its holes are filled and its overrides applied; arguments
    and overrides are what a caller can make wide at no cost of its own.
  - **Read once an object**: a value held at many places (a shared instance, or an argument doubled on,
    `:with (:x [(arg x) (arg x)])`) is counted, keyed, listed for its uses, filled, made absolute, normalized, sized,
    placed, measured and judged once an object, so a doubling of 2^n places costs its n distinct objects. Read by place,
    each after it is counted, so never past the cap: a use's `set` (keyed by its revision, applied op by op) and a def
    of the tree as written (keyed by its revision, The expanded hash): a def whose body places more than the cap, as its
    instance counts it and validation does, or whose parameters do, is refused before it is keyed. Why: the bound is
    read in the time of what it admits, never of what it refuses.
- **The expanded hash** (a cache key only, never stored or pinned): H(the def's revision as written, then the expanded
  hashes of the defs its uses name, in its body then in its parameters' defaults, in the order written); a resolver's
  def by its own hash, namespaced apart. By revision, so a remark-only edit of a def is served fresh; Merkle, so an
  inner def's edit moves every def that reaches it. A def's revision is its written text's, read by place as the tree's
  own hash reads it, never an instance, and only once the def is counted (Bounded). Why: a def's written hash does not
  move when an inner def of its chain does.
- **Shared by inputs**: an instance is keyed by its def's expanded hash, its arguments' record as read (by name: a
  record-kind node's params, its own remarks outside the key) and its `set`'s revision, each with the expanded hashes of
  the defs the uses inside it name, so uses writing either spelling of the arguments share an instance, and a def
  written in the two spellings keys apart (its revision). Uses with equal keys share one instance below its root (a part
  no hole or override touches is the def's own object). Why: an instance keeps its refs as written and they stay inside
  its body, so its key is independent of where it sits.
- **The cache** (`expandCache()`, `ExpandCache`, the caller's): keyed by the language's id and version, then by the
  instance key; each entry keeps its nesting and placed size, checked against the call's bounds on a hit; two
  generations, so what the last call used survives a call and the rest is dropped. Never persisted. After an edit only
  the changed instances are rebuilt and the written tree is walked once. Why: a holder re-expands after every patch, and
  a module cache would leak.
- **Severities** (`DefIssues`): past a bound and a cycle are errors and drop the root; every other issue a warning that
  keeps it: `repr.def.unresolved` (a use whose def cannot be read, kept as written, each cause its own message: found
  nowhere; no body root, only the use naming it, never a def whose body or override holds that use; its `def` no
  address, not a plain address of one node, relative inside a body, or relative with no holder), `repr.def.set` (an op
  skipped), `repr.def.ref` (a ref inside an instance that names no node of it or of the derived tree, leaves it, or
  steps through an exposed name: kept as written; one with no holder, in a node an override writes in a value, is
  validation's and kept as written with no issue). Each instance is judged whole, after its `set`, by what it holds
  alone, never by what was expanded before it. A warning is said once a cause, with its count and first places. An issue
  is said at the nearest addressed node: a use at its address, a use held in a slot at its holder's, one under an
  id-less node at its nearest addressed ancestor's; an issue inside an instance at the use outside every body that
  places it. Why: an instance shared by its key says the same wherever it is placed, a use's def has one reason it
  cannot be read, and a place a holder can name is one it can show.
- **An unresolved use** is kept as written: the uses in its `with` and `set` are not placed.
- **The uses a def's edit reaches**, `usesOf(language, root, def, options?)`: its uses (a use in a slot, an argument or
  an override by the addressed node holding it; a use with no address, under an id-less node, by its nearest addressed
  ancestor, as [patches.md](patches.md) "Patches", Link integrity places an address-less node), then for each use inside
  another def's body that def's, through chains and nested exposed paths, each once, to `maxNesting` levels; one walk of
  a root finds its direct uses for every def. Link integrity and re-validation reach a def's uses so too, from the
  apply's refs. Why: what recomputes or re-checks after an edit of a def costs its uses, never the tree; a holder maps
  an edit inside a def, classed at the def's address, to the instances to recompute.
- **Identity**: a use's hash does not move when its def changes (it holds an address); the derived subtree's does. A
  holder keys what it computes on the derived tree, never on a use.
