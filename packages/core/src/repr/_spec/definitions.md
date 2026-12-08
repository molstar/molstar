# repr: definitions

Part of the [`repr` spec](README.md): what a use may name inside its instance. Definitions, uses and holes as a language
names them are [schema](schema.md)'s.

## Definitions

An **instance** is a use's def's body root at the use's place: its kind, params and children, carrying the use's id, the
root's children keeping theirs, the use's `set` applied. Its ids are read from the instance skeleton
([schema](schema.md), Definitions).

### The surface

- **The surface of an instance** is what a use's `set` and a ref from outside may name: the root itself and its
  children, always (overridable as a kind's params are); the descendants its def exposes; a node an earlier op of the
  same `set` inserted, or a chain's `set` (the content of the instance root, as a nested use's inserts are), and what is
  below it (an inserted use's own instance on its own surface only); and, through a use on the surface, that use's own
  surface. Why: a def's body beyond its surface may change without breaking its uses, and the plainest def needs no
  exposed name for a use to set its root's params.
- **A `set` on the surface**: at the root (`.`) only `set`, `unset` and `remark` apply, and an insert under it is on the
  surface. An op whose `at` (or an insert's or move's `parent`) names a node that exists off the surface, or any other
  op at `.`, is `repr.schema.def.surface`, an error; so is a well-formed address the skeleton cannot follow: an exposed
  step after a node that is no use, or a name the def does not expose. A malformed one (from the root, stepping above
  the instance with `..`, a subtree, a form other than one exposed step, an exposed step not last or not naming one
  name) is `repr.patch.op` at validation as at apply, on an unresolved use too: the form needs no instance. Why: one
  input, one code; `def.surface` says the address is off the surface, not unreadable. An op whose node is not there is
  no surface issue: expansion skips it. Otherwise a `set` is a stored patch of any op (a host adds children to its
  instance, removes or replaces a root child). Ops are judged in order over the skeleton, so an earlier op's insert,
  move or rename is what a later op sees.
- **`exposes`**, on a def's body root whatever its kind declares (read by its role; anywhere else a param the kind
  lacks): a record from a name to a relative address from the body root, `./a/b`, or through a use inside it,
  `./x/(<exposed> y)`; normalized to address atoms, so they are refs and follow a rename inside the body while uses keep
  the name. An address from the root there is `repr.schema.ref.address`, one with `..` `repr.schema.def.outward`. Past a
  use inside the body (or the inner use of a chain), a name reaches only that use's surface; an address off it, or one
  the skeleton cannot read (a form other than one exposed step last, an exposed step after a node that is no use), is
  `repr.schema.def.surface` and names nothing. Why: a def cannot promise what its inner use does not. Absent: the
  surface is the root's. A **chain** (a body root that is a use) inherits the inner def's names and adds its own body
  root's, the outer's winning on a name both hold, each resolved through the skeleton (the inner use's `set` applied). A
  name follows the moves and renames of the `set`s it passes through; a name whose node an op removed names nothing.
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
  applied, on the surface only; a node past the surface is `repr.schema.def.surface`. Why: a ref from outside names what
  the use's def promises, as a `set` does, and an id the def may move or rename is never reached by an id run alone.
