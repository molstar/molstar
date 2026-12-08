# Definitions: a named subtree with typed parameters, used by address with arguments and overrides, expanded by a bounded pass

## Intent

Anything a spec uses more than once (a look, a recipe, a template of parts) is written once and used by name. Without it, a
language on `repr` copies the subtree or invents its own reuse; each copy edited apart drifts, and each language's
reuse differs. `repr` gives one mechanism: a **definition** with typed parameters and exposed names, a **use** that
names it by address with arguments and overrides by **relative address**, one override rule, and an **expansion** pass
whose result a holder computes from, while patches edit only what was written (R10, R11).

**Provisional**: the direction is agreed (the authors, 2026-12-08: "agree the rest as recommended"); the details (D3's parameter form, D4's bounds, D5's
exposure rule) are settled by slice-2's plan against a language's cases, written before it builds.

## Precedents

- USD's inherits and specializes, with its composition arcs: taken, a definition's edit reaches every use, an override
  at a use wins; not taken, strength ordering between arcs (one tree, one writer a value, so one rule suffices).
- Nix's overridable attribute sets and CSS custom properties: taken, overrides by path, the outer winning over the
  inner; not taken, computed overrides (a definition holds no computation).
- `repr`'s stored patches: taken, a list of `set` ops with relative `at` is an override list, and it already follows
  renames and counts in link integrity.
- Mol\*'s state templates (builders that write a subtree with parameters): taken, parameters typed as params are;
  not taken, templates as code.

## Decision

### D1 A definition and a use

- **Kinds the language names**: `Language.definitions?: { def: string; use: string; arg: string }`; a language without it has no
  definitions. A **def** node: its id the definition's name, `params.parameters` a record of parameter types (each a
  `ParamType` as data, with an optional default), `params.exposes` a list of relative addresses into its body, its
  children the body. A **use** node (a child, or a node in a slot): `params.def` an address atom naming a def, `with`
  a record of arguments, `set` a stored patch whose ops address the instance by ids from its root.
- **The instance is the use**: expanded, the use node keeps its kind, id and place, and the def's body (its children)
  becomes its children; an override's `at` is an id path from the use.
- **Where definitions live** is the language's (a container kind, a library slot); `repr` finds a def by its address.

### D2 Relative addresses

- **Grammar**: `relative = ("." | "..") ("/" "..")* ("/" step)* ["/*"]`: `./a/b`, `../c`, `../../../c`, `.`; resolved against the
  address of the node that holds the value (a param's node; inside a use's `set`, the instance's root). Above the root
  is `repr.tree.address.relative`.
- **Atoms**: an address atom with `relative: true` ([atoms](atoms.md), A3); printed canonically (`./a`, never
  `./x/../a`).
- **Moves**: a relative ref whose holder and target move together is unchanged; one whose target moves apart is
  rewritten, kept relative when it can be. Link integrity reads it through its resolution.

### D3 Parameters inside a body

- **`(<arg> <name>)`**: a data form of the kind the language names (`definitions.arg`) a body writes where a value goes; any typed slot inside a def's body takes it in
  place of a value, checked against the parameter's type (a slot of another type is `repr.schema.def.arg_type`). A
  parameter's type may be `ref` (an address) or `def` (another definition, so a use's `def` may be an `(arg …)`).
- **Validation of a def** checks its body as written (its `(arg …)` forms by their parameters' types); a **use**
  checks its arguments against the parameters (missing required, unknown, type) and its `set` against the exposed
  names.

### D4 Expansion

- **`expand(language, root, options)`** gives a derived tree: every use replaced by its def's body, `(arg …)`
  substituted (the argument, else the default), the use's `set` applied (inner uses first, then outer: an outer use's
  override wins over an inner one's; an override at a use wins over the definition), the instance's root keeping the
  use's id and kind's place. The derived tree is never stored and never patched; holders compute from it.
- **Bounded**: nested uses to `maxDepth` (default 32), the expanded nodes to `maxNodes`, a cycle of definitions
  `repr.def.cycle`; past a bound, issues, never a truncation (§bounded-work).
- **Shared**: an instance is cached by (the def's meaning hash, the arguments' hashes, the overrides' hash, and the
  targets of the body's relative refs that leave the body, resolved from the use), so two uses with equal inputs
  share one subtree, and an edit elsewhere re-expands nothing (Merkle).
- **Exposed names**: an address step `(exposed <name>)` (a form resolver `repr` provides for the use kind) names a
  node of an instance by a name its def exposes, for refs from outside an instance (a ref may hold forms). A use's
  `set` addresses ids only, as every patch does: an exposed name is an id path from the instance's root the def
  declares, and the check refuses an override whose `at` starts outside one. So a def's unexposed body can change
  without breaking a use.

### D5 Integrity and edits

- **Removing a def in use** dangles its uses' `def` refs: refused as any dangling ref (`repr.patch.dangling`); the uses
  are its referrers in the ref index. **Renaming** it rewrites every use's ref in the same patch (refs follow moves).
- **An edit of an instance** is a holder's command that writes an override at its use (`set` ops), never an op on
  the derived tree.
- **Change classes**: an edit inside a def is classed at the def's address; the holder maps it to the instances it
  expanded (their uses are the def's referrers).

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `Language.definitions` | absent (no definitions) | a language opts in, naming its kinds | fixed kinds `def`/`use` in core: a language's words in the tree |
| `expand`'s `maxDepth` | 32 | nested templates are shallow | `MaxDepth` (512) |
| Refs into an instance | through exposed names only | a def's body can change | any relative path (brittle) |

## Rejected alternatives

- **Definitions as a language's own pass**: every language would write expansion, overrides and cycle checks again,
  and their refs would not follow moves through `repr`'s index.
- **Expansion stored in the tree**: the spec would hold derived data (§derived-data-outside) and an edit to a def
  would be many edits.
- **Overrides as a record of paths**: a stored patch already has addresses that follow renames, an inverse and a
  merge; a record of paths would need all three again.
- **A strength order among overrides**: one rule (outer over inner, use over def) answers every case one writer a
  value can produce.

## Consequences

**Fits**: the schema's slot and ref types, the ref index's referrers, stored patches walked by their own rule, the
resolver table (`exposed`), the spec's reserved "Definitions wait" and "Relative addresses are not read".

**Changes a public API**: `Language.definitions`, the `def` param type and `(arg …)` (`repr/schema`); relative
address atoms and the grammar (`repr/tree`); `expand` (a `repr/def` entry, importing `tree`, `schema` and `patch`);
`repr.def.*` and `repr.schema.def.*` codes. Additive for every composer that names no definitions.

**Order**: last: needs [atoms](atoms.md) (address atoms, relative ones), stored patches as overrides, and is the
largest design; its own slice (slice-2), planned at slice-1's close.

**Risks**:

- *Identity*: a use's hash does not move when its def changes (it holds an address): a holder keying on the use's
  hash alone recomputes nothing. Expansion's cache key includes the def's hash; a holder keys on the derived subtree's
  hash, which does move. Stated in the spec, tested.
- *Refs through instances*: relative refs inside a body resolve per instance; a ref from outside to an exposed node
  passes through a form step, which today's link integrity does not judge (it reads id runs). Settled in slice-2.
- *Performance*: expansion of 10^3 uses of one def with equal arguments shares one subtree (measured: nodes made
  equal to one instance's); re-expansion after an edit outside every def makes nothing.

## Tensions

- **Exposure against convenience**: requiring exposed names makes a quick override of an inner value impossible
  without editing the def. Carried: a language may expose a whole body (`exposes: ['.']`).
- **A def's edit reaching every use**: a person editing a def may not see its uses. Settled for the tree: the uses are
  its referrers; showing them is a holder's.

## Self-check

- **The claim**: one reuse mechanism in the tree serves every language, keeps patches on what was written, and costs
  a holder only what an edit changes.
- **Negated**: if reuse were expansion stored in the tree, edits to a definition would be edits to every copy, and two
  copies could disagree.
- **What the negated world explains**: why expansion is derived and cached by hashes, and why overrides are stored
  patches. Provisional parts named above; built in slice-2.

## In the specs

| Decision | Where |
|---|---|
| Definitions and uses, their kinds named by the language; parameters and `(arg …)` | repr › Schema |
| Relative addresses: grammar, resolution, moves | repr › Addresses |
| Expansion: the override rule, bounds, sharing, exposed names | design-only: built in slice-2, whose lane writes its spec section |
| Integrity: removing and renaming a def; edits of an instance as overrides | repr › Patches |
