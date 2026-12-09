# Record kinds: a node with params only, read as the record of its params where definitions read a record

## Intent

Definitions read three keys as records by their role: a def's `parameters` (a name to a param type as data), a use's
`with` (a name to an argument) and a body root's `exposes` (a name to a relative address). A language whose values are
all headed forms has no bare record: it writes those as a node of one kind with params only, `(fields :sigma 0.02kT
:kappa 20kT)`. Today `checkLanguage` asks for an untyped record in each key, and validation, the instance skeleton,
expansion and link integrity read a record; such a language must convert its forms on a derived copy and redo
validation and integrity through uses itself, which is the work definitions exist to share.

Once built, a language names a **record kind**, and a node of that kind held at one of the three keys is read as the
record of its params, by every pass that reads the key (R14).

## Precedents

- `repr`'s own `exposes`, read by its role on a body root, never declared by every kind: taken, a key's reading
  belongs to its role, not to the kind that holds it.
- Lisps' property lists and keyword arguments (`(:a 1 :b 2)` read as a map by the callee): taken, one spelling read
  as a record where a record is meant; not taken, every list read so: only the three keys.
- Nix's attribute sets as the only record: the record is the language's single map form; taken, one form names
  records; not taken, a second hash or an equality between spellings.

## Decision

### G1 The record kind

```ts
// @molstar/core/repr/schema
export interface DefinitionsSpec {
  // … as built
  /** A kind whose node, held at `parameters`, `with` or `exposes`, is read as the record of its params. */
  readonly recordKind?: string;
}
```

- **One reading.** At `parameters`, `with` and `exposes`, a node of `recordKind` (no id, no children, no args) is read
  as its `params`; a record as itself. Inside `parameters` the same holds at every record position of a parameter's
  type as data (the type itself, a list's `of`, a record's `fields`, a map's `of`, a table's `columns`, a union's
  members), so a language with no bare record declares a parameter of any type. Every pass reads these through the
  one reader: validation and the instance skeleton, normalization, expansion (arguments, the exposed table), the cache
  key, ref following and link integrity through uses, re-validation of uses, change validation, the placed-value
  counts. Why: a second reading in one pass is a place two passes disagree on a use.
- **Its params are typed by the role**, never by the kind: the record kind declares no params, and a node of it at
  one of these places has its params checked as the record there is (parameters as param types, arguments against the
  def's parameters, exposed names as relative addresses); the generic walk of params and slots skips it there (no
  `param.unknown`), and the definitions' scan for holes and uses reads its params. Elsewhere it is a node of its kind
  like any other. Why: the names are the def's, never the kind's.
- **`checkLanguage`**: `recordKind` names a kind of the language, with `ids` absent or `forbidden`, no `data`, no
  params, and no other role of definitions (`repr.schema.language.definitions` otherwise). `parameters` and `with` are
  declared `any` (both spellings), a `map` of `any` (records only), or a `node` slot of the language whose `kinds` is
  `[recordKind]` (the record kind only). `exposes` is read by its role on a body root, whatever its kind declares, and admits both spellings.
- **Malformed**: a node of another kind, a record-kind node with an id, children or args, a record-kind node at a key declared `map` of `any`, or a record at a key declared a node slot of the record kind, is the one issue the key's malformed record gives (`repr.schema.def.parameter`,
  the argument's, the exposed name's), at the same path; never a slot issue beside it, never a silent empty record.
- **Paths**: an issue or a ref site inside such a node is the record's path with the node's `params` step
  (`['params', 'with', 'params', 'x']`), as the untyped walk of a node in a param gives. An op's path stops at
  the key (a `set` of the whole key is a value change of it); a `remark` path reaches inside as into any node.
- **Counts**: the placed-value bounds count a record-kind node as the record it is read as (its params' values, not
  the node), at every place it is read as one (a parameter's type's record positions included), so the two spellings
  meet `maxNodes` alike.
- **Hash and identity**: the tree holds what was written: a record and a record-kind node with the same params are two
  values with two hashes, and no stored hash moves (a tree with no record kind holds none). An instance's cache key hashes
  the arguments' record as the reader gives it (the node's params; the node's remarks outside it), so uses writing
  either spelling share an instance; a def written in the two spellings keys apart (its key starts from the def's own
  revision).
- **Remarks** on the record-kind node are its own, kept as written; an instance drops `exposes` with its remarks, as
  it drops a record's.

## Rejected alternatives

- **The language converts on a derived copy**: validation and link integrity read the written tree, so the language
  would do both again for every use; a second implementation of definitions. Rejected.
- **Any id-less node with params only read as a record**: a node of a language's own kind (a value form) at `with`
  would become a record by accident. Rejected: one named kind.
- **A record kind for every record in `repr`** (a language-wide switch): records are read in many places (custom
  data, `any`, tables' rows); no case asks beyond definitions. Rejected for now; the reader is one function a later
  design could widen.
- **Equal hashes for a record and its record-kind node**: identity would depend on a language, which the hash never
  does. Rejected.

## Consequences

- The sites, each reading through the one reader: `schema/definitions.ts` (`definitionsMisfits`, `paramSpecOf` and
  its record positions, the reader beside `recordAt`), `schema/validate-defs.ts` (parameters, exposes, arguments, the
  argument bound), `schema/checker.ts` (the generic walk skipping these places; `exposes` on a body root),
  `schema/skeleton.ts` (the exposed names, the arguments), `schema/normalize.ts` (a record-kind node's params
  normalized, the node kept), `schema/validate-changes.ts`, `schema/placed.ts`, `def/expand.ts` (arguments, `countDef`, the argument count, the exposed table, `argsKey`: the cache reads the key it gives). Link integrity: a relative ref inside a record-kind node at one of these keys belongs
  to the node holding the key (its holder), as a ref in a record there does: `patch/refs.ts` (`holderOf`,
  `holderBelow`) and its callers in `patch/apply.ts`, `patch/ref-index.ts`, `patch/ref-pass.ts`, `patch/merge.ts`.
  `patch/def-refs.ts` reads key-level changes only.
- The spec's Expansion line on the cache key ("its arguments' revision") says the record as read.
- The definitions conformance cases (`patch/conformance-defs.ts`) gain a language with a record kind: a chain, an
  exposed child, a ref argument followed through a move and a rename, a def's parameter renamed, a parameter of a
  record type and of a list of records; expansion's property test runs both spellings and compares the derived trees
  by meaning, and validation's counts at the bound in both spellings.
- The quick representative of expansion runs once with a record kind; no Measurements row moves (the reader is one
  branch).

## Tensions

- **Two spellings of one record in one language**: settled, the language's schema declares which it writes (a node
  slot of the record kind admits only it; an untyped record key admits both); the hash tells them apart.

## Self-check

- Claim: every pass that reads `parameters`, `with` or `exposes` reads a record-kind node as its params, and the
  derived tree is the same for either spelling.
- Negated: one pass reading the node as a node (a ref in an argument not followed, an exposed name unseen by
  integrity). The negated world explains a use valid by validation and broken by a move; the conformance cases move and
  rename through each key in both spellings, and the expansion property compares the spellings.
- Built: the reader and every pass; carried: records elsewhere (Rejected alternatives).

## In the specs

| Decision | Where | Lane |
|---|---|---|
| G1 the record kind, named by the language, checked by `checkLanguage` | repr-schema › Schema › Definitions | RECORDS |
| G1 one reading at the three keys, typed by the role, malformed as a record | repr-schema › Schema › Definitions | RECORDS |
| G1 paths inside a record-kind node | repr-definitions › Definitions › The surface | RECORDS |
| G1 the cache key reads arguments by name | repr-definitions › Definitions › Expansion | RECORDS |
| G1 a record-kind node's refs its holder's, by the holder's role | repr › Addresses | RECORDS |
| G1 counts as the record read | repr-schema › Schema › Definitions | RECORDS |
