# Queries

`src/model/structure/query/` and `src/script/`: selecting parts of a structure.

## 1. The engine

- `StructureQuery = (ctx: QueryContext) => StructureSelection`; `StructureQuery.run(q, structure)` makes the context.
- `QueryContext` (`context.ts`): the input structure, the current `element` Location, the current structure and
  selection, bond info for bond tests, and an optional timeout (`timeoutMs`, 0 for none). The stacks are pushed and
  popped by the queries that set them.
- `StructureSelection` (`selection.ts`): `Singletons` (every element its own selection, one structure holds them all) or
  `Sequence` (a list of structures). `toLociWithSourceUnits` and `unionStructure` turn one into a loci or a structure;
  `LinearBuilder` and `UniqueBuilder` collect results (all-singleton results collapse to `Singletons`).
- Atom-set `countQuery` evaluates its query inside the current structure, or the input when there is no current atom
  set. It restores the input structure even when the query throws.
- Queries (`Queries` in `query.ts`):
  - generators: `all`, `none`, `atoms` (atom, residue, chain, entity tests, optional grouping), `rings`,
    `querySelection`, `bondedAtomicPairs`, `elementSchema`;
  - filters: `pick`, `first`, `withSameAtomProperties`, `areIntersectedBy`, `within`, `isConnectedTo`;
  - `within` measures from atom center to atom center, both ends of the range included; radii count only when an
    `elementRadius` is given (from surface to surface). Nothing is within a distance of an empty target. Why: "within 5
    Å" means the distance people measure, and the lookup's padding by radius took in atoms farther away;
  - modifiers: `wholeResidues`, `includeSurroundings`, `includeConnected`, `surroundingLigands`, `intersectBy`,
    `exceptBy`, `union`, `expandProperty`, `querySelection`;
  - combinators: `merge`, `intersect`; plus `internal` (polymer, water, het, spheres, bundles) and predicates.
- **In parts**: a query over many atoms is written as a generator (`StructureQuery.ofParts`) that stops where the page
  is due its turn (`ctx.turns?.isDue`, `ctx.isDue(steps)` where nothing counts its steps). Called, it runs through; one
  that asks another goes by `yield* StructureQuery.parts(query, ctx)`, so the turn passes up. A plugin runs them by
  `plugin.queryWork.run` in a transform (the value at once where no turn fell due, else a task) or `runIn` in a task.
  Only such a run is given `turns`. Why generators: one body serves both, with the same order and the same answer. The
  bounds and why: plugin `_spec/security.md`, Bounds.

## 2. MolScript and languages

- Expressions are `@molstar/struct-query-language`'s MolScript. `script/runtime/query/base.ts` compiles one to a
  `QueryFn`: literals and all-constant applications of constant symbols are evaluated at compile time; an unknown head
  throws.
- Symbol implementations register in `QueryRuntimeTable` as an import side effect of `table.ts`
  (`runtime/query/compiler.ts` imports it); registrations are counted, so the shared `DefaultQueryRuntimeTable` stays
  valid across plugins. Code that imports `compile` from `base` relies on someone having imported the table.
- `Script` (`script/script.ts`): `{ expression, language }` for `mol-script`, `pymol`, `vmd`, `jmol` (transpiled by
  `@molstar/struct-query-language`); `toQuery`, `toLoci`, `getStructureSelection`. `script/util/id-list.ts` compiles id
  lists (auth, label, atom id, element symbol).
