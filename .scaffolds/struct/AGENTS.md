# .scaffolds/struct: the development scaffold of Struct\* (packages/struct)

Struct\* is the structure module of Mol\* v6, `packages/struct/*` (`@molstar/struct-*`). Its first part is the viewer:
a headless plugin, `@molstar/struct-plugin` (the context, managers, commands, spec composition, MolViewSpec and
SeqViewSpec loading), its default UI, `@molstar/struct-viewer`, and the default composition, `apps/struct-viewer`. It is
built on `@molstar/core` (reactive models, the state tree, `repr`), `@molstar/ui`, Seq\* (`packages/seq`) and the
library parts of `@molstar/plugin`. This folder is its agent context while it is built: the principles it follows,
the sources, the agreed designs, the work folders and the records.

**It is kept, and never cited by code.** What the code follows is in the packages' `_spec/` (each design's
`## In the specs` table says where). So:

- nothing outside `.scaffolds/` links into it except the pointer in `packages/struct/AGENTS.md` (once the packages
  exist) and the root `AGENTS.md`'s table;
- code, comments, tests and specs never cite it (no `.scaffolds/struct/` path, no `§` id of the principles in code);
- `packages/struct` is written as if the viewers it replaces did not exist: they may be read while drafting, never
  named here, in the designs, or in the package's code and specs. Features are written as invariants
  ([sources/author](sources/author/README.md), Decisions).

The rest of the repository follows the root `AGENTS.md` and `.v6/`; both apply here too, and where they speak about the
same thing (package rules, tests, headers, changelog) the root wins.

## Where things are

| Path | What |
|---|---|
| [status.md](status.md) | **start here**: what is built, what is open, what is next |
| [principles/README.md](principles/README.md) | the manifest: which modules apply, the folder map, the adaptations |
| `../principles/` | the principles package, shared by every scaffold ([its README](../principles/README.md)) |
| [sources/](sources/README.md) | what Struct\* is drawn from |
| [design/](design/README.md) | agreed designs, one file per topic; if it is here it is agreed |
| [records/](records/README.md) | one permanent record per execution session |
| `execution/<work-id>/` | plan, checklist, state, findings and drafts of work in flight; committed and kept, never cited from outside |
| `_skills/struct/` | the instance skill |
| `_checks/` | this scaffold's parts of the method's checks |

## How work happens here

0. Read [status.md](status.md), then the [instance skill](_skills/struct/SKILL.md).
1. Read the `principles` skill ([../principles/_skills/principles/SKILL.md](../principles/_skills/principles/SKILL.md)),
   then the router ([../principles/_skills/principles-router/SKILL.md](../principles/_skills/principles-router/SKILL.md))
   with the manifest for the modules of the area you touch.
2. Design first: a draft in `execution/<work-id>/drafts/`, agreed into `design/<topic>.md` from the method's
   [template](../_method/design.md); then the work folder's files from the [method](../_method/README.md).
3. Code, spec and design disagree: write a drift note, don't bend either side. Changes to `principles/`, `sources/` or
   an agreed design are the author's call (David): bring the evidence and a recommendation.
4. Before calling work done, run the checks yourself, the repository's and these; a report is not proof.

Everything in `.scaffolds/struct/` is agent context: never auto-formatted, and machine-invariant (no local paths).

## Checks

They read the git index: stage first (`git add .scaffolds packages/struct`).

```sh
node .scaffolds/principles/_checks/principles-ids.ts --package .scaffolds/principles --instance .scaffolds/struct --allow '^(?!\.scaffolds/(principles|_method|struct)/)'
node .scaffolds/principles/_checks/paths-check.ts --allow '^(?!\.scaffolds/|packages/struct/)'
node .scaffolds/principles/_checks/merge-gate.ts --package .scaffolds/principles --instance .scaffolds/struct
node .scaffolds/_method/_checks/closed-work.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/defaults-designed.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/designs-in-specs.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/struct
node .scaffolds/_method/_checks/links.ts
```

Each method check reads its Struct\* part from `_checks/` here: `closed-work.json`, `defaults-designed.json`,
`designs-in-specs.json` (the packages' specs by key), `no-design-citations.json` (Struct\*'s packages, the one
pointer), `file-size.json` with `file-size-baseline.json`.
