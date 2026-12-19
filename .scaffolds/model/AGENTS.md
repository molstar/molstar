# .scaffolds/model: the development scaffold of @molstar/model (packages/model)

`@molstar/model` (`packages/model`) is Mol\*'s molecular data without graphics: models, structures, selections,
volumes, particle lists, sequences and custom properties. This folder is its agent context while it is improved. It is
**partial**: it covers the areas its works touch, first the particle slot lists (`src/model/particles/`), and an area
joins when a work here builds in it ([status.md](status.md) says what is not covered).

**It is kept, and never cited by code.** What the code follows is in `packages/model/_spec/` (each design's
`## In the specs` table says where). So:

- nothing outside `.scaffolds/` links into it except the root `AGENTS.md`'s table;
- code, comments, tests and specs never cite it (no `.scaffolds/model/` path, no `§` id of the principles in code);
- **invariant from its hosts**: each change stands as a general improvement of the package, with its own tests, named
  for what it does; no host's name, data set, branch or work folder enters the code, the tests, the specs, the designs
  or this scaffold;
- **without graphics**: the package never depends on graphics or the plugin (its spec's first rule); a need a drawing
  consumer brings enters as what the data says (a change, an identity), never as what a renderer does with it.

The rest of the repository follows the root `AGENTS.md`; it applies here too, and where both speak about the
same thing (package rules, tests, headers, changelog) the root wins.

## Where things are

| Path | What |
|---|---|
| [status.md](status.md) | **start here**: what is covered, what is open, what is next |
| [principles/README.md](principles/README.md) | the manifest: which modules apply, the folder map, the adaptations |
| `../principles/` | the principles package, shared by every scaffold ([its README](../principles/README.md)) |
| [sources/](sources/README.md) | what the work is drawn from: the code read, the needs restated with their evidence |
| [design/](design/README.md) | the areas as they stand, one file per area; if it is here it is agreed |
| [records/](records/README.md) | one permanent record per execution session |
| `execution/<work-id>/` | plan, checklist, state, findings, briefs and drafts of work in flight; committed and kept, never cited from outside |
| `_skills/model/` | the instance skill |
| `_checks/` | this scaffold's parts of the method's checks |

## How work happens here

0. Read [status.md](status.md), then the [instance skill](_skills/model/SKILL.md).
1. Read the `principles` skill ([../principles/_skills/principles/SKILL.md](../principles/_skills/principles/SKILL.md)),
   then the router ([../principles/_skills/principles-router/SKILL.md](../principles/_skills/principles-router/SKILL.md))
   with the manifest for the modules of the area you touch.
2. Design first: a draft in `execution/<work-id>/drafts/`, agreed into `design/<topic>.md` from the method's
   [template](../_method/design.md); then the work folder's files from the [method](../_method/README.md).
3. Code, spec and design disagree: write a drift note, don't bend either side. Changes to `principles/`, `sources/` or
   an agreed design, and every change to the package's public API, are the author's call: bring the evidence and a
   recommendation, as a Gate 0 question.
4. Every change keeps the package's composers working (graphics, the plugin, the apps): a merge and a gate run the
   whole workspace's quick lane (`pnpm test:unit`); a lane's edit loop runs its folders. A change to a type composers
   read finds them by a search and names what changes there.
5. Before calling work done, run the checks yourself, the repository's and these; a report is not proof.

Everything in `.scaffolds/model/` is agent context: never auto-formatted, and machine-invariant (no local paths).

## Checks

They read the git index: stage into a temporary index, never the working one:

```sh
export GIT_INDEX_FILE="$(mktemp -d)/index" && git read-tree HEAD && git add .scaffolds/model packages/model
# … the checks below …
unset GIT_INDEX_FILE
```

```sh
node .scaffolds/principles/_checks/principles-ids.ts --package .scaffolds/principles --instance .scaffolds/model --allow '^(?!\.scaffolds/(principles|_method|model)/)|^\.scaffolds/model/plans/'
node .scaffolds/principles/_checks/paths-check.ts --allow '^(?!\.scaffolds/model/)'
node .scaffolds/principles/_checks/merge-gate.ts --package .scaffolds/principles --instance .scaffolds/model
node .scaffolds/_method/_checks/closed-work.ts --instance .scaffolds/model
node .scaffolds/_method/_checks/designs-in-specs.ts --instance .scaffolds/model
node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/model
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/model
node .scaffolds/_method/_checks/links.ts
```

Each method check reads its part from `_checks/` here. The model draws nothing, so `defaults-designed` does not run.
One more, by hand until it is a check: no host of the package is named anywhere in the scaffold or the code it governs.
