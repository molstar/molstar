# .scaffolds/engine: the development scaffold of @molstar/engine (packages/engine)

This folder is the agent context of `@molstar/engine` (`packages/engine/core`), with `@molstar/plugin-ui-v5` and `@molstar/engine-headless` (`packages/plugin-v5/ui`, `packages/engine/headless`): the plugin runtime: `PluginContext`, its registries and composition, state transforms, builders and behaviors. It is **partial**: it covers the areas its works and its
v6 plans touch ([status.md](status.md) says what is not covered).

**It is kept, and never cited by code.** What the code follows is in `packages/engine/core/_spec/`. So:

- nothing outside `.scaffolds/` links into it except the root `AGENTS.md`'s table;
- code, comments, tests and specs never cite it (no `.scaffolds/engine/` path, no `§` id of the principles in code);
- each change stands as a general improvement, with its own tests, named for what it does.

The rest of the repository follows the root `AGENTS.md`; it applies here too, and wins where both speak about the same
thing (package rules, tests, headers, changelog).

## Where things are

| Path | What |
|---|---|
| [status.md](status.md) | **start here**: what is covered, what is open, what is next |
| [principles/README.md](principles/README.md) | the manifest: which modules apply, the folder map, the adaptations |
| `../principles/` | the principles package, shared by every scaffold ([its README](../principles/README.md)) |
| [plans/](plans/README.md) | the v6 plans and designs written before the method: kept as written, each with its status |
| [sources/](sources/README.md) | what the work is drawn from |
| [design/](design/README.md) | the areas as they stand, one file per area; if it is here it is agreed |
| [records/](records/README.md) | one permanent record per execution session |
| `execution/<work-id>/` | plan, checklist, state, findings, briefs and drafts of work in flight; committed and kept, never cited from outside |
| `_skills/engine/` | the instance skill |
| `_checks/` | this scaffold's parts of the method's checks |

## How work happens here

0. Read [status.md](status.md), then the [instance skill](_skills/engine/SKILL.md).
1. Read the `principles` skill ([../principles/_skills/principles/SKILL.md](../principles/_skills/principles/SKILL.md)),
   then the router ([../principles/_skills/principles-router/SKILL.md](../principles/_skills/principles-router/SKILL.md))
   with the manifest for the modules of the area you touch.
2. Design first: a draft in `execution/<work-id>/drafts/`, agreed into `design/<topic>.md` from the method's
   [template](../_method/design.md); then the work folder's files from the [method](../_method/README.md). A plan in
   `plans/` that work resumes moves its open items into a work folder; the plan itself stays as written.
3. Code, spec and design disagree: write a drift note, don't bend either side. Changes to `principles/`, `sources/` or
   an agreed design, and every change to a public API, are the author's call.
4. Before calling work done, run the checks yourself, the repository's and these; a report is not proof.

Everything in `.scaffolds/engine/` is agent context: never auto-formatted, and machine-invariant (no local paths).

## Checks

They read the git index: stage into a temporary index, never the working one:

```sh
export GIT_INDEX_FILE="$(mktemp -d)/index" && git read-tree HEAD && git add .scaffolds/engine
# … the checks below …
unset GIT_INDEX_FILE
```

```sh
node .scaffolds/principles/_checks/principles-ids.ts --package .scaffolds/principles --instance .scaffolds/engine --allow '^(?!\.scaffolds/(principles|_method|engine)/)|^\.scaffolds/engine/plans/'
node .scaffolds/principles/_checks/paths-check.ts --allow '^(?!\.scaffolds/engine/)'
node .scaffolds/principles/_checks/merge-gate.ts --package .scaffolds/principles --instance .scaffolds/engine
node .scaffolds/_method/_checks/closed-work.ts --instance .scaffolds/engine
node .scaffolds/_method/_checks/designs-in-specs.ts --instance .scaffolds/engine
node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/engine
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/engine
node .scaffolds/_method/_checks/links.ts
```
