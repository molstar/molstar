# .scaffolds/ui: the development scaffold of @molstar/ui (packages/ui/core)

`@molstar/ui` (`packages/ui/core`) is Mol\*'s shared UI runtime and shell: a JSX DOM runtime on `@molstar/core`'s reactive
states, the shell that docks an app's views around its main area, the stage that lays chrome over a canvas, the command
layer and its menu, the status line, and the components an app composes (rows, trees, lists, forms, menus, legends,
toolbars, playback). Every app of the v6 line composes it: Struct\*'s viewer, Seq\*'s, and apps not yet written. This
folder is its agent context while it is improved: the principles it follows, the sources, the designs, the work
folders and the records.

**It is kept, and never cited by code.** What the code follows is in `packages/ui/core`'s `_spec/` folders (each design's
`## In the specs` table says where). So:

- nothing outside `.scaffolds/` links into it except the pointer in `packages/ui/core/AGENTS.md` and the root `AGENTS.md`'s
  table;
- code, comments, tests, stories and specs never cite it (no `.scaffolds/ui/` path, no `§` id of the principles in
  code);
- **invariant from the app layer**: `@molstar/ui` holds general mechanisms (shell layout, folding, placing views,
  toolbars, menus, selection grammar, keys, lists, legends, forms); an app composes them. No app's concepts, defaults,
  words or modes enter it, and no API that only one app can use. The test of every name and every part: could a third
  app with a different domain use it as is, and would its names still read right?
- **its own terms**: the designs say what `@molstar/ui` is and does, justified on their own terms. A source that
  inspired an idea is described in words in [sources/](sources/README.md), never by a path, a link, a file or design
  name of another project, or a quote of its designs.

The rest of the repository follows the root `AGENTS.md`; it applies here too, and where both speak about the
same thing (package rules, tests, headers, changelog) the root wins.

## Where things are

| Path | What |
|---|---|
| [status.md](status.md) | **start here**: what is built, what is open, what is next |
| [principles/README.md](principles/README.md) | the manifest: which modules apply, the folder map, the adaptations |
| `../principles/` | the principles package, shared by every scaffold ([its README](../principles/README.md)) |
| [sources/](sources/README.md) | what the work is drawn from: what we take, what we leave, why |
| [design/](design/README.md) | agreed designs, one file per topic; if it is here it is agreed |
| [records/](records/README.md) | one permanent record per execution session |
| `execution/<work-id>/` | plan, checklist, state, findings, briefs and drafts of work in flight; committed and kept, never cited from outside |
| `_skills/ui/` | the instance skill |
| `_checks/` | this scaffold's parts of the method's checks |

## How work happens here

0. Read [status.md](status.md), then the [instance skill](_skills/ui/SKILL.md).
1. Read the `principles` skill ([../principles/_skills/principles/SKILL.md](../principles/_skills/principles/SKILL.md)),
   then the router ([../principles/_skills/principles-router/SKILL.md](../principles/_skills/principles-router/SKILL.md))
   with the manifest for the modules of the area you touch.
2. Design first: a draft in `execution/<work-id>/drafts/`, agreed into `design/<topic>.md` from the method's
   [template](../_method/design.md); then the work folder's files from the [method](../_method/README.md).
3. Code, spec and design disagree: write a drift note, don't bend either side. Changes to `principles/`, `sources/` or
   an agreed design, and the shape of `@molstar/ui`'s API (new in v6, never released: changed freely, its composers
   moved with it), are the authors' call: bring the evidence and a
   recommendation.
4. Every change keeps Struct\*'s viewer, Seq\*'s viewer and their apps working: their tests, stories and builds stay
   green after each step.
5. Before calling work done, run the checks yourself, the repository's and these; a report is not proof.
6. A merge from the main line: its breaking entries read for what Struct\*'s and Seq\*'s viewers must now compose,
   their composition sites searched, and each app opened at its real content before the merge is recorded
   ([loop](../_method/loop.md), Merging another line).

Everything in `.scaffolds/ui/` is agent context: never auto-formatted, and machine-invariant (no local paths).

## Checks

One command, `check`:

```sh
node .scaffolds/_method/_checks/check.ts --instance .scaffolds/ui edit    # while editing: the nearest quick tests, the types
node .scaffolds/_method/_checks/check.ts --instance .scaffolds/ui merge   # on a merged tree: tests, consumers, types, lint, format, the scaffold
node .scaffolds/_method/_checks/check.ts --instance .scaffolds/ui close   # at a gate and the close: merge, then the slow lane
```

`--only scaffold` runs the scaffold's own checks alone, in seconds: the principles package's three, the method's and
any of this scaffold. What each rejects, the file it reads its part from here in `_checks/`, and how to run one by
itself are in the [method's README](../_method/README.md), Checks; what `check` tests is in `_checks/check.json`. The
scaffold's checks read the git index: stage first (`git add .scaffolds/ui packages/ui/core`).

A merge's result is read before any check runs on it (its exit, `git status` for unmerged paths); a test failing once
is reproduced by a seeded shuffle before its fix ([loop](../_method/loop.md), Checks). A lane runs its own folders'
tests (`--maxWorkers=2`); the full lanes run at a merge, one command at a time. A drawn lane's stories are looked at
before its merge, at 800 and 1440, light and dark, one story composing the part as an app would. A size bound is
raised only after its largest contributors (`pnpm -C packages/ui/core size`) are read.

One more, by hand until it is a check: the scaffold and the package name no other project whose findings are read as
input (the sources table describes them in words).
