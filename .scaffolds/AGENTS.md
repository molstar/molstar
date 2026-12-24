# .scaffolds: development scaffolds

A **development scaffold** is the agent context a piece of the repository is built in: the principles it follows,
the sources it is drawn from, its agreed designs, its work folders and its records. It stands beside the code while
the code is built and is kept after, as the reasons and the history behind it. What the code follows (its rules, its
decisions, what its formats mean) moves into the packages' `_spec/`; the scaffold keeps the why and the how.

The rest of the repository follows the root `AGENTS.md`; it applies inside a scaffold too, and where both
speak about the same thing (package rules, tests, headers, the changelog) the root wins.

## Layout

| Path | What |
|---|---|
| [principles/](principles/README.md) | the principles package, shared by every scaffold: rule modules, patterns, skills, the three package checks; copied from its upstream, edited only as its manifest's provenance says |
| [_method/](_method/README.md) | the method: how work is run, templates for a work folder's files, a design and a research page, and the checks every scaffold runs on itself (`--instance .scaffolds/<name>`) |
| [workspace/](workspace/AGENTS.md) | the v6 workspace as a whole (`scripts/`, the builds, the test lanes, `smoke/`, releases), partial: the v6-wide plans and designs, the work checklist, the build work |
| [core/](core/AGENTS.md) | `@molstar/core`'s scaffold (`packages/core`), first its `repr` tree core: its manifest, sources, designs, records and work folders |
| [graphics/](graphics/AGENTS.md) | `@molstar/graphics`' scaffold (`packages/graphics`), partial: the areas its works touch (the particle page store, the sphere raster, marking, text, the trackball, interaction picks); its manifest, sources, designs and work folders, and the graphics v6 plans (`plans/gl/`: the backend split and WebGPU) |
| [io/](io/AGENTS.md) | `@molstar/io`'s scaffold (`packages/io`), partial: the CCP4/MRC and CryoET Data Portal NDJSON readers so far; its manifest, sources, designs and work folders |
| [model/](model/AGENTS.md) | `@molstar/model`'s scaffold (`packages/model`), partial: the particle slot lists so far, and the model's v6 plans (particles, mesoscale, bond providers); its manifest, sources, designs, records and work folders |
| [engine/](engine/AGENTS.md) | `@molstar/engine`'s scaffold (`packages/engine`, with `packages/ui/v5`), partial: the v6 plans and designs of plugin composition and Response Data |
| [seq/](seq/AGENTS.md) | Seq\*'s scaffold (`packages/seq`): its manifest and own modules, sources, designs, records, work folders and its own check |
| [struct/](struct/AGENTS.md) | Struct\*'s scaffold (`packages/struct`, `apps/struct-viewer`): its manifest, sources, designs, records and work folders |
| [ui/](ui/AGENTS.md) | `@molstar/ui`'s scaffold (`packages/ui/core`): its manifest, sources, designs, records and work folders |

One folder per scaffold, `.scaffolds/<name>/`, laid out as the method's README says: `AGENTS.md`, `status.md`,
`principles/README.md` (the manifest), `_skills/<name>/`, `sources/`, `design/`, `records/`, `execution/`, `_checks/`;
`research/` where a question had its page (what is known, before anything is decided); and `plans/` where the scaffold has v6 plans and designs written before the method: kept as written, each with its own
status, indexed by `plans/README.md`; work that resumes one opens a work folder and carries the open items over.

## A scaffold's life

- **Started** from `_method/` ([its README](_method/README.md), "A scaffold's life"): the instance folder, its manifest
  from the package's template, its checks' instance files, a pointer in the root `AGENTS.md`'s table and in the
  governed package's `AGENTS.md`.
- **Run** as slices by the method's [loop](_method/loop.md): a change's size decides its process; core designs agreed
  first, then a work folder from the method's templates: `plan.md` (what and why, written once), `checklist.md` (one line
  an item, ticked in its merge's commit), `state.md` (the current state only), `findings.md` (what was found and asked),
  a brief for each lane, none for a small fix.
- **Closed** by the loop's Finalize: reconcile, the fold-back with the author's decision, the record, the next plan.
  A work folder stays where it is after its close; only the record goes to `records/`.
- **Kept** when the governed packages stand on their own (the author, 2026-11-23: "originally i planned to remove it,
  but i think we should reconcile it instead and put it in some common place, where next similar "scaffolds" will
  live").

## Rules

- **Kept and editable.** A closed scaffold is not deleted and not frozen: its files may still be edited, the designs
  especially (the author, 2026-11-23: "i think we can still edit if needed (and prolly will, especialyl some of the
  designs)"). A closed work folder and a record are the exception: never edited after their close.
- **Never cited by code.** Code, comments, tests and specs never cite a scaffold: no `.scaffolds/` path, no design or
  source file name, no principle `§` id; a decision is cited by the `_spec` section that holds it. The method's
  `no-design-citations` check fails all three in the code it governs; specs and comments elsewhere are held to it by
  review. Outside `.scaffolds/`, only the root `AGENTS.md`'s table and the governed package's
  `AGENTS.md` point at a scaffold. Another scaffold's designs may cite one.
- **A module moves into the package when a second scaffold needs it.** A scaffold's own principles module (Seq\*'s
  `agent-interface`) stays in its instance until then (`queries` moved on 2026-11-25; before that the author, 2026-11-23: "keep inside
  for now, once we have more scaffolds we generalize"). Likewise a scaffold's own check moves into `_method/_checks/`
  when a second scaffold needs it, and the rules an instance's fold-backs add stand in its manifest until the package
  takes them.
- **Rule ids are checked per scaffold.** `principles-ids` runs once per instance: the package's ids and that
  instance's own, never another instance's. An instance's rule moves upstream when a second scaffold needs it, as a
  module does (the author, 2026-11-23, the sixth slice's fold-back: "with questions go as recommended").
- **An instance keeps only what is its own.** Its manifest holds its own rules and how it applies a package rule (a
  number, a path, a tightening), within the rule budget; the evidence is in its records. Updates re-sync the package
  from upstream, never fork it; a rule dropped at a re-sync names the package clause that covers it
  ([_method/README.md](_method/README.md), "An instance and its package").
- **The method learns from every close, and is collected.** A fold-back's loop changes go into the next loop and into
  `_method/`, in words with no scaffold in them, each into its rule's home, rewriting it, never appended beside it.
  A second rule found duplicated or contradicted, or three fold-backs merged, makes that close collect the method
  ([_method/README.md](_method/README.md), "The method is collected"). Why: fold-backs add, and nothing else removes.
- **Agent context**: never auto-formatted (`.prettierignore`, `biome.json`), machine-invariant (no local paths).
- **`.v6/` is folded in** (2026-12-19): its plans and designs into the scaffolds' `plans/` (the v6-wide ones into
  `workspace/`), the changelog and the migration notes into the root `.changelogs/`, the data the scripts read into
  `scripts/workspace/data/`. Why: one home for agent context, and nothing the code reads stays in it.

## Checks

One command for a change, where the scaffold has a `_checks/check.json`: `node .scaffolds/_method/_checks/check.ts
--instance .scaffolds/<name> <edit|merge|close>` ([_method/README.md](_method/README.md), Checks). What it runs of the
scaffold, each also by itself from the repository root, reading the git index (stage first): the package's three (`principles/_checks/`, with
`--package .scaffolds/principles --instance .scaffolds/<name>`), the method's (`_method/_checks/`, with `--instance
.scaffolds/<name>`), and the scaffold's own; a scaffold without a `check.json` lists the
commands in its `AGENTS.md`.
