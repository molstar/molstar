# .scaffolds/graphics: the development scaffold of @molstar/graphics (packages/graphics)

`@molstar/graphics` (`packages/graphics`) is Mol\*'s drawing layer: the canvas and its passes, the GL layer under them
(WebGL and WebGPU), geometries, renderables and the representations of models. This folder is its agent context while
it is improved. It is **partial**: it covers the areas its first works touch (the particle page store and its paged
target representation, the sphere-raster pass, marking, text, the trackball, the canvas's interaction picks), and an
area joins when a work here builds in it ([status.md](status.md) says what is not covered).

**It is kept, and never cited by code.** What the code follows is in `packages/graphics/_spec/` (each design's
`## In the specs` table says where). So:

- nothing outside `.scaffolds/` links into it except the root `AGENTS.md`'s table;
- code, comments, tests and specs never cite it (no `.scaffolds/graphics/` path, no `§` id of the principles in code);
- **invariant from its hosts**: each change stands as a general improvement of the package, with its own tests, named
  for what it does; no host's name, data set, branch or work folder enters the code, the tests, the specs, the designs
  or this scaffold. The test of every name: would a second host drawing other data read it right?
- **its own terms**: the designs say what the package is and does. Where a need was measured at a host, the
  [sources](sources/README.md) restate it in words, with its scale and its numbers, never by the host's name.

The rest of the repository follows the root `AGENTS.md`; it applies here too, and where both speak about the
same thing (package rules, tests, headers, changelog) the root wins.

## Where things are

| Path | What |
|---|---|
| [status.md](status.md) | **start here**: what is covered, what is open, what is next |
| [principles/README.md](principles/README.md) | the manifest: which modules apply, the folder map, the adaptations |
| `../principles/` | the principles package, shared by every scaffold ([its README](../principles/README.md)) |
| [sources/](sources/README.md) | what the work is drawn from: the code read, the precedents, the needs restated with their evidence |
| [design/](design/README.md) | the areas as they stand, one file per area; if it is here it is agreed |
| [records/](records/README.md) | one permanent record per execution session |
| `execution/<work-id>/` | plan, checklist, state, findings, briefs and drafts of work in flight; committed and kept, never cited from outside |
| `_skills/graphics/` | the instance skill |
| `_checks/` | this scaffold's parts of the method's checks |

## How work happens here

0. Read [status.md](status.md), then the [instance skill](_skills/graphics/SKILL.md).
1. Read the `principles` skill ([../principles/_skills/principles/SKILL.md](../principles/_skills/principles/SKILL.md)),
   then the router ([../principles/_skills/principles-router/SKILL.md](../principles/_skills/principles-router/SKILL.md))
   with the manifest for the modules of the area you touch.
2. Design first: a draft in `execution/<work-id>/drafts/`, agreed into `design/<topic>.md` from the method's
   [template](../_method/design.md); then the work folder's files from the [method](../_method/README.md).
3. Code, spec and design disagree: write a drift note, don't bend either side. Changes to `principles/`, `sources/` or
   an agreed design, and every change to the package's public API, are the author's call: bring the evidence and a
   recommendation, as a Gate 0 question.
4. Every change keeps the package's composers working: every package and app that depends on `@molstar/graphics`. A
   merge runs the quick lane of what its changes reach and their consumers, a gate as the manifest's "Gates run what
   their stage reached" says, the whole workspace's at the close; a lane's edit loop runs its folders.
5. What must be drawn to be shown is shown on WebGPU (Dawn, the `WebGPU tests (Dawn)` job) or the native GL backend
   (`pnpm test:native`), on both where its shader is written for both, in the fewest cases; everything else in the quick lane, a time as `itWithin`.
6. Before calling work done, run the checks yourself, the repository's and these; a report is not proof.

Everything in `.scaffolds/graphics/` is agent context: never auto-formatted, and machine-invariant (no local paths).

## Checks

They read the git index: stage into a temporary index, never the working one, so a scratch file never reaches a commit:

```sh
export GIT_INDEX_FILE="$(mktemp -d)/index" && git read-tree HEAD && git add .scaffolds/graphics packages/graphics
# … the checks below …
unset GIT_INDEX_FILE
```

```sh
node .scaffolds/principles/_checks/principles-ids.ts --package .scaffolds/principles --instance .scaffolds/graphics --allow '^(?!\.scaffolds/(principles|_method|graphics)/)|^\.scaffolds/graphics/plans/'
node .scaffolds/principles/_checks/paths-check.ts --allow '^(?!\.scaffolds/graphics/)'
node .scaffolds/principles/_checks/merge-gate.ts --package .scaffolds/principles --instance .scaffolds/graphics
node .scaffolds/_method/_checks/closed-work.ts --instance .scaffolds/graphics
node .scaffolds/_method/_checks/defaults-designed.ts --instance .scaffolds/graphics
node .scaffolds/_method/_checks/designs-in-specs.ts --instance .scaffolds/graphics
node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/graphics
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/graphics
node .scaffolds/_method/_checks/links.ts
```

Each method check reads its part from `_checks/` here: `closed-work.json`, `defaults-designed.json`,
`designs-in-specs.json` (the package's specs by key; the designs pending until their lanes write the spec sections),
`no-design-citations.json` (the package; no pointer file yet: `packages/graphics/AGENTS.md` does not exist),
`file-size.json` with `file-size-baseline.json` (the folders the works touch). One more, by hand until it is a check:
no host of the package is named anywhere in the scaffold or the code it governs.
