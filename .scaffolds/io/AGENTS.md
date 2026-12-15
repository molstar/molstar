# .scaffolds/io: the development scaffold of @molstar/io (packages/io)

`@molstar/io` (`packages/io`) parses and writes file formats as plain data: a parsed file, never a model. This folder
is its agent context while it is improved. It is **partial**: it covers the areas its works touch (the CCP4/MRC map
reader, the CryoET Data Portal NDJSON reader), and an area joins when a work here builds in it
([status.md](status.md) says what is not covered).

**It is kept, and never cited by code.** What the code follows is in `packages/io/_spec/` (each design's
`## In the specs` table says where). So:

- nothing outside `.scaffolds/` links into it except the root `AGENTS.md`'s table;
- code, comments, tests and specs never cite it (no `.scaffolds/io/` path, no `§` id of the principles in code);
- **invariant from its hosts**: each change stands as a general improvement of the package, with its own tests, named
  for what it does; no host's name, data set, branch or work folder enters the code, the tests, the specs, the designs
  or this scaffold (a format's own name, and its publisher's, is the format's);
- **plain data**: a reader gives what the file says; what it means (a model, a volume, a list of particles) is
  `@molstar/model`'s.

The rest of the repository follows the root `AGENTS.md` and `.v6/`; both apply here too, and where they speak about the
same thing (package rules, tests, headers, changelog) the root wins.

## Where things are

| Path | What |
|---|---|
| [status.md](status.md) | **start here**: what is covered, what is open, what is next |
| [principles/README.md](principles/README.md) | the manifest: which modules apply, the folder map, the adaptations |
| `../principles/` | the principles package, shared by every scaffold ([its README](../principles/README.md)) |
| [sources/](sources/README.md) | what the work is drawn from: the formats, the code read, the needs with their evidence |
| [design/](design/README.md) | the areas as they stand, one file per area; if it is here it is agreed |
| [records/](records/README.md) | one permanent record per execution session |
| `execution/<work-id>/` | plan, checklist, state, findings, briefs and drafts of work in flight; committed and kept, never cited from outside |
| `_skills/io/` | the instance skill |
| `_checks/` | this scaffold's parts of the method's checks |

## How work happens here

0. Read [status.md](status.md), then the [instance skill](_skills/io/SKILL.md).
1. Read the `principles` skill ([../principles/_skills/principles/SKILL.md](../principles/_skills/principles/SKILL.md)),
   then the router ([../principles/_skills/principles-router/SKILL.md](../principles/_skills/principles-router/SKILL.md))
   with the manifest for the modules of the area you touch.
2. Design first: a draft in `execution/<work-id>/drafts/`, agreed into `design/<topic>.md` from the method's
   [template](../_method/design.md); then the work folder's files from the [method](../_method/README.md).
3. Code, spec and design disagree: write a drift note, don't bend either side. Changes to `principles/`, `sources/` or
   an agreed design, and every change to the package's public API, are the author's call: bring the evidence and a
   recommendation, as a Gate 0 question.
4. Every change keeps the package's composers working (model, the plugin, the servers, the command-line packages): a merge and a gate run the
   whole workspace's quick lane (`pnpm test:unit`); a lane's edit loop runs its folders. A change to a type composers
   read finds them by a search and names what changes there.
5. Before calling work done, run the checks yourself, the repository's and these; a report is not proof.

Everything in `.scaffolds/io/` is agent context: never auto-formatted, and machine-invariant (no local paths).

## Checks

They read the git index: stage into a temporary index, never the working one:

```sh
export GIT_INDEX_FILE="$(mktemp -d)/index" && git read-tree HEAD && git add .scaffolds/io packages/io
# … the checks below …
unset GIT_INDEX_FILE
```

```sh
node .scaffolds/principles/_checks/principles-ids.ts --package .scaffolds/principles --instance .scaffolds/io --allow '^(?!\.scaffolds/(principles|_method|io)/)'
node .scaffolds/principles/_checks/paths-check.ts --allow '^(?!\.scaffolds/io/)'
node .scaffolds/principles/_checks/merge-gate.ts --package .scaffolds/principles --instance .scaffolds/io
node .scaffolds/_method/_checks/closed-work.ts --instance .scaffolds/io
node .scaffolds/_method/_checks/designs-in-specs.ts --instance .scaffolds/io
node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/io
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/io
node .scaffolds/_method/_checks/links.ts
```

Each method check reads its part from `_checks/` here. The package draws nothing, so `defaults-designed` does not run.
One more, by hand until it is a check: no host of the package is named anywhere in the scaffold or the code it governs.
