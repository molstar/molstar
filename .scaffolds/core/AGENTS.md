# .scaffolds/core: the development scaffold of @molstar/core (packages/core)

`@molstar/core` (`packages/core`) is Mol\*'s base layer: data structures, math, reactive states, the state tree and
`repr`, the codec-independent tree core that languages are described and written on (one node shape, values with
identity, languages as data, addresses, codecs, patches and merge). This folder is its agent context while it is
improved. Its first work is `repr` (`packages/core/src/repr`, its `_spec/README.md`); another area of core takes a
work folder here when it needs designs of its own.

**It is kept, and never cited by code.** What the code follows is in `packages/core`'s `_spec/` folders (each
design's `## In the specs` table says where). So:

- nothing outside `.scaffolds/` links into it except the root `AGENTS.md`'s table;
- code, comments, tests and specs never cite it (no `.scaffolds/core/` path, no `§` id of the principles in code);
- **invariant from the language layer**: `repr` holds the tree's general mechanisms (values, identity, addresses,
  spellings, patches, merge, definitions); a language on the tree composes them. No language's concepts, heads,
  words or defaults enter it, and no API that only one language can use. The test of every name and every part:
  could a third language with a different domain use it as is, and would its names still read right?
- **its own terms**: the designs say what `repr` is and does, justified on their own terms. A source that inspired an
  idea is described in words in [sources/](sources/README.md), never by a path, a link, a file or design name of
  another project, or a quote of its designs.

The rest of the repository follows the root `AGENTS.md` and `.v6/`; both apply here too, and where they speak about the
same thing (package rules, tests, headers, changelog) the root wins.

## Where things are

| Path | What |
|---|---|
| [status.md](status.md) | **start here**: what is built, what is open, what is next |
| [principles/README.md](principles/README.md) | the manifest: which modules apply, the folder map, the adaptations |
| `../principles/` | the principles package, shared by every scaffold ([its README](../principles/README.md)) |
| [sources/](sources/README.md) | what the work is drawn from: what we take, what we leave, why; the needs restated |
| [design/](design/README.md) | agreed designs, one file per topic; if it is here it is agreed |
| [records/](records/README.md) | one permanent record per execution session |
| `execution/<work-id>/` | plan, checklist, state, findings, briefs and drafts of work in flight; committed and kept, never cited from outside |
| `_skills/core/` | the instance skill |
| `_checks/` | this scaffold's parts of the method's checks |

## How work happens here

0. Read [status.md](status.md), then the [instance skill](_skills/core/SKILL.md).
1. Read the `principles` skill ([../principles/_skills/principles/SKILL.md](../principles/_skills/principles/SKILL.md)),
   then the router ([../principles/_skills/principles-router/SKILL.md](../principles/_skills/principles-router/SKILL.md))
   with the manifest for the modules of the area you touch.
2. Design first: a draft in `execution/<work-id>/drafts/`, agreed into `design/<topic>.md` from the method's
   [template](../_method/design.md); then the work folder's files from the [method](../_method/README.md).
3. Code, spec and design disagree: write a drift note, don't bend either side. Changes to `principles/`, `sources/` or
   an agreed design, and the shape of `repr`'s public API, are the authors' call: bring the evidence and a
   recommendation.
4. Every change keeps `repr`'s composers working: every package and app that depends on `@molstar/core`, which is
   the whole workspace. A merge and a gate run the whole workspace's quick lane (`pnpm test:unit`); a lane's edit loop
   runs `packages/core`. The dependents are never listed by hand: a hand-made list left an app out in slice-1.
5. Before calling work done, run the checks yourself, the repository's and these; a report is not proof.
6. Lanes and gates (slice-2's fold-back, B1, B3–B5): a lane's review reads the design sections the lane builds rule
   by rule, naming the test that shows each (a rule with none is a finding); a brief quotes the design's rule it
   builds, never restates it; the fixes a gate's read asks for are a lane of their own, reviewed as any lane; a gate
   is ticked before the next stage's first item (`closed-work` fails otherwise). Why: the gate reads found code gaps
   the lane reviews had passed, a brief's paraphrase misstated a bound, and a gate's own fixes brought must-fix.
7. Lanes and measurements (slice-3's fold-back, B2–B5): a lane that adds work per item (a column, a node, a value) in
   a codec or a walk measures a tree of many small items beside its large-item rows, against the parent, before its
   review; a rate goal names its runner (the heavy lane's) and its reference machine, and speed-ups are measured
   there; a fixture built from another suite takes its inputs by name and compares by text, and its update changes no
   record without an explicit flag; each brief's spec item names `README.md` › Tests (its tests, by lane) and ›
   Configuration (a default it adds or states), and the review checks both. Why: a per-column cost (+4 %) passed
   every large-column row; a reader met its goals bundled and missed one under the test runner; a tree added to a
   suite moved a fixture's records; the gate reads found Tests and Configuration incomplete for four features.
8. Spellings, oracles, load and copies (slice-4's fold-back, B1–B4): a draft that changes what a codec writes or reads
   for a node (an id, a kind, a key) tables every place a node can sit (the root, a child, a slot of the same and of
   another language, a list or record param, an untyped place, custom data, a data form's arg, a remark's data) with
   what it writes and reads there and the round trip, read at Gate 0, a test a row; a lane that makes a path faster
   with the same output keeps the earlier code in its tests as the oracle of a byte-for-byte property test until the
   next close; a gate's heavy run notes the load average beside each rate, reruns alone a row that failed above the
   machine's core count before it is a finding, and runs while no sibling work on the machine runs a heavy lane (a
   line in the shared notes while one runs); a lane that exports a helper searches every package for private copies,
   moves those in its own paths and files the others with their owners. Why: P4's two bugs were places the draft never
   listed; PRINT was agreed as built on its predecessor as the oracle; two heavy rows failed under three sibling
   slices' load and passed alone; `isUnder` left copies in tests and in another package.

Everything in `.scaffolds/core/` is agent context: never auto-formatted, and machine-invariant (no local paths).

## Checks

They read the git index: stage into a temporary index, never the working one (slice-3's fold-back, B1), so a scratch
file a reader or a lane left in the tree never reaches a commit:

```sh
export GIT_INDEX_FILE="$(mktemp -d)/index" && git read-tree HEAD && git add .scaffolds/core packages/core
# … the checks below …
unset GIT_INDEX_FILE
```

No reader writes inside the repository while they run; a reader's scratch files go outside it.

```sh
node .scaffolds/principles/_checks/principles-ids.ts --package .scaffolds/principles --instance .scaffolds/core --allow '^(?!\.scaffolds/(principles|_method|core)/)'
node .scaffolds/principles/_checks/paths-check.ts --allow '^(?!\.scaffolds/core/|packages/core/src/repr/)'
node .scaffolds/principles/_checks/merge-gate.ts --package .scaffolds/principles --instance .scaffolds/core
node .scaffolds/_method/_checks/closed-work.ts --instance .scaffolds/core
node .scaffolds/_method/_checks/defaults-designed.ts --instance .scaffolds/core
node .scaffolds/_method/_checks/designs-in-specs.ts --instance .scaffolds/core
node .scaffolds/_method/_checks/no-design-citations.ts --instance .scaffolds/core
node .scaffolds/_method/_checks/file-size.ts --instance .scaffolds/core
node .scaffolds/_method/_checks/links.ts
```

Each method check reads its part from `_checks/` here: `closed-work.json`, `defaults-designed.json`,
`designs-in-specs.json` (the package's specs by key), `no-design-citations.json` (the package; no pointer file yet),
`file-size.json` with `file-size-baseline.json`. One more, by hand until it is a check: the scaffold and the package
name no other project whose designs are read as input (the sources table describes them in words).
