# The method

How a development scaffold's work is run, written once without any one scaffold in it: templates for the files of a
work folder and a design, and the checks every scaffold runs on itself. It is learned from the scaffolds' closes: their
fold-backs hold the evidence, a rule here keeps a one-line why. A scaffold adapts a template where its work differs, and
says so in its loop.

**Last collected**: 2026-12-22, `loop.md` at 1500 words (3365 before); since then 1 fold-back merged,
0 defects found ([The method is collected](#the-method-is-collected)).

The rules behind it are the principles package's ([`_core`](../principles/_core/README.md), the work-folder files in
[workflow-files](../principles/_core/patterns/workflow-files.md), drift in
[drift-triage](../principles/_core/patterns/drift-triage.md)); what a scaffold is and its rules are in
[../AGENTS.md](../AGENTS.md). Whom the principles call the author is the maintainer here.

## Templates

| File | For | Used as |
|---|---|---|
| [loop.md](loop.md) | how a work runs: size decides the process, design, research, checks, measuring, reviews, findings and when to stop, seeing it, gates, records, merging another line, finalize | linked, not copied: `execution/<work-id>/loop.md` gives the work's values |
| [plan.md](plan.md) | what and why, written once: the designs and their lanes, stages, research, budgets | `execution/<work-id>/plan.md` |
| [checklist.md](checklist.md) | one line an item, ticked in the commit that merges it | `execution/<work-id>/checklist.md` |
| [state.md](state.md) | the current state only, rewritten in place, about a screen | `execution/<work-id>/state.md` |
| [findings.md](findings.md) | a row a merged lane and gate; the open items, the maintainer's words first among them; the questions for the next gate | `execution/<work-id>/findings.md` |
| [thread.md](thread.md) | work the maintainer drives step by step in one session: the question, the tries with their verdicts, the decisions, the measures, the close | `execution/<work-id>/threads/<id>.md` |
| [brief.md](brief.md) | a normal or core lane's instructions, at most a page | `execution/<work-id>/briefs/<lane>.md` |
| [foldback.md](foldback.md) | what the work taught, each proposal with the rule it changes and its cost | `execution/<work-id>/foldback.md` |
| [record.md](record.md) | the permanent record: asked, decided, delivered, what it cost, learned, left open | `records/<work-id>/<date>-<name>.md` |
| [design.md](design.md) | an agreed design | `design/<topic>.md` |
| [research.md](research.md) | what others do and what the field asks, for a person to read; it decides nothing | `research/<topic>.md`, its pictures in `research/diagrams/` |
| [status.md](status.md) | optional: one page that routes a new session | `status.md` |

A template's comments say what goes in each section; delete them as the section is filled.

**A rule has one home**, and the others cite it: how work is run in `loop.md`, what one lane does in `brief.md`, budgets
in `plan.md`'s Measurements, and what the principles state in the principles, cited by id. Why: a rule stated twice is
changed once, and the two then disagree.

**`findings.md` is the one list** of what was found and asked: it takes the place of the separate files for small fixes,
gaps, followups and drift notes. A disagreement that needs a page of evidence may still be a file in `drift/` (the
package's pattern); `merge-gate` fails while one is open.

**A work begun before a change of the method** keeps the loop it copied; it takes the new one when the maintainer says.

## Checks

**One command runs them all**, with the change's tests, types, lint and format:
`node .scaffolds/_method/_checks/check.ts --instance .scaffolds/<name> <edit|merge|close>`. It needs the instance's
`check.json` (its packages, the branch it is cut from); a scaffold without one yet runs the checks below by hand.

In [`_checks/`](_checks/), each run from the repository root with the instance it checks:
`node .scaffolds/_method/_checks/<check>.ts --instance .scaffolds/<name> [flags]`. A check's scaffold-specific part (a
spec map, a baseline, a scope) is a JSON file in the instance's `_checks/`, named in the check's header; a check
whose file is missing says so, or runs with its defaults where it has them. Checks only one scaffold needs stay in
that scaffold's `_checks/`.

| Check | Rejects | Instance file |
|---|---|---|
| [check.ts](_checks/check.ts) | the change itself: `edit` (the nearest quick tests of the touched packages, the types; the scaffold's checks when `.scaffolds/` changed), `merge` (quick and medium tests, the consumers' quick ones, types, lint, format, the workspace, the scaffold), `close` (merge, then the slow lane alone); a line a check, a limit on each, the machine's lock held (`--lock <dir>`, `CHECK_LOCK`), `--only <check,check>` for some of them (`--self-check`) | `check.json` (packages, consumers, base, the scaffold's own checks) |
| [closed-work.ts](_checks/closed-work.ts) | a closed work folder without `foldback.md` and the maintainer's decision line, or with an unticked `checklist.md` line; an item ticked after an open gate; notes an open folder's `state.md` past 600 words (`--self-check`) | `closed-work.json` (closed folders whose problems only an edit could cure: counted, not failed) |
| [defaults-designed.ts](_checks/defaults-designed.ts) | a design whose Consequences name something drawn, with no `## Defaults` | `defaults-designed.json` (the words of a drawn thing; exempt designs, only shrinks) |
| [designs-in-specs.ts](_checks/designs-in-specs.ts) | a design with a decision and no `## In the specs` row resolving to a spec section or `design-only: <reason>` | `designs-in-specs.json` (the spec map; pending designs) |
| [recipes-run.ts](_checks/recipes-run.ts) | a recipe a spec marks (`<!-- recipe: <name> -->`, then its `ts` block) that no test reads (`expectRecipe` over that spec and name), a marker with no block, a name marked twice (`--self-check`) | `recipes-run.json` (the specs, the tests) |
| [no-design-citations.ts](_checks/no-design-citations.ts) | code naming a design or source file of the scaffold, a `.scaffolds/` path or a principle `§<id>`; a name written as the path of a spec that is there passes | `no-design-citations.json` (the scaffold's packages, the pointer files) |
| [file-size.ts](_checks/file-size.ts) | a source file past §module-size's bound, or past its baseline | `file-size.json` (the folders), `file-size-baseline.json` |
| [features-planned.ts](_checks/features-planned.ts) | a features row still planned when every lane of its design is merged in the plan; a brief's item its findings row leaves unanswered | none (`--plan`, the features table at `design/features.md`; or `--brief`/`--findings`: a brief's items against its findings row's Items or Notes cell) |
| [rule-budget.ts](_checks/rule-budget.ts) | a rule of the method (a list item or a paragraph, in a template's comments too) past §rule-budget's 180 words; `loop.md` past 1,500 (`--self-check`) | none (it reads the method only; run by a change to the method) |
| [links.ts](_checks/links.ts) | a relative link or a `node .scaffolds/…` command in `.scaffolds/` that does not resolve | none (closed work folders and records reported, not failed) |

**Closed history is not failed**: a record and a closed work folder are never edited, so `check.ts` has the package's id and
path checks skip them, `links.ts` counts what it finds there, and `closed-work.json` names the folders closed without what
the rule asks.

They read tracked files (the git index): stage first. They import [`_checks/lib.ts`](_checks/lib.ts), which wraps the
principles package's `lib.ts` (its arguments with `--instance` required, the instance's files); `links.ts` and
`rule-budget.ts` take no instance. `check.ts` reads git's changes, staged
or not, and runs the others; `check-lock.ts`, `check-children.ts`, `check-running.ts` and `check-related.ts` are its parts.

## A scaffold's life

1. **Start**: ask the maintainer the adopting questions ([adopting](../principles/_core/patterns/adopting.md), step 0)
   with the answers fixed by this layout: the package is `.scaffolds/principles/`, the instance `.scaffolds/<name>/`.
   Create the instance from the package's manifest template: `AGENTS.md` (what it builds, where things are, its
   Checks), `status.md`, `principles/README.md` (the manifest: provenance, folder map, modules, adaptations),
   `_skills/<name>/SKILL.md`, `sources/`, `design/`, `records/`, `execution/`, `_checks/` (`check.json`, the
   method's instance files, its own checks); `research/` when its first page is written. Add its pointer to the root `AGENTS.md`'s table and to the governed package's `AGENTS.md`;
   nothing else outside `.scaffolds/` names it. Plans and designs the area had before the method go in `plans/`, as
   written, indexed by `plans/README.md` with each one's status: not work folders (no checklist, no loop), so the
   checks of work and designs skip them; work that resumes one opens a work folder and carries its open items over.
2. **Design**: drafts in `execution/<work-id>/drafts/`, agreed by the maintainer into `design/<topic>.md` from
   [design.md](design.md), each with its mock when it adds something visible.
3. **Run**: a work folder per slice, from [plan.md](plan.md), [checklist.md](checklist.md), [loop.md](loop.md),
   [state.md](state.md) and [findings.md](findings.md); a brief for each normal or core lane; the loop runs until its
   checklist is ticked.
4. **Close**: the loop's Finalize: reconcile, `foldback.md` with the maintainer's decision, the gate, the record, the
   closing line of `state.md`, the next plan. The work folder stays, never moved or deleted unless the maintainer says so.
   What the fold-back merges into the method goes by the next section.
5. **Re-sync**: when the package changes upstream, see below.
6. **Keep**: when the governed packages stand on their own, the scaffold stays, closed and editable. What the code
   follows has moved into the packages' `_spec/`; the scaffold keeps the reasons, the history and the work, and is
   never cited by code, comments, tests or specs.

## The method is collected

The method is collected as memory is: fold-backs allocate, and nothing frees. Why: rules appended where they were found
come to have several homes, and then disagree.

- **A merged item goes into its rule's home, rewriting it**, never appended beside it: in words with no scaffold in
  them, with a one-line why, its evidence left in the fold-back. A lesson about one product stays in that product's
  specs. The close that merges it raises the count in the "Last collected" line above.
- **A rule keeps within §rule-budget**, checked by `rule-budget.ts` at the close that merges it: a fold-back that would
  push it past condenses it, splits it or moves its how out.
- **A defect is fixed where it is found**: a close that finds a rule with two homes, or two rules that disagree, settles
  it in that close and raises the line's count of defects.
- **The trigger**: a second such defect since the last collection, or three fold-backs merged since, whichever comes
  first; that close collects the method, as an item of its own fold-back that the maintainer decides. Why: defects are what
  a collection is for, and the count is the backstop, since a duplicate is easily missed by whoever adds it.
- **`loop.md` has a size**: 1,500 words, so a rule added replaces one. Why: at 3,365 a small fix cost what a feature did,
  and rules nobody could hold in mind were not followed.
- **Mark** what still earns its place: a rule some work leaned on (the fold-backs say which), or one a
  check enforces. **Sweep** what nothing reaches: evidence, a name, what the principles now say, and a rule
  that three closes in a row had no use for, unless the maintainer keeps it with a reason (a guard against something rare).
  **Compact** each rule into one home, the others citing it. **Settle** what disagrees, by one stated rule.
- **Nothing is lost silently**: the collection lists each rule dropped and what covers it, or why it goes; the date, `loop.md`'s
  words and both counts at 0 are then written above.

## An instance and its package

- **An instance keeps only what is its own.** Its manifest holds its own rules and how it applies a package rule (a
  number, a path, a tool, a tightening), one line each, within the package's rule budget; the evidence behind a line
  is in the records, not the manifest. Why: re-adapted after a re-sync, one instance's reading path fell from about
  34.3k to 26.5k tokens (its manifest from 32k to 9k characters), and the re-sync alone had added about 1k.
- **Updates re-sync from upstream, never fork.** The package folder is replaced by upstream's, edited only as the
  manifest's Provenance says; a change the package needs is proposed upstream, never made in the copy.
- **A rule dropped as "the package's" names what covers it.** Re-adapting an instance after a re-sync, each rule
  dropped because the package states it names the package's id and quotes the clause that covers it, in the
  re-adaptation's report. Where the package states it more weakly ("may", "optional", a default of none), the
  instance keeps one line that tightens it, naming the id. Why: three rules were weakened by being dropped as the
  package's when the package said less (a fold-back at every close, the standing novice pass, a mock's deletion).
