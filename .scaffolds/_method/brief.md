# Lane <ID>: <what it does, in a few words>

<!-- The template for a lane's brief, `execution/<work-id>/briefs/<id>-<slug>.md` (§briefs-name-checks). With the rule
     sections and designs it names, it is the lane's whole context: a lane reads those, not the whole scaffold, so a
     loop section the lane needs (Seeing it, Measuring) is named in Read first. About a page. Keep the How lines that
     apply, filled in; delete the rest and the comments. -->

**Model**: <strong | fast> (<why, by scope, §model-per-task>). **Base**: `<integration branch>` at the orchestrator's
head (`git reset --hard <integration branch>` first, then `git log --oneline -1` shows `<head commit>` or later; stop
otherwise). Branch `<prefix>/<lane>`. <What runs beside it, or "Nothing beside you".>

**Why**: <the plan's stage, the design, the author's words with the date; for application-level work (a composition
on the public surface, a showcase), say so and name the library parts it uses and what the library had to gain>.

**Read first**: <the designs by file and section, their mock and precedent where the lane draws, the survey of what
already works, the `_spec` sections, the rule sections by id, the loop's Measuring and, where it draws, Seeing it>.

**Items**, a commit at each:

<!-- Numbered, each with what proves it landed: a test by name, an output, a section of a spec, a walkthrough for what a
     person sees. The orchestrator ticks them against that proof in the findings row (findings.md). What an item says:
     - its edge cases by name, so the lane's tests name them;
     - every new or changed test fails on the parent or with its fix reverted (a fix of an unreachable state says so
       instead); one that passes there is rewritten before the review;
     - a look item: its controls, and the shared pattern it fixes, never one view;
     - one that removes something: the design line it contradicts, or it asks. Why: a designed part read as a bug is the
       brief's error;
     - one that moves an app onto a shared part: "as it behaves now" (plan.md, Gate 0), the app's before (a mode, a size,
       a corner) recorded in a test before the switch;
     - one that changes a shared part's behaviour: every app that composes it, found by a search, and what changes there;
       an app's test of it drives the real part, never a stand-in with its attributes;
     - one whose action removes the focused element: where the focus goes, read from `activeElement` after a key press;
     - one that depends on real boxes: its browser-tier case (loop, Seeing it);
     - one that adds code on a budgeted path: its expected size, from a similar part's figure (plan.md, Measurements);
     - one that adds or changes a check the tests share: its canary, a planted case in the real composition the check
       must report. Why: a check that matches nothing is green. -->

1. **<item>**: <what, where>. Proof: <the test, the output, the section>.
2. ...

**How**:
- **host neutral**: <what the host owns that the lane never takes>;
- **two consumers**: a shared piece is tested with <its two consumers>, live in one test;
- **the narrowest token**: a look correction the author names for some elements gets a token for those elements; a
  shared token changes only with every use listed in the report and the author's word. Why: it restyles every use;
- **minimal code**: reuse <the base library's helpers> before writing new ones; files within §module-size;
- **its predecessor as the oracle**: <when the lane makes a path faster with the same output> the earlier code kept in
  the tests as the oracle of a byte-for-byte property test until the next close;
- **a helper made public**: <when the lane exports one> every package searched for private copies; those in the lane's
  paths moved onto it, the others named in the report for their owners;
- **its performance representative**: <one quick case; a bound under the heavy lane for a time; an allocation case when
  it adds to a frame's path>;
- **lazy parts awaited**: a test over a view with lazy parts awaits them before the gesture it checks. Why: a flake
  under fake timers is a late part or a real clock first;
- **the caller's calls**: <when the lane adds public API> the plan's case, written as the calls a caller makes from the
  entries alone; wherever a caller would copy steps from the tests, the lane adds a helper. The package's spec shows the
  case as a marked recipe that a test reads and runs verbatim (`_checks/recipes-run.ts`). Why: a newcomer copies the
  spec first, and a recipe nothing runs rots;
- **the mock**: <the design's mock, when the lane draws a new part>; the built view matches it gesture by gesture;
- **a rewrite keeps its identifiers**: <when the lane rewrites text across many files (citations, ids, links)> the
  identifiers the files cite (`EC-<n>`, rule ids, spec sections) compared between the base and your head, each one gone
  named with why. Why: an id lost in a rewrite passes every other check.

**Where**: a worktree on `<prefix>/<lane>`. Touches <files>; out of scope <files, parts>. Headers <the repository's
rule>. Hot files never staged: <the lockfile, manifests, references, lint blocks, configs, the work folder, the
changelog folder, the TODO>; the entries and dependencies you need are in your base already (an entry as a stub you
import as a caller does), and one you find missing is named in the report. <What stops the lane: a change past the
agreed surface of a base library.> Write only in your worktree and your own temporary space. Never touch the network.

**Checks**, each its own command, green as the loop's Measuring reads it (§green-is-exit-code):

<!-- The tests at the tiers the plan names, filtered to the touched folders and the change's consumers (the app's tests
     for what the app composes, the stories of every view that renders a changed part), never unfiltered; the type check;
     lint, format, the size check, the workspace's export check; the performance representative; the scaffold's
     checks. -->

- <the command>, <when it applies>.

The type check is rebuilt once with `--force` at the start (a worktree's incremental build is stale). The size check,
the workspace check and lint run before the review. Module-level state touched: the three runs of Measuring. Already red
at the base, as the orchestrator ran it: <the commands, or none>; don't fix it unless it is in scope.

**Commit as you go**: each item committed before the next, so a lane cut off mid-run leaves its work in git.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under <n> words): commits; each item with its proof; each check with its exit code and test count; every
allocation or size row that moved past its baseline, even at exit 0, with its cause; every composition site of a shared
part whose behaviour changed, and what changes there; for public API, the plan's case in calls from the entries alone;
assertions deleted, skipped or weakened, and every changed expectation with why; the hot-file changes you need; what you
left out, refused or fell back on; drift, gaps and followups (you don't write the work folder); the changelog text; what
to look at; for a rewrite, the identifiers gone.
