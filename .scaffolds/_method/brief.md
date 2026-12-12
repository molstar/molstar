# Lane <ID>: <what it does, in a few words>

<!-- The template for a lane's brief, `execution/<work-id>/briefs/<id>-<slug>.md` (§briefs-name-checks). With the rule
     sections and designs it names, it is the lane's whole context: a lane reads those, not the whole scaffold. Short:
     a page. Delete the comments once filled. -->

**Model**: <strong | fast> (<why, by scope: a closed item list and named outputs run fast; a design's core runs
strong>). **Base**: `<integration branch>` at the orchestrator's head (`git reset --hard <integration branch>` first, then
`git log --oneline -1` shows `<head commit>` or later; stop otherwise).
Branch `<prefix>/<lane>`. <What runs beside it, or "Nothing beside you".>

**Why**: <the plan's stage, the design, the author's words with the date; for application-level work (a composition
on the public surface, a showcase), say so and name the library parts it uses and what the library had to gain>.

**Read first**: <the designs by file and section, their mock and precedent where the lane draws, the `_spec` sections,
the rule sections by id>.

**Items**, a commit at each:

<!-- Numbered, each with what proves it landed: a test by name, an output, a section of a spec. The orchestrator ticks
     them against that proof at the merge, in the findings row's Items cell (`1 ✓ <proof>; 2 ✗ not landed: <where>`,
     checked by `_checks/features-planned.ts --brief`); an item with no proof is not landed. Name the edge cases each
     covers, so the lane's tests name them. Every new or changed test is shown failing on the parent (or with its fix
     reverted), recorded in the Items cell; one that passes there is rewritten before the review. A look item names
     the shared pattern it fixes, never one view. An item that removes something cites the design line it
     contradicts, or asks: a designed part read as a bug is the brief's error. An item that moves an app onto a shared
     part says "as it behaves now" for every mode the part offers, and the lane records the app's before (a mode, a
     size, a corner) in a test before it switches; a different mode is the author's word, never the plan's pick
     (slice-2: a band planned `over` had pushed the canvas, and the camera framed under it). An item whose action
     removes the focused element names where the focus goes, and its test reads `activeElement` after a keyboard press
     (slice-3: six parts dropped it to the page). An item that adds a design API an app could take names the app that
     takes it in this work and its test, or says "none this work" (slice-3: a selection's menu built and never wired
     in the app). An item that changes a shared part's behaviour lists every app that composes it (a search, not a
     memory) and what changes there; an app's test of a shared behaviour drives the real part, never a stand-in
     element with its attributes (slice-3: a field's Escape reached an app behind a raw input's test). An item whose
     behaviour depends on real boxes (cut text, a sticky head, a part within its box, the focus in a frame) names its
     browser-tier case (slice-4: nine bugs the browser tier found behind green jsdom tests). An item that adds shipped
     code on a budgeted path names its expected size, from a similar part's figure, so a raise is asked before the code
     (slice-6: three raises asked after it). An item that adds or
     changes a check the tests share names its canary: a planted case in the real composition the check must report
     (slice-5: a name check matched nothing inside a shell's root, green). -->

1. **<item>**: <what, where>. Proof: <the test, the output, the section>.
2. ...

**How**:
- **host neutral**: <what the host owns that the lane never takes>;
- **two consumers**: a shared piece is tested with <its two consumers>, live in one test;
- **the narrowest token**: a look correction the author names for some elements gets a token for those elements; a
  shared token changes only with every use listed in the report and the author's word (a weight lowered for titles
  lightened every strong label, slice-1 to slice-2);
- **minimal code**: reuse <the base library's helpers> before writing new ones; a file grown past 800 lines is a
  question in the report, past 1500 a failure (§module-size);
- **its predecessor as the oracle**: <when the lane makes a path faster with the same output> the earlier code kept
  in the tests as the oracle of a byte-for-byte property test (quick and medium) until the next close (a speed-up was
  agreed as built on that proof alone);
- **a helper made public**: <when the lane exports one> every package searched for private copies; those in the lane's
  paths moved onto it, the others named in the report for their owners (an export left copies in tests and in another
  package);
- **its performance representative**: <one quick case; a bound under the heavy lane for a time; an allocation case
  when it adds to a frame's path>;
- **lazy parts awaited**: a test over a view with lazy parts awaits them before the gesture it checks;
- **the caller's calls**: <when the lane adds public API> the plan's case, written as the calls a caller makes from the
  entries alone; wherever a caller would copy steps from the tests, the lane adds a helper (a try script copied twenty
  lines from the tests to check a reading, and six helpers followed, slice-5);
- **the mock**: <the design's mock, when the lane draws a new part>; the built view matches it gesture by gesture;
- **a rewrite keeps its identifiers**: <when the lane rewrites text across many files (citations, ids, links)> list
  the identifiers the files cite (`EC-<n>`, rule ids, spec sections) at the base and at your head, and name each one
  gone with why; <the scaffold's id check in its compare mode, against the base, where it has one>.

**Where**: a worktree on `<prefix>/<lane>`. Touches <files>; out of scope <files, parts>. <The entries the lane fills,
already registered in its base with a stub (export, `_test` null, lint block, references): it imports them as a
caller does.> Headers <the repository's
rule>. Hot files never staged: <the lockfile, manifests, configs, the work folder, the changelog folder, the TODO>;
declare what you need in the report. <What stops the lane: a change past the agreed surface of a base library.> Write
only in your worktree and your own temporary space. Never touch the network.

**Checks**, each its own command, green only on exit 0 with a non-zero test count; the type check rebuilt once with
`--force` at the lane's start (a worktree's incremental build is stale: three lanes saw false reds); the workspace's
export check for the files the lane adds, the entries it needs named in the report (the orchestrator adds them): <the tests at the tiers the plan
names, the type check, lint, format, the performance representative, the size check, the scaffold's checks>. Already red
at the base (the orchestrator ran each command there before the lane started): name it in the report, don't fix it
unless it is in scope (the orchestrator gives it an owner at the next
gate). A lane that touches module-level state runs its package's quick lane three times, one shuffled. Runs name their
folders, never unfiltered, and skip the instance's excluded suites; the filter adds the change's consumers (the app's
tests for what the app composes, the stories of every view that renders a changed part). An unhandled error fails a
run whatever its count. `file-size`, the workspace check and lint run before the review.

**Commit as you go**: each item committed before the next, so a lane cut off mid-run leaves its work in git.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it).

**Report** (under <n> words): commits; each item with its proof; each check with its exit code and test count;
every allocation or size row that moved past its baseline (a "moved" row is a finding even at exit 0: a re-set
baseline only with its cause; slice-2's layout write grew 296 B unseen until the close);
every composition site of a shared part whose behaviour changed, and what changes there; for a lane that adds public
API, the plan's case done with the calls from the entries alone, shown; assertions deleted,
skipped or weakened, and every changed expectation with why; what you left out, refused or fell
back on; drift, gaps and followups (you don't write the work folder); the changelog text; what to look at; for a
rewrite across many files, the identifiers before and after and each one gone.
