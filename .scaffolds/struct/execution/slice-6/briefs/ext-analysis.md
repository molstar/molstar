# Lane EXT-ANALYSIS: annotations and analyses

**Model**: strong (five extensions through the extension host; what v5 offers of each). **Base**: `struct-viewer` after
FIX-1's and EXT-DATA's merges, at the launch's commit (`git log --oneline -1` shows it, or later; stop otherwise).
Branch `struct/ext-analysis`. EXT-PAE runs beside you (Model Archive's PAE, debug helpers): stay out of its files.

**Why**: slice-6's plan, stage 2 (`plan.md` › Stage 2; the author: "Yes, all 12"). This lane: **DNATCO, SB-NCBR (partial
charges, tunnels), ANVIL (membranes), model export, kinemage**. EXT-DATA (merged) did the data sources; read its record
in `findings.md` for what it learned (lazy themes offered through the stub's `applies`; a structure fact through
`look-facts.ts` for an offer that depends on the data, never a heuristic; idempotent show commands; a Biome
`noRestrictedImports` block per new struct part).

**Read first**: `.scaffolds/struct/design/extensions.md` (the host, its places, lazy parts and their stubs);
`packages/struct/AGENTS.md`; the patterns: `packages/extensions/assembly-symmetry/src/` (a Scene other row, its
preset and its axes), `model-archive/src/`, and EXT-DATA's six (`pdbe`, `rcsb`, `wwpdb`, `zenodo`, `g3d`,
`backgrounds`: their `struct-plugin.ts`, `struct-viewer.tsx`, `struct/`, `_spec/README.md`); how v5's viewer wires the
five (`apps/viewer/src/extensions.ts`) and each one's v5 UI and behaviour; `packages/struct/viewer/_spec/README.md` ›
Scene's other rows, Export, Home; `.scaffolds/principles/ui/rules.md`, `testing/rules.md` (§tests-replace).

**Rules from the author**: v5 fidelity (every v5 action's params, defaults, examples and variants reachable); fixes and
features through the architecture (features, behaviours, ports, registries, the host's places), never local patches; a
look becomes one shared `@molstar/ui` pattern.

**Items**, a commit at each (a plugin part and a viewer part may be two):

1. **DNATCO**: the NtC confal pyramids and NtC tube (their representations and color themes), offered only for
   nucleic acids (a fact, not a heuristic), as v5.
2. **SB-NCBR partial charges**: the charges' color theme and hover line, from the file's charges as v5 reads them.
3. **SB-NCBR tunnels**: v5's tunnels (loaded from a file or the service as v5 does; the tunnel shapes and their
   controls), as a Scene other row or the place v5's UI maps to.
4. **ANVIL membranes**: the membrane orientation (its compute, its representation, its preset), a Scene other row with
   its eye and properties as Assembly symmetry's.
5. **Model export**: v5's model export (the formats and options) as an Export section; the model export's Prism part
   untouched until slice-7.
6. **Kinemage**: the kinemage format and its representation, opened through Home's Open files and the format registry;
   its Prism panel untouched until slice-7.

For each: registered through the extension host, lazy with a stub that names it until it loads; its Prism part (if any)
untouched; a test of its contract (the behaviour, the place it fills, the command it adds) on a small fixture, never
the network (a recorded response or a stand-in fetch where it fetches); `package.json` exports and `_test` entries as
`AGENTS.md` says. Manifests, tsconfigs, the lockfile and `biome.json` (a `noRestrictedImports` block per struct part)
are hot files: change them, don't stage them; the report lists them and the orchestrator commits them.

**How**: tests per §tests-replace; **the look in the app**: use every control each item adds in a fresh tab of the built
app (`http://localhost:1343/.claude/worktrees/ext-analysis/apps/struct-viewer/build/index.html?pdb=<id>`, the preview
server `struct-viewer-lane`; your own tab): a nucleic acid for DNATCO (e.g. `1bna` or `3j3q`'s RNA, your pick), a
membrane protein for ANVIL (e.g. `1brr`), a structure with charges or v5's example for SB-NCBR, an export of 1TQN, a
kinemage file if the repo's test data has one (else say none); say what each control did.

**Where**: a worktree at `.claude/worktrees/ext-analysis` (made by the orchestrator). Touches the five extensions'
packages (their `struct-*` parts), the struct viewer's composition, Scene's other rows and Export only through their
places, the look facts if an offer needs one. Not: Model Archive, debug helpers (EXT-PAE). Engine files
(`packages/graphics`, `model`, `core`) only with the author's word: stop and report. Headers per `AGENTS.md`. Never
`git stash`. Write only in your worktree and your own temporary space. Never touch the network except the app's own
loads in the look.

**Checks**: `node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` (the quick lane against the 40 s
budget; the struct sizes; the app's size budget: raise it in the manifest by the size added and say so). Every test run
with `--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`, each its own argument.
`check:workspace` fails in a worktree (build assets): the orchestrator runs it after the merge.

**Commit as you go** (`struct(ext-analysis): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`).
**Stop when** the checks are green, or the same check failed twice after a fix, or a step needs an engine change or a
new external dependency (report it), or a step is refused by the permission system (report it; don't work around it).

**Report** (under 700 words): commits; each extension with what it adds (places, commands, defaults) and its proof (a
test, and the look: the controls used and what each did); what of v5 is not reachable yet, and why; the hot files
changed; new public API; the size added; each check with its exit code and count, and the quick lane's time; the
changelog text (for `.v6/changelogs/struct-ext-analysis.md`); what to look at.
