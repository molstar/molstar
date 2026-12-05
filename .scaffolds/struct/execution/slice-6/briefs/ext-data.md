# Lane EXT-DATA: data sources and formats

**Model**: strong (six extensions through the extension host; what v5 offers of each). **Base**: `struct-viewer` at the
launch's commit (`git log --oneline -1` shows it, or later; stop otherwise). Branch `struct/ext-data`. FIX-1 runs beside
you (Scene's other rows and the inspector's frame, the sequence band, Export's image card): stay out of its files.

**Why**: slice-6's plan, stage 2 (`plan.md` › Stage 2): v5's viewer depends on 17 extension packages, Struct* has 4; the
author decided all 12 missing ones go in ("Yes, all 12"). This lane: **PDBe, RCSB, wwPDB, Zenodo, G3D, backgrounds**.
EXT-ANALYSIS and EXT-PAE follow.

**Read first**: `.scaffolds/struct/design/extensions.md` (the host, its places, lazy parts and their stubs);
`packages/struct/AGENTS.md`; the two extensions already in as the pattern: `packages/extensions/assembly-symmetry/src/`
(`struct-plugin.ts`, `struct-viewer.tsx`, `struct/`) and `packages/extensions/model-archive/src/`; how v5's viewer wires
the six (`apps/viewer/src/extensions.ts`, and each extension's v5 UI and behaviour); `packages/struct/viewer/_spec/README.md`
› Home, Settings, the extension host; `.scaffolds/principles/ui/rules.md`, `testing/rules.md` (§tests-replace).

**Rules from the author**: v5 fidelity (a rebuilt view keeps every v5 action's params, defaults, examples and variants
reachable); fixes and features through the architecture (features, behaviours, ports, registries, the host's places),
never local patches; a look becomes one shared `@molstar/ui` pattern.

**Items**, a commit at each (an extension's plugin part and its viewer part may be two):

1. **PDBe**: the structure quality report (its color theme, its labels/legend as v5), the preferred assembly, the
   struct-ref domains; and PDBe's sources where v5 has them.
2. **RCSB**: the validation report (its themes and what v5 shows of it).
3. **wwPDB**: the chemical component dictionary (ligand bonds, charges) and struct-conn, as v5's behaviours: on by
   default where v5 has them on.
4. **Zenodo**: the import from a Zenodo record as a Home source (a card in Home's sources, its params as v5).
5. **G3D**: the format, opened through Home's Open files and the format registry (a G3D file loads as v5 loads it).
6. **Backgrounds**: the skyboxes and images in the canvas background's options (Settings), lazy: the images loaded only
   when picked.

For each: registered through the extension host (`struct-plugin.ts`, `struct-viewer.tsx` as the pattern), lazy with a
stub that names it until it loads; its Prism part (if any) untouched until slice-7; a test of its contract (the
behaviour on, the place it fills, the command it adds) on a small fixture, never the network (a recorded response or a
stand-in fetch where an extension fetches); the extension's `package.json` exports and `_test` entries as `AGENTS.md`
says (no new dependency without saying so in the report; manifests are hot files: report the change, the orchestrator
stages it).

**How**: tests per §tests-replace; **the look in the app**: use every control each item adds in a fresh tab of the built
app (`http://localhost:1343/.claude/worktrees/ext-data/apps/struct-viewer/build/index.html?pdb=1tqn`, the preview
server `struct-viewer-lane`; your own tab) and say what each did: the quality report's and the validation report's
themes on 1TQN, a ligand's bonds by the CCD, a background image picked, a Zenodo source's card (its fetch may be the
app's own load, nothing else), a G3D file opened if one is in the repo's test data (else say none).

**Where**: a worktree at `.claude/worktrees/ext-data` (made by the orchestrator). Touches the six extensions' packages
(their `struct-*` parts), the struct viewer's composition (registering them), Home's sources and Settings' background
only through their places. Not: Scene's other rows and inspector, the band, Export (FIX-1). Engine files
(`packages/graphics`, `model`, `core`) only with the author's word: stop and report. Headers per `AGENTS.md`. Hot files
never staged: the lockfile, manifests, configs, `.v6/`, `.scaffolds/`, `packages/struct/TODO.md` (a manifest change is
reported, not staged). Never `git stash`. Write only in your worktree and your own temporary space. Never touch the
network except the app's own loads in the look.

**Checks**: `node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` (the quick lane's time against the
40 s budget; the struct sizes: a tripwire raised by the size added, said in the report). Every test run with `--exclude
'**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`, each its own argument. `check:workspace`
fails in a worktree (build assets): the orchestrator runs it after the merge.

**Commit as you go** (`struct(ext-data): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop
when** the checks are green, or the same check failed twice after a fix, or a step needs an engine change or a new
dependency (report it), or a step is refused by the permission system (report it; don't work around it).

**Report** (under 700 words): commits; each extension with what it adds (places, commands, defaults) and its proof (a
test, and the look: the controls used and what each did); what of v5 is not reachable yet, and why; manifest changes;
new public API; the size added; each check with its exit code and count, and the quick lane's time; the changelog text
(for `.v6/changelogs/struct-ext-data.md`); what to look at.
