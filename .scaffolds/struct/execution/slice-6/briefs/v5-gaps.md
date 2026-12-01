# Lane V5-GAPS: v5's actions, Snapshots', Sequence's and Animation's gaps

**Model**: Sonnet (scoped: each gap a command or a control on an existing feature, v5's code as the reference). **Base**:
`struct-viewer` at the launch's commit (`git log --oneline -1` shows it, or later; stop otherwise). Branch
`struct/v5-gaps`. HOSTS runs beside you (the hosts, URL parameters, accessibility, Home's summary), and EXT-ANALYSIS is
finishing a change to the load (`load/pipeline.ts`: v5's properties nodes): stay out of their files.

**Why**: slice-6's plan, stage 3 (`plan.md` › Stage 3: "`packages/struct/TODO.md`'s v5 gaps"); the author started it
beside HOSTS ("can we start the hosts/v5-gaps in parallel?"). The rule: v5 fidelity (every v5 action's params,
defaults, examples and variants reachable).

**Read first**: `packages/struct/TODO.md` › v5's state actions without a command, Snapshots' gaps against v5, Sequence's
gaps, Animation's v5 gaps; v5's code for each (`packages/plugin/core/src/state/actions/`, the animations in
`packages/plugin/core/src/state/animation/built-in/`, v5's snapshots' UI and manager); `packages/struct/plugin/_spec/
README.md` › Commands, Snapshots, Animation, the sequence; `packages/struct/AGENTS.md`; `testing/rules.md`
(§tests-replace).

**Items**, a commit at each:

1. **Explode, Unwind assembly, the bounding box, theme strength** as plugin commands (v5's state actions or behaviours:
   their params and defaults), each one step with undo, reachable from the command menu and where v5's UI had them.
2. **Boxify** volume streaming: the box made permanent, through `volume.set-streaming` or a command of its own as the
   volume feature's spec says.
3. **Animation's gaps**: Unwind assembly, Spin structure and state interpolation as `animation.*` commands and in the
   Animation view (v5's params: duration, the loop, the axis), with the existing animations' model.
4. **Snapshots' gaps**: a thumbnail captured on Add (`snapshots.image` taking one; the placeholder tile PLAYBACK built
   shows until it is there), play on load (v5's option, from a session or a URL), a transition editor in the UI for
   `snapshot.set-transition`, a ref that resolves to nothing marked inert (EC-362). Not the state server (the viewer has
   none: the author).
5. **Sequence's gaps**: v5's Everything mode (ligands and water in the band) as an option; one Sequence node for an
   ensemble group (EC-349) only if the spec's deferral reason no longer holds, else say why it stays deferred.
6. **AddTrajectory** (a loaded model plus coordinates as a command): **last**, and only after the orchestrator says
   EXT-ANALYSIS has merged (it changes `load/pipeline.ts`): then merge `struct-viewer` into your branch and build on it.
   If the word hasn't come when items 1–5 are done, report without it.

For each: a test of its contract (red on its parent where a fix); the TODO line it closes named in the report (the
orchestrator edits `packages/struct/TODO.md`); the spec updated in the same commit.

**How**: tests per §tests-replace; **the look in the app**: each command and control in a fresh tab of the built app
(`http://localhost:1343/.claude/worktrees/v5-gaps/apps/struct-viewer/build/index.html?pdb=1tqn`, or an assembly such
as `1rb8` for Explode and Unwind, an EMDB map for Boxify; the preview server `struct-viewer-lane`; your own tab): say
what each did; for an animation, sample it over time (a few reads), not one frame.

**Where**: a worktree at `.claude/worktrees/v5-gaps` (made by the orchestrator). Touches the plugin's features for
these (structure, volume, animation, snapshots, sequence) and their viewer views. Not: `load/pipeline.ts` until item 6's
word, the hosts, Home, accessibility (HOSTS). Engine files (`packages/graphics`, `model`, `core`) only with the author's
word: stop and report. Manifests, tsconfigs, the lockfile, `biome.json`, `packages/struct/TODO.md` are hot: change
manifests if needed and list them, never stage them. Headers per `AGENTS.md`. Never `git stash`. Write only in your
worktree and your own temporary space. Never touch the network except the app's own loads in the look.

**Checks**: `node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` (the quick lane against the 40 s
budget). Every test run with `--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`,
each its own argument. If the workspace step fails for missing background assets, run `node scripts/workspace/assets.mjs`.

**Commit as you go** (`struct(v5-gaps): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop
when** the checks are green, or the same check failed twice after a fix, or a step needs an engine change (report it),
or a step is refused by the permission system (report it; don't work around it).

**Report** (under 600 words): commits; each item with its proof (a test, and the look); the TODO lines closed and
what of v5 is still not reachable, and why; the hot files changed; new public API; each check with its exit code and
count, and the quick lane's time; the changelog text (for `.v6/changelogs/struct-v5-gaps.md`); what to look at.
