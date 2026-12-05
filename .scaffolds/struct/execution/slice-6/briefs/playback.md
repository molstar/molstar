# Lane PLAYBACK: the camera and Snapshots

**Model**: strong (the camera's transitions in the engine; Snapshots' playback). **Base**: `struct-viewer` after
TESTS-2's merge (`git log --oneline -1` shows the base the launch names, or later; stop otherwise). Branch
`struct/playback`. SEQUENCE-2 runs beside you (the band, the selection's click model): stay out of its files.

**Why**: slice-6's plan, stage 1; slice-5's `review.md` › The camera's transitions, Snapshots and Story, Export and
Snapshots: the state server, The command menu: Preset (the preview entry), PyMOL / VMD console. Two items are **failed
fixes** from slice-5 (SHELL's item 5: "a snapshot selectable", "the camera's transition on play"); the author: "it's
still not possible to click on a row in the snapshots panel and select ... FFS!" and "the snapshot playback STILL just
jumps the snapshot around without animation.. but sometimes the camera transitions plays". The fold-back's B3 is why:
nobody clicked a real row or watched a real Play. Use the controls.

**Read first**: those entries and their screenshots under
`/Users/davinci001/projects/molstar/molstar-v6/.scaffolds/struct/execution/slice-5/shots/` (ignored by git, so not in
your worktree: `review-snapshots-*`, `review-story-counter.png`, `review-preset-*`, `review-state-server-upload.png`);
`packages/struct/plugin/src/features/camera/index.ts`; the engine's camera manager and `Canvas3D`'s transitions
(`packages/graphics`); the snapshots feature and views; `packages/struct/viewer/_spec/README.md` › Snapshots, Story;
`.scaffolds/principles/testing/rules.md` (§tests-replace).

**Items**, a commit at each:

1. **The camera's snapping transitions**: first a failing test (a fresh load of 1TQN, Reset then Orient: a transition
   runs, over the configured duration, not a cut), then the cause and the fix. The author's repro: "load 1tqn, click
   reset camera -> orient ... it snaps... do it a few more times after moving things around and alternating between
   "reset" and "orient" .. it starts animating". The struct command path passes the config's duration (0 only under
   reduced motion); look below it (the engine's transitions, `requestCameraReset`, a first view's `takePending` at 0 ms,
   the scene's bounds settling after a load). An engine change needs the author's word: stop and report the cause and
   the fix you propose.
2. **Snapshots' row selection and ⋯** (a failed fix): a click on a row selects it (the inspector below shows it); ⋯ More
   works on it; keyboard as PATTERNS-2 built for rows. Prove it by clicking real rows in the app.
3. **Play's transitions** (a failed fix): every step animates (the camera's transition, as v5), not only sometimes;
   likely the same cause as item 1. Prove it by watching a real Play of three snapshots.
4. **Story's counter "3 / 48"** opens a popover to go straight to any snapshot (a list, searchable when long, or a
   number).
5. **The thumbnail view without thumbnails** shows a placeholder tile (the snapshot's number or an icon), not an empty
   column.
6. **The state server out of the viewer** (decided: "we don't support the "state server" for struct viewer for now"):
   Export's "Upload to the state server" card and Snapshots' Share removed from the viewer; the plugin's
   `session.upload` command kept, unused by the viewer (say so in the spec).
7. **Preset's live preview off** (decided: "disable the preview mode for now and just keep the command bar normal"):
   the command menu's Preset runs on pick, no canvas preview, no dimming; keep the preview code only if a flag gates it
   off by default, else remove it.
8. **The console's `set transparency, 1`**: "Made 164 atoms 0% transparent" for 1 (and for `cartoon_transparency, 1`);
   0.5 gives 50 %. PyMOL's 1 is fully transparent: fix it in the PyMOL transpiler or the console's mapping, with a test.

9. **Enter on a tree row picks only** (decided: "yes, pick only", 2026-12-01): in Scene (and any tree where Space is the
   eye), Enter picks the row as a click does, Shift+Enter adds; it no longer also focuses it (the camera and the
   surroundings); focusing stays the Focus action's. The tree spec says so.

**How**: tests per §tests-replace (each behaviour in its contract test; item 1's test red on its parent); **the look
in the app** (1TQN for the camera; 1CBS with three snapshots added; an MVS story for Story and thumbnails, e.g. the
MolViewSpec features overview): use every control each item names in a fresh tab of the built app
(`http://localhost:1343/.claude/worktrees/playback/apps/struct-viewer/build/index.html?pdb=1tqn`, the preview server
`struct-viewer-lane`; your own tab), and say what each did. A transition is evidence only seen over time: sample the
camera across the transition (a few reads of its position during the duration), not one frame.

**Where**: a worktree at `.claude/worktrees/playback` (made by the orchestrator). Touches the camera feature, Snapshots
and Story (plugin and viewer), Export's files card, the command menu's Preset (the preview), the PyMOL transpiler or the
console's mapping, Scene's row keys (item 9). Not: the band, the selection (SEQUENCE-2). Engine files (`packages/graphics`, `model`, `core`) only
with the author's word. Headers per `AGENTS.md`. Hot files never staged: the lockfile, manifests, configs, `.v6/`,
`.scaffolds/`, `packages/struct/TODO.md`. Never `git stash`. Write only in your worktree and your own temporary space.
Never touch the network except the app's own loads in the look.

**Checks**: `node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` (it prints the quick lane's time
against the budget); `packages/query-language`'s tests if you touch the transpiler. Every test run with `--exclude
'**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`, each its own argument. `check:workspace`
fails in a worktree (build assets): the orchestrator runs it after the merge.

**Commit as you go** (`struct(playback): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop
when** the checks are green, or the same check failed twice after a fix, or a step needs an engine change (report it),
or a step is refused by the permission system (report it; don't work around it).

**Report** (under 700 words): commits; item 1's cause; each item with its proof (a test red on its parent, or the look:
the controls used and what each did; for transitions, the sampled camera positions); new public API; each check with its
exit code and count, and the quick lane's time; the changelog text (for `.v6/changelogs/struct-playback.md`); what to
look at.
