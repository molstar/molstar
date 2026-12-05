# Lane HOSTS: the hosts and Home's session summary

**Model**: strong (how Struct* is embedded: the hosts' contracts, URL parameters, accessibility). **Base**:
`struct-viewer` at the launch's commit (`git log --oneline -1` shows it, or later; stop otherwise). Branch
`struct/hosts`. V5-GAPS runs beside you (v5's state actions as commands, Snapshots', Sequence's and Animation's gaps),
and EXT-ANALYSIS is finishing (the load's properties nodes): stay out of their files, `load/pipeline.ts` above all.

**Why**: slice-6's plan, stage 3 (`plan.md` › Stage 3: "the hosts: embedded, the custom element, URL parameters,
accessibility; `models.session.summary` with Home"); the author started it beside V5-GAPS ("can we start the
hosts/v5-gaps in parallel?"). Struct*'s TODO: `models.session.summary` with Home (FIX-B), places past Scene's other rows
where a host needs them.

**Read first**: `packages/struct/viewer/_spec/README.md` › the hosts (embedding, the custom element, URL parameters,
accessibility) and Home; `packages/struct/plugin/_spec/README.md` › the session; `.scaffolds/struct/design/` (its hosts
and composition pages: `composition.md`, `README.md`'s index); `apps/struct-viewer/src/` (how the app composes and
reads its URL); v5's viewer's embedding (`apps/viewer/src/app.ts`, `index.html`: `molstar.Viewer.create`, its options
and URL parameters) for fidelity; `packages/struct/TODO.md`; `.scaffolds/principles/ui/rules.md`, `testing/rules.md`
(§tests-replace).

**Rules from the author**: v5 fidelity (every v5 option, URL parameter and loading call reachable: name the ones that
are not and why); features through the architecture (features, behaviours, ports, registries, the host's places), never
local patches; a look becomes one shared `@molstar/ui` pattern; the UI works headless (models without the DOM, tested in
Node).

**Items**, a commit at each:

1. **Embedded**: the viewer created in a host element by a call (v5's `Viewer.create(element, options)` as the
   model), sized by its element, more than one on a page, disposed cleanly (no listener, loop or root left: a test that
   mounts two, disposes one, and the other keeps working).
2. **The custom element**: `<molstar-struct-viewer>` (or the name the spec gives) with attributes for the common options
   and a load (`pdb`, `url`, `format`, …), reflecting changes; defined once; a test in jsdom.
3. **URL parameters**: every v5 viewer URL parameter (`pdb`, `afdb`, `emdb`, `url` + `format`, `snapshot-url`,
   `snapshot-url-type`, `hide-controls`, `collapse-left-panel`, `pdb-provider`, `emdb-provider`, `mvs-url`, `mvs-data`,
   the debug and the pixel-scale ones, …) mapped to the struct app's options or loads; a table in the viewer spec of v5's
   names and what each does here; unknown ones reported once, not silently dropped.
4. **Accessibility**: a pass over the shell (landmarks, the rail's tabs, the panes' headings, focus order, the canvas's
   label and its keyboard path, live status), with axe over the shell's main states in jsdom (the medium lane if it
   takes a second or more); fixes as shared `@molstar/ui` patterns.
5. **`models.session.summary` with Home**: the session's summary model (what is loaded, the last open, placeholders)
   built in the plugin, Home reading it instead of its own derivation; the design's text updated to the built shape.

**How**: tests per §tests-replace; **the look in the app**: each host in a fresh tab of the built app
(`http://localhost:1343/.claude/worktrees/hosts/apps/struct-viewer/build/index.html?…`, the preview server
`struct-viewer-lane`; your own tab): the URL parameters one by one (say what each did), a page with two embedded viewers
and with the custom element (an example page under the app's build or `examples/`, as the repo's other examples), the
keyboard path through the shell without the mouse.

**Where**: a worktree at `.claude/worktrees/hosts` (made by the orchestrator). Touches the struct viewer's hosts and its
app (`apps/struct-viewer`), Home and the session model, `@molstar/ui`'s shell where accessibility needs it, an example
page. Not: the load pipeline, Snapshots, Sequence, Animation, the state actions (V5-GAPS; EXT-ANALYSIS). Engine files
(`packages/graphics`, `model`, `core`) only with the author's word: stop and report. Manifests, tsconfigs, the lockfile,
`biome.json` are hot: change them, don't stage them; list them. Headers per `AGENTS.md`. Never `git stash`. Write only
in your worktree and your own temporary space. Never touch the network except the app's own loads in the look.

**Checks**: `node .scaffolds/struct/execution/merge-checks.mjs --base struct-viewer` (the quick lane against the 40 s
budget). Every test run with `--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`,
each its own argument. If the workspace step fails for missing background assets, run `node scripts/workspace/assets.mjs`.

**Commit as you go** (`struct(hosts): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`). **Stop
when** the checks are green, or the same check failed twice after a fix, or a step needs an engine change (report it),
or a step is refused by the permission system (report it; don't work around it).

**Report** (under 700 words): commits; each item with its proof (a test, and the look: what each control or parameter
did); v5's options and URL parameters not reachable, and why; the hot files changed; new public API; each check with its
exit code and count, and the quick lane's time; the changelog text (for `.v6/changelogs/struct-hosts.md`); what to look
at.
