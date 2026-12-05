# Lane LEGENDS: legends in the params form, Show legend in Scene's menu, only what is drawn

**Model**: strong. **Owner**: a fresh agent (LOOKS' agent, which built the legends, is cold; rebuild from the LOOKS and
LOOKS-2 rows in `findings.md` and the code). **Base**: `struct-viewer`, in the worktree given at launch (already reset
and installed). Branch `struct/legends`. Beside you: the lane named at launch.

**Why**: the author, 2026-11-27, with screenshots: "the legends are really bad. i suggest we keep them in the params
menu for now mostly, and maybe add 'show legend' option to the ... menu in the scene tree?". The orchestrator's walk the
same day: the inspector's Element Symbol legend lists the whole periodic table again (LOOKS fixed it once: "legends
list what is drawn"), while the canvas legend lists the elements present. [loop.md](../loop.md) › Layout is checked.

**Read first**:
- `fixes.md` › Open: "Legends in the inspector are bad", the walk's LEGENDS line, "History's and the legends' words";
  › Fixed, LOOKS: the three legend entries and what they decided (`view.legends`, a legend folding to its title, theme
  help where a theme is chosen).
- views.md and `themes.md` on legends and theme help; the canvas overlay place (PLACES: `viewerSpec.overlay`).
- The viewer's legend views (the inspector's quick section, the canvas card), the plugin's theme legends, ui's legend
  parts.

**Items**, a commit at each, a test each that fails on the parent:

1. **Out of the quick section**: a representation's quick section keeps Show as, the color swatches and Opacity; the
   theme's description and legend move under Color theme in the full params form; "Hide on canvas" goes with them.
   Proof: jsdom tests of both sections.
2. **Show legend in Scene's "…"**: a checked item in a representation row's menu, toggling that representation's
   legend on the canvas (a command, one view setting, not an undo step unless the spec says otherwise; say which).
   `view.legends` (all) stays in the canvas menu. Proof: tests.
3. **Only what is drawn, everywhere**: one source for a legend's entries (the theme's legend over the representation's
   data), used by the inspector and the canvas; the periodic table never listed; a legend with no entries never drawn
   (the empty "Chain Id" card). Find why the inspector lost LOOKS' fix and fix it at that cause. Proof: tests on 1CBS
   and 1TQN for Element Symbol and Chain Id, inspector and canvas alike.
4. **Legend words**: the Secondary Structure legend's labels through the theme's labels (not "alphaHelix"). Proof:
   tests.
5. **Specs**: the viewer's `_spec` › Legends (or where legends live), views.md where it changed.

**How**:
- Headless first; commands for every action.
- The layout rules; `pnpm check:layout --filter struct-viewer-scene` and your legend stories, never beside a test run.
- Nothing new in the plugin's minimal spec (+144.8 of +145 kB: measure) or the app's start budget (4,914,000, about
  4,882,400 now: measure).
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/legends`. Touches the viewer's inspector quick section and params form for themes,
Scene's row menu, the canvas legend overlay, the plugin's theme legends, ui's legend parts, their tests, specs and
stories. Not selection (SELECT-3, beside you).

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running; wait for any background work before ending
  your turn.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks).

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 300 words): commits; each item with its proof; why the periodic table came back; checks; the
changelog text; what to look at in the pane (1TQN: the cartoon's inspector with no legend in the quick section, Color
theme's legend in the full form, Show legend off and on from Scene's "…", Element Symbol listing C N O S FE).
