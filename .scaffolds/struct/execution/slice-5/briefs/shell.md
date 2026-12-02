# Lane SHELL: the panels, settings and layout

**Model**: strong (ui's shell: docking, layout modes). **Base**: `struct-viewer` after PATTERNS' merge
(`git log --oneline -1` shows it or later; stop otherwise). Branch `struct/shell`. SELECTION and COMMANDS run beside
you (the selection's views; the command menu): stay out of their files.

**Why**: slice-5's plan, stage 2 (SHELL split in two: the panels here, the command menu in COMMANDS); Gate 1 (the
author, 2026-11-30: "Yes, as recommended").

**Read first**: `feedback.md` › Categories › Views › The shell (your bucket, less the command menu) and its entries
(Home and loading, Scene, State tree, Animation, Snapshots and Story, Export: files, Settings, Assembly symmetry, Model
Archive and the PAE, Embedded, compact and phone); the mock `StateTree` (`state-tree--panel`, with the author's notes:
no +, no root row: "the root will always get populated from Home"); PATTERNS' docking note (below); `packages/ui`'s
shell spec; `.scaffolds/struct/design/views.md`.

**PATTERNS' docking note**: cards are a shell layer (`home: 'card'`) outside the layout, and a docked `show` closes
the card; stage panes (PAE) dock as persistent cards (`panes.ts` ~146), so opening Settings closes the PAE pane. The fix
in ui's shell: Canvas settings, Story and docked panes registered as views in their group, started hidden
(`layout.hidden`); `show` makes one active in the side slot (resizable, one at a time, the rail showing its state), ✕
hides it. Needs: hidden views by default at registration and on reset (`resetLayout` hides nothing today), the rail
listing them only while open, `LayoutKeeper` keeping them.

**Items**, a commit at each:

1. **The docking rule** (from PATTERNS): every side panel docks as Scene does (Story, Canvas settings, any panel opened
   over another); Settings no longer closes the PAE pane.
2. **Settings merged with Canvas settings** (decided): one Settings tab.
3. **The theme kept** (decided): the preference in `localStorage` (behind try/catch), read before the first paint by an
   inline script in `apps/struct-viewer`'s HTML, so a dark theme never flashes white.
4. **The state tree panel** (`state-tree--panel`; its rail icon; split as Scene: the tree with its filter, the picked
   node's form and actions below; no +, no root row; empty → points to Home) and **the Animation panel** (its icon).
5. **Snapshots and Story**: split like Scene, a snapshot selectable, ⋯ More working, the camera's transition on play,
   Preview removed, Story docked (item 1) with its description.
6. **The view menu and layouts**: Illumination and XR in the view menu; v5's layout modes reachable from it (expanded,
   expanded to fullscreen, controls shown or hidden, the controls' display, each region's state); Expand kept as one
   click (decided); Fullscreen enabled where the browser allows it; the view menu's Sequence opens Scene with the
   Sequence row picked (decided); **Show controls** / Hide controls (decided).
7. **Scene's Extras** (decided: "Extras", open by default) with **Unit cell**; **the quick Types** include Gaussian and
   molecular surfaces (decided); Scene's tree hugs its rows (decided).
8. **Export's session form**: no shortcut, a pointer to Snapshots (decided), the unlabelled field labelled.
9. **The unavailable row rule** (decided; the rule into ui's `_spec`): what is cheaply known is never offered (Assembly
   symmetry's applicability by the entry's source and kind); a runtime answer never removes the row (muted, its reason
   as its description, actions disabled with the reason, the status line once); ⋯ › Hide dismisses it, a later load
   re-checks. PAE's compact body: the action alone ("Fetch PAE"), the source once.
10. **Select mode squeezing Scene's panel** (slice-4, carried; seen in layout runs): find and fix.

**How**: **two consumers** for each shell part (Scene and a second docked panel; two lazily checked rows);
**the look in the app** (1TQN; ma-bak-cepc-0003 for the unavailable row; light and dark; a reload with the dark theme
kept, no white flash); identities kept; minimal code (ui's parts and tokens).

**Where**: a worktree at `.claude/worktrees/shell` (made by the orchestrator). Touches `packages/ui`'s shell and its
spec, the struct viewer's shell, Settings, Scene's Extras and Types, the state tree, Animation, Snapshots, Story,
Export's files card, the extensions' Scene rows (Assembly symmetry, PAE), `apps/struct-viewer`'s HTML. Not: the
selection's views (SELECTION), the command menu (COMMANDS). Headers per `AGENTS.md`. Hot files never staged: the
lockfile, manifests, configs, `.v6/`, `.scaffolds/`, `packages/struct/TODO.md` (say design or TODO text in the report).
Never `git stash`. Write only in your worktree and your own temporary space. Never touch the network except the app's
own loads in the look.

**Checks**: as `briefs/selection.md` › Checks (the same commands; `hover.quick` only if you touch the hover path).

**Commit as you go** (`struct(shell): …`, ending `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`).
**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report it; don't work around it).

**Report** (under 700 words): commits; each item with its proof; the docking change's public API; each check with its
exit code and count; the changelog text; what to look at.
