# Lane FORMS-2: when a segmented control fits, applied in every view; wrapping strips; Settings' hover

**Model**: strong. **Owner**: a fresh agent (FORMS' and the layout rules' agents are cold; rebuild from FORMS,
QA-LAYOUT and SUPERPOSE-2 in `findings.md` and the code). **Base**: `struct-viewer`, in the worktree given at launch
(already reset and installed). Branch `struct/forms-2`. Beside you: the lane named at launch.

**Why**: the author, 2026-11-27, Export › Models: "this is quite bad UI too imo. I think going with dropdowns for these
is better. The 'segmented' (or whatever we call it) select should prolly be used in a more targettted way"; Settings:
"the settings options get weird hover". The orchestrator's walk the same day: Selection's Color | Transparency | Glow
| Material strip wraps (Material on a line of its own), and the swatch row wraps; the layout check missed the strip.
[loop.md](../loop.md) › Layout is checked.

**Read first**:
- `fixes.md` › Open: "Segmented controls used too widely", "Settings' behavior rows on hover", the walk's FORMS-2
  line.
- `ux-principles.md` and `visual-language.md` on controls; ui's `Segmented`, select, switch and params form; the
  layout check's rules (`strip-wrap`, SUPERPOSE-2's `FieldRow`).
- Every view's use of a segmented control (grep `Segmented` in `packages/struct/viewer` and ui's params form).

**Items**, a commit at each, a test each that fails on the parent:

1. **The rule**: a segmented control fits few short options switched often, a mode the person flips (Interact |
   Select, Tracks | Text); otherwise a select, and a boolean a switch. Write it in ui's spec (and the viewer's where it
   names views), with a short table of each current use and its verdict. Proof: the table in the report.
2. **Applied in every view**: each use the rule rejects becomes a select or a switch (the params form's choice
   rendering too, by the rule: e.g. by option count and label length). Proof: jsdom tests per changed view; the
   layout check.
3. **No wrapping strips or swatch rows**: Selection's Color | Transparency | Glow | Material (a select, or a strip
   that fits by the rule), the swatch row laid out to fit (a grid that keeps whole rows, or fewer swatches with More);
   the layout check's `strip-wrap` rule catches a strip that wraps onto a line of its own (why it missed this one:
   find and fix). Proof: the rule's test against a wrapping strip; the layout check on Selection.
4. **Settings' row hover**: the Options button's icon registered (or replaced by a registered one) so its name never
   renders as text; the description cut by the row's truncation rule, never mid-word over the button. Proof: tests.
5. **Specs**: ui's (forms, segmented), the viewer's where views changed.

**How**:
- Headless first.
- The layout rules; `pnpm check:layout --filter struct-viewer-selection` and every story your changes touch (a short
  list in the report), never beside a test run.
- Nothing new in the plugin's minimal spec (+145.2 of +147 kB) or the app's start budget (4,914,000): measure.
- Code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/forms-2`. Touches ui's forms, segmented control and params form, the layout check's
rules, the viewer's views that use a segmented control, Settings' rows, their tests, specs and stories. Not the
Clipping section (CLIPPING-2, beside you): list its uses in your table and leave them to CLIPPING-2.

**Rules**:
- Headers: `@author David Sehnal <david.sehnal@gmail.com>`, year range to 2026.
- Hot files never staged: the lockfile, manifests, configs, the work folder, `.v6/`, `packages/struct/TODO.md`.
- Never `git stash`. No network. No browser pane. Leave nothing running; wait for any background work before ending
  your turn.

**Checks**: as EXPORT's brief (`briefs/export.md` › Checks).

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system.

**Report** (under 350 words): commits; the rule; the table of uses and verdicts; each item with its proof; why
`strip-wrap` missed Selection's strip; checks; the changelog text; what to look at in the pane (Selection's color
section at the panel's width, Export › Models, Settings' rows on hover).
