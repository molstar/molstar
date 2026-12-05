# Lane QA-LAYOUT: layout rules, checked in Chrome, and the shared fixes

**Model**: strong (rules for every view, a check that finds their breaks, the fixes in shared patterns). **Base**:
`struct-viewer` (`git reset --hard struct-viewer` first, then `git log --oneline -1` shows the head commit your launch
names, or a later one; stop otherwise). Branch `struct/qa-layout`. Beside you: QA-FIDELITY (the plugin's load
commands, Home's wells, the stories' security).

**Why**: the author's looks, 2026-11-26, at the Selection panel ("broken UI on all (paddings, overflows, ...)", "show as
also broken", "seems like we need better rules for these in general"): bodies flush to a card's edge under padded
headers, forms indented apart from their labels, strips cutting their last option ("Molecular surfa…", "Ga…", "Plane"),
a menu row's description painted over its label. jsdom has no layout, so every lane's tests passed.
[loop.md](../loop.md) › Layout is checked; [fixes.md](../fixes.md).

**Read first**: `.scaffolds/struct/design/visual-language.md` (spacing, rows, density, surfaces) and the viewer's
`_lint/visual-language.mjs`; `@molstar/ui`'s styles spec and tokens, `Section`/`Expandable`, `ViewStack`, `Segmented`,
`Swatches`, `Choices`, `ViewRow`, the params form, the command menu's rows, `PinnedHeader`; LAYERS' merged strip inset
(`strip-inset.test.tsx`); `scripts/visual-tests.mjs` (Playwright, how it serves and drives a page) and
`smoke/browser/`; the Storybook's `index.json` (every `struct-viewer-*` story).

**Items**, a commit at each:

1. **The rules**, in the visual-language spec (and ui's styles spec where they are ui's), each a rule and its reason:
   one inset for a card's header, body, strips, swatches, forms and footer (left edges on one line); a label column
   and its control column shared by a section's rows; a strip that does not fit wraps to a second row (or is a
   select past N options: decide one); a label never shrinks below its words, a description ellipsises with the full
   text in its title; nothing past its container (no horizontal overflow in a panel, a card, a menu, the stage's
   overlays); touch targets and minimum widths at phone width. Proof: the sections.
2. **The check**: a Playwright script (`packages/struct/viewer/_layout/` or beside `scripts/visual-tests.mjs`; a heavy
   test or its own `pnpm` script, never the quick lane) that opens every `struct-viewer-*` story at 1280 and 390 px
   wide, light and dark, expands every section and fold it can, and fails on: an element whose content overflows it
   without `text-overflow: ellipsis` (clipped text), a child's box past its container's (beyond a tolerance), the left
   edges of a section's parts off its inset, a label narrower than its text, overlapping siblings in a row. It names
   the story, the width, the element (a stable selector) and the rule. Proof: the script run on the base lists the
   author's cases (Show as's and Measure's strips, Make a component's "Nothing selected", the menu rows' descriptions);
   a fixture page per rule that it catches and one it passes.
3. **The fixes, as shared patterns**: every break the check finds fixed in the `@molstar/ui` pattern it comes from,
   never per view; Styles' layers in the command menu adopt ui's `LayerList` (LAYERS' row, as its report said: a
   `LayerListModel` over the items, the four commands); a view-only break fixed in its view with the rule it broke named in the commit. Proof: the check
   green over every story at both widths and themes; the list of what was fixed where in your report.
4. **The gate**: the check's command added to the slice's Checks (name it in your report: the orchestrator adds it to
   loop.md), with its run time.

**How**: real layout in Chrome headless (Playwright, already in the repository), no browser pane; the Storybook built
once (`storybook build` to your own temporary folder) and served locally; never the network (the stories' fixtures);
minimal code; code and specs cite spec sections, never `.scaffolds` design files.

**Where**: a worktree on `struct/qa-layout`. Touches the visual-language spec (`.scaffolds/struct/design/visual-language.md`
for the rules is the design: amend it), ui's styles and components, the viewer's views' CSS, the new check and its
fixtures. Out of scope: the plugin's load commands and Home's wells (QA-FIDELITY). Headers: the repository's rule
(`@author` of the git user, year range to 2026). Hot files never staged: the lockfile, manifests, configs, the work
folder, `.v6/`, `packages/struct/TODO.md`; a new script or dependency goes into your report for the orchestrator. Never
`git stash`. Write only in your worktree and your own temporary space. Never touch the network. Don't use the browser
pane.

**Checks**, each its own command from your worktree's root, green only on exit 0 with a non-zero test count; every
test run filtered and always with
`--exclude '**/*particle*/**' --exclude '**/*particle*' --exclude 'packages/prism/**'`:
`pnpm test:unit packages/struct packages/ui apps/struct-viewer <excludes>` (three times, one shuffled); `npx tsc -b`;
`npx tsc -p packages/struct/storybook/tsconfig.json`; `pnpm lint`; `pnpm format:check`; `node scripts/workspace/check.mjs`;
`node packages/ui/_measure/sizes.mjs`; `node packages/struct/_measure/sizes.mjs`; `pnpm -C apps/struct-viewer build`;
the scaffold's citation check; the new layout check, green.

**Stop when** the checks are green, or the same check failed twice after a fix, or a step is refused by the permission
system (report the action and why; don't work around it), or a rule needs the author's word (a look the design leaves
open: report the choice with the options).

**Report** (under 600 words): commits; the rules; the check (command, what it catches, run time, its findings on the
base, by story and rule); what was fixed where; checks with exit codes and counts; the changelog text; what to look at
in the pane (stories at narrow width).
