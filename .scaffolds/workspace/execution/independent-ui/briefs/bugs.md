# Lane BUGS: each bug found by reading, red first, then fixed

**Size**: normal. **Base**: the head the orchestrator gives, on `upstream/bugs`, in a worktree of its own.

**Goal**: the bugs the reports found by reading are either shown by a red test and fixed, or shown not to be there. The later
moves then keep the tests.

**Read first**: `reports/ui-a-shell-stage.md` section 3, `ui-b-commands.md` section 3, `ui-c-components.md` section 3,
`ui-d-apps-runtime.md` section 6; the `_spec` of each area.

**Items**, a commit each (test and fix together, the message naming what a person saw). Paths under `packages/ui/core/src/`:

1. The first tap on a compact tab shows the sheet (`shell/compact-view.tsx:147`).
2. A hidden strip placed again shows, and `place` says the truth (`shell/layout-move.ts:54`, `placements.ts:451`).
3. A preset's values reach a command without `params` (`commands/manager.ts:431`), and so does every way in.
4. A whole word outranks scattered letters: tiers, the score only within one (`commands/match.ts`, `query.ts:197`).
5. "Nothing found" is seen, not only spoken; a found group's count is its true one (`components/command-menu/find-mode.tsx`).
6. A route menu whose root goes leaves no key listener (`components/context-menu/menu-routes.ts:133`).
7. `aria-keyshortcuts` names the plus key `Plus` everywhere, by one function (`commands/keys.ts:138`, `command-button.tsx:88`).
8. The footer's second action works while the first is busy (`components/action-footer/action-footer.tsx:139`).
9. A toolbar's menu follows its button when that moves; a menu has a greatest width and its quiet text wraps.
10. An interval's drag is one step, as the slider's (`components/params/extra-controls.tsx:410`): **not here**, lane FIELDS.
11. The theme's accent in Seq\* in every theme, and a host's own accent (`packages/seq/core/src/render/tokens.ts:262`,
    `navigator.ts:299`, `navigator-square.ts:332`, `rail.ts:558`): read from the tokens where the others are; the wider work
    is lane THEME's.
12. A stylesheet's fonts measured right in a shadow root (`styles/measure.ts:24`).
13. Struct\*'s settings show the canvas's true background (today "0, 0, 0" on a white one).

**Checks**: the touched test files, then `check edit` for ui and seq. **Rules**: the loop, Always; `packages/ui/core/AGENTS.md`.
**Report**, under 300 words: each item red on what, fixed how, or not there; what in Struct\* or Seq\* looks different now.
