# Gate 1: the models' API, read against M2, M5 and K1–K3

SELECTION (`80180607a`) and KEYS (`a7c58cb6b`) are merged on `ui/scaffold`, each reviewed by a second agent before its
merge; every confirmed finding and every plausible one found real was fixed with a test (SELECTION 6, KEYS 7). Read the
API below against `design/menus-and-selection.md` M2 and M5 and `design/keys.md`; each question has a recommendation.

## What was built

| Design | API | Where |
|---|---|---|
| M2 | `ListSelection<K>({ port, rows, selectOne? })`: `anchor`, `click`, `toggle`, `extend`, `all`, `escape()` (false when already empty), `fromPointer(e, key, mac?)`, `fromKey(e, mac?)`; `SelectionPort<K>` | `selection/list-selection.ts` |
| M5 | `PickPath<L>({ levels, level?, auto? })`: `steps`, `at`, `level`, `pick(steps, { at?, metric? })`, `clear`, `widen`, `narrow` (false at the ends), `canWiden`, `canNarrow` | `selection/pick-path.ts` |
| K1 | `manager.contexts` (`KeyContexts`: `enter(id)` → leave, `active`, `register`, `contextTitle`); a command's `context` and `yields`; conflicts, shadows and key areas by context; Help's one row a key (`KeysModel.inContexts`) | `commands/contexts.ts`, `keymap.ts`, `keys-model.ts`, `help-view.tsx` |
| K2 | `escapeLadder(root, rungs, options)`, `EscapeRung` (`id`, `active`, `run`, `title?`, `unfocused?`); the shell's Escape a ladder: a view over the content, Expand, a maximized pane (the order as before) | `commands/escape.ts`, the shell's view |
| K3 | `parseChord(id)`, `fieldKeepsChord(e)`; `typesText`, `editsText` in `commands/keys` | `commands/keys.ts` |

Play: Storybook › Commands/Keys (two contexts sharing Space, a command that yields, Help's row, a ladder of three
rungs lighting the rung run). The keys mock is deleted; its six cases have their built equivalents.

## Questions

1. **What the design did not name, added by the lanes** (from the reviews): `escape()` also forgets the anchor; a
   Mac's ⌃-press (with any other modifier) is left to the context menu; a non-primary button, a key repeat, an IME's key
   and a key another handler took are never taken; a Shift on a row not shown changes nothing. `PickPath`: an unknown
   starting level is refused, an `auto` result outside the levels ignored, an integer `at` clamped into the path, a
   non-integer refused. **Recommended**: keep all; M2 and M5 gain them.
2. **Shift+Mod-click replaces the selection with the range** (as M2 and the mock; Finder and Explorer add the range to
   what is selected). **Recommended**: as designed; the spec already says Finder's add is not taken.
3. **Escape with the focus on the page** (slice-2's carried item): it reaches only the shell the person last pressed or
   focused, never one after a press on the host page; a press on the stage's canvas leaves it to the app (so Struct\*'s
   viewer keeps its tool first until it moves onto the ladder; a test in its viewer pins it). **Recommended**: as built;
   K2 and shell D4 gain the rule.
4. **A text field keeps its editing chords** (K3): exactly undo, redo, select all, copy, cut and paste (Mod+Y not on a
   Mac); ⌘Z in a field no longer runs a command, a `<select>` keeps none (⌘Z there undoes). No caller depended on the
   old behaviour (Struct\* filters those chords itself). **Recommended**: as built.
5. **Resolution within a rank**: a context's command that cannot run holds its rank, but another of its context that
   can run takes the key; a scoped or global command always hands on (as before), so `yields` concerns context commands
   only. **Recommended**: as built; K1 says so.
6. **Help**: a context's command is folded under a global row by the shared key only (its other keys keep their own
   row, and none of the global's other keys is implied in the context); a key no global command has is listed once,
   under the first context's command, with the others beside it. **Recommended**: as built.
7. **The size**: `headless models` 217.1 kB against 214 and `commands alone` 189.8 kB against 188: K1–K3's API (+4.8 kB:
   contexts, the ladder 1.7 kB, the keymap and Help by context) in the public commands entry the measure imports whole.
   Nothing found wasted; the lane's brief had not asked for `size` (an orchestrator's gap, B5). **Recommended**: re-set
   both at the measured size plus about 3 kB (220 kB and 193 kB), the reason in the plan's Measurements; the
   re-set at the first drawing lane (Gate 0 question 7) stands, and every later brief runs `size`.

## Answered

2026-12-06, the authors: "Yes, as recommended". All seven as recommended: M2 and M5 gain the lanes' rules (questions 1,
2); K2 and shell D4 gain the page's Escape (3); K2 the field's chords (4); K1 the rank rule and Help's fold (5, 6);
the size bounds re-set at 220 kB and 193 kB, every later brief running `size` (7).

## Then

MENUS, LISTS and BAR together (their briefs after the answers).
