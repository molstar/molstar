# Review: slice-6's Gate 1

The author's look at stage 1 merged (TESTS, PATTERNS-2, SCENE-FORMS, TESTS-2, SEQUENCE-2, PLAYBACK; `4de3deab8`). The
author, 2026-12-01: "collect it, there will be more". Collected first; once the look is done, every entry gets a
category and a decision: **here** (a Gate 1 fix lane) or **later** (a later stage or slice-7).

Entries as `feedback.md` › How to add an entry:
`- <where> — saw: <what> — expected: <what> — <blocker | major | minor | polish> [— <screenshot>] — decision: <here | later | open>`

## Entries

### Scene

- Scene › Extras › Unit cell, the inspector — saw: a second "Unit cell ▾" fold under the header row "Unit cell I 2 2 2",
  its properties inside it ("why does the unit cell get a 2nd sub-menu?") — expected: the properties right under the
  header; the cause: `OtherInspector` (`views/scene/scene-other-rows.tsx` ~495) wraps every other row's body in an
  `Expandable` titled with the row's label (the tree row's fold, `rows.fold`), so every extension's row shows it too;
  the fold stays on the tree row's inline body only — minor — decision: open
