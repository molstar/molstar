# Findings: slice-3

| Lane or gate | Merged | Model | Items | Bug | Missing design | Look | Who looked | Notes |
|---|---|---|---|---|---|---|---|---|
| SELECTION | 2026-12-06 (`80180607a`) | strong (Opus) | 1 ✓ `ListSelection` over a port (10 tests, the module missing on the parent); 2 ✓ `fromPointer`, `fromKey` by the platform's Mod, a text field's keys untaken (a private copy of the keymap's rule until KEYS exports it); 3 ✓ `PickPath` (`widen`, `narrow`, `auto`); 4 ✓ `list-selection.quick.ts`: extend over 100k rows one `set`, 800 044 B a step (the array it passes); 5 ✓ the `selection/` spec | 4 confirmed by the review (a Mac's ⌃ with Shift or ⌘ still picked; an unknown level accepted; `at: NaN` threw; `all()` passed the app's array) + 2 of its 3 plausible real (key repeat and taken Escapes; a hidden row anchored) | 0 | 0 | the review (Opus) | Shift+Mod replaces with the range, as designed (Finder's add not taken), now in the spec; `./selection/_test/*` export added at the merge |
