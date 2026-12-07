# slice-5: checks, words and adoption (2026-12-07)

## Asked

- Gate 0: "Yes, as recommended". The overnight run: "let's run this as an overnight run all the way towards finalize
  (dont merge foldback without my approval and i will also review in the morning)".
- The morning: "let's collect more feedback before we start the fixing", then fifteen items (Canvas settings too
  verbose, the background and transparency not reaching the canvas, the toolbar moving, menu aim missing in the
  toolbar, the export's saved row, an MP4 QuickTime would not open, the crop's even sides and Expand, a tree row that
  acts, the rail's icons), each decided ("as recommended, all five / and sort it"); "Start the first wave", "Start
  wave 2".
- GATE 1: "agreed, as recommended" (the words design). MOVES: "include the test fixtures in MOVES too".
- On the sizes: "Raise to fit" (MENUS), "Raise to +3" (STAGE). On the classic UI: "Classic as before".
- The fold-back: "ok with the foldback". Beside the slice: a model fix, "Give credit to @Addey34".
- GATE 2: "ok, i think we can accept and finalize this".

## Decided

- Gate 0 as recommended: nine questions; the overnight run's calls in the work folder's gaps, read by the authors.
- The words design agreed (GATE 1; `design/domain-words.md`): an app registers its glyphs and label words; the stage's
  stand-in in generic words; no app word in the package, its tests and stories included (the authors).
- A group switched by its boolean (`PD.Group`'s `switchedBy`) draws as one switch row; the classic UI as before.
- One menu level for the context menu and the toolbar; menu aim by the four corners; → opens, ← goes back; one look.
- An MP4 is H.264 unless another codec is chosen; past the browser's H.264 the WASM encoder; past its limit a refusal.
- Struct\*'s background reaches the canvas by one origin rule; checkers while transparent; `StructViewerSpec.canvas`;
  the effect order a reorder list; Storage lists the kept theme, with Forget.
- No lift of the stage's bottom row (covering the scale bar at a narrow stage is fine); the rail's hide button a panel
  icon.
- A video's crop even outward, an Expand, an Auto-crop fitting the whole animation.
- A tree row is data (its actions its buttons, menu, Enter, double-click, the inspector's footer); the Focus section's
  clicks pick only; Show all a link, the one exception; the console with the views, under More when narrow; the
  `command` icon for the command menu.
- The shell view's budget raised to +3 kB and the stage view's to +9 kB from the slice's start (the authors).
- The fold-back's B1–B4 merged into `_method/`, the instance's principles and AGENTS.

## Delivered

| Lane | What | Commits | Verified by |
|---|---|---|---|
| NAMES, NAMES-2 | a name holds its visible words, checked by axe; axe sees inside a clipped root in jsdom | `0cb2b028a`, `11ccdf1b7` | review; Struct\*'s probe |
| SHEETS | the test setup's sheets flattened for jsdom | `739f23ccf` | review |
| GRAMMAR | the selection grammar one table over every list; Shift+↑↓ in `Tree` and `VirtualList` | `11ec32065` | review and re-review; the browser case |
| PASSES | Struct\*'s page canvas draws its effects again; Canvas settings show what it draws | `a26a799af` | the inventory; review; played in the viewer |
| ADOPT | the Scene eyes a cascade; the views' marks; Molecular Surface's Size row | `16c5b46aa` | review and re-review |
| FIXES, FIXES-2-UI, FIXES-2-STRUCT | the orchestrator's look and the novice pass's bugs | `04479a147`, `8dbaf3dc2`, `27aa1efcf` | reviews; each bug reproduced first |
| EXT-EYES | the extensions' tests press the eyes by their names | `2ad59e77f` | the orchestrator's read |
| VIDEO | H.264 for MP4; the WASM fallback; the saved row | `0fe4191de` | review and re-review; an export opened by AVFoundation |
| FORMS-SWITCH | `switchedBy`; Illumination one row | `40d30f4b7` | review |
| MENUS | one menu level; the four-corner aim | `9687c8825` | review and re-review; 20 browser cases |
| STAGE | no lift; the rail's panel icon | `2467b41a5` | review |
| CANVAS | the background, the checkers, the spec's canvas, the reorder list, the kept theme | `55cc240db` | review and re-review |
| CROP | the even crop, Expand, an Auto-crop over the animation | `c2e4aaed9` | review, re-review, the last round read |
| MOVES | glyphs and label words registered by the app; every ui source, test and story generic | `8fe8d038b`, `705670f94` | review, re-review, the orchestrator's search |
| ROWS | a tree row is data; the console's place; the command icon | `2ce268d92` | review and re-review |
| the fold-back | B1–B4 | `7b14416a4` | the method's checks |
| a model fix | a CIF core file's `P-1` keeps its inversion (@Addey34) | `5949dbf0e` | its test, failing without it |

Quick lane 11 239, medium lane 1091, perf 28, type check, lint, format, styles, workspace and the method's checks green
on the merged tree. Sizes: the shell view 271.3 kB (291; 271.0 at the start), the stage view 214.0 kB (225; 210.0),
commands alone 190.2 kB (193), headless models 217.4 kB (220). Struct\*'s plugin size row `engine, default` 1402.2
against 1393 kB, failing since origin/master's merge, not this slice's.

## Learned

- A check went blind where two green merges met (axe inside the shell's root after SHEETS and NAMES): B1, a check
  proves it can see, merged.
- A main-line merge made an app's effects opt-in and no check saw the canvas drawing without them: B2, a merge from
  the main line read for composition and played, merged.
- A re-review found two of four calls not built behind green checks: B3, the calls named one by one, merged and run
  for every lane of stage 3.
- A design no one agreed stopped a third of the overnight run: B4, an unattended run plans its design gates, merged.
- A search's word list was the blind spot of two of MOVES' rounds: the words left were the kinds its list lacked.
- The extensions' tests went red unseen after a rename: the merge checks now run `packages/extensions`.
- Fold-back: proposed (foldback.md); merged by the authors.

## Left open

- Carried to slice-6: `scene-tree.ts`'s split (856 lines); B1's canaries; the scene tests' shared `rowsUnder`; CROP's
  two nits; CANVAS's in-flight undo residual; two order-dependent flakes (`toolbar-menu.test`, `numbering.test`);
  the authors' open questions (Shift+Home/End, a select's focus on open, the key captions, a partly hidden parent's
  eye, an eye's name and `aria-pressed`, the inspector header's eye, the screen-effects extension in Struct\*).
- Outside this slice, failing in the instance's checks: `principles-ids` (two citations in slice-2's closed record)
  and `paths-check` (another scaffold's briefs naming one machine's paths).
- The next session picks up at slice-6's plan.

## Self-check

- Claim: B1–B4 make the loop truer to what was built. Integrated: two integration bugs become a canary rule and a
  merge step; the calls a review round makes are verified; an unattended run plans its gates. Standing tension: the
  canaries are a rule before they are code, and the authors' use remains the net for what no check plants.
