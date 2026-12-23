# Lane SEQOWN: Seq\*'s own small faults

**Size**: normal. **Base**: the head the orchestrator gives, on `upstream/seqown`, in a worktree of its own.

**Goal**: what a person reads in Seq\* is legible and true: labels clear of their ticks, things called by their names, ids whole.

**Read first**: `reports/ui-d-apps-runtime.md` section 4; `packages/seq/AGENTS.md`, `TODO.md` and the `_spec` of ruler, rings,
accessibility and header menus; the base's pictures (`seq-ring*`, `struct-export`, `struct-large-band`).

**Items**, a commit each, a red test first and a picture before and after:

1. **A ring's labels keep clear of its ticks** (`core/src/render/ruler.ts`, `drawTicks`): laid as on a line, then bent; an upright
   label is pushed out along its angle by its own box. At every size the ring is drawn, small ones first.
2. **The last label of a straight ruler** does not run into the tick beside it or what lies over its end ("REA" over the last
   tick and under the fold button in Struct\*'s band, `struct-export`).
3. **A selection on a derived sequence is said by its name**, not its id (`core/src/render/accessibility.ts:43`), wherever else
   that id is shown to a person too.
4. **A header's menu says what it is about** (`viewer/src/header-entries.ts:233`, `header-menu-dom.ts:45`): the row's name as the
   menu's title, as `openContextMenu` takes it; the track menus likewise.
5. **A ribbon's card shows whole numbers whole** (`ext-rondo/src/words.ts:41`): 12345678 is not 12350000; measured fractions stay
   at 4 digits. Any other place in Seq\* that shortens a whole number a person may read as an id.

**Files**: yours `packages/seq/**`. Not yours: `packages/ui`, `packages/struct`, the hot files of `loop.md`.
**Checks**: the touched tests, `check edit` for seq; the pictures of Seq\*'s stories and Struct\*'s bands compared, each
difference one of these. **Rules**: the loop, Always.
**Report**, under 250 words: items with proof, each picture that differs and why, the changelog text.
