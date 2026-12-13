# seventh-slice: a host's own objects (2026-12-10 to 2026-12-10)

## Asked

- The coordinating session, from the author's needs: implement Seq\*'s seventh slice by its scaffold (LINK, FOLD,
  BESIDE), language to `0.12.0`, stop at GATE 2 for the author's look; never push, never open a PR.
- Gate 0 answered by the author: every question "as recommended", no mocks; the size targets raised ("we can just
  increase the limit").
- The coordinating session, agreed by the author: move `under` onto core's `isUnder` once core's slice-4 is merged.
- At GATE 2, the author on BESIDE: "about beside: are we drawing this all on the same canvas? wouldn't it make more
  sense to just have two views that are synced by the app layer?"; then "the idea was that the ring will be the genome
  view, and the tracks could be a particular sequence etc. and the whole seq* thing is composable anyway and everything
  has address, etc.. so app-level syncing was the default".
- "Fix them here" (the small ring's two gaps); "as recommended on all four" (GATE 2's questions); "Yes, continue";
  "maybe the lesson is more generic?" (B1); "As recommended" (the fold-back).

## Decided

- `section.folded`, not Gate 0's `section.collapsed`: the language already had `section.collapsed` (the intron pieces);
  as recommended, the coordinating session's word (the plan's Re-plan); core › Versions, Track groups.
- BESIDE cut and reverted at GATE 2: a ring and a region are two views the application lays out and links; the draft
  had read the ring as the region's navigator. Layouts' amendment removed; the plan's Re-plan, the inventory's S7.
- GATE 2, as recommended: the sizes past the slice's deltas accepted (every target met); the folded line's height is
  `section.line`; `input.ts` split (its geometry in `input-geometry.ts`); `section.folded` kept.
- The fold-back, as recommended (B1 made generic first): `foldback.md`'s decision line.
- An open section a reader can fold draws its header line, ▾ and its name (the fold-back's question).

## Delivered

| Lane | What | Commits | Verified by |
|---|---|---|---|
| GATE 1 | the drafts into structure-syncing, track-groups and layouts; the features rows | `f37cd0894`, `0266ce535` | the scaffold checks |
| LINK | `linkHost<T>`, `HostSide`, `HostMap`; `linkStructure` on it (`structureMap`); Features › Host link | `54c6b2e62` | the structure link's tests unchanged; `link-host.test.ts`; the link's hover 11,538 B a step (11,539 before); the look (visible), Struct\*'s panel on 1TQN both ways |
| FOLD | `section.folded` (`0.12.0`), the folded line, the fold as session state; Features › Folded sections | `bec552d99` | `section-line.test.ts`, `section-fold.test.ts`; the look: the chevron, the menu's Fold, ↓ ← Enter |
| BESIDE | a ring beside its region; built, fixed once, cut | `829febadc`, `46fe65dd5`; reverted `f6e08ce05`, `27e7ec481` | the author's look |
| FIXES | `under` onto `isUnder`; a ring with no window takes no rim room; `genome()`'s `height` and `labels`; Enter's title | `03b508108`, `508a5e6f1`, `816178493`, `16f2d2292` | `rings-small.test.ts` (failing on the parent); the lang tests unchanged |
| GATE 2 | `section.line`; `input.ts` split | `198b8273e` | `file-size.ts` ok; the checks |
| FOLD-2 | an open section's header line (▾, its name); one name for a section's words | `4331d5de4` | `section-line.test.ts`, `section-fold.test.ts` (failing on the parent); the look (visible): ▾ folds Beta |
| Fold-back | the method's plan and loop templates; the manifest's §compose-at-the-application | `7e3c4754d` | `merge-gate.ts`, `principles-ids.ts` |

Sizes at the close against the start: reading 336.4 → 336.8 kB, headless 1,069.2 → 1,073.4, default 1,731.7 →
1,738.8, minimal 1,257.4 → 1,263.7 (targets 348, 1,100, 1,790, 1,300; core slice-4's merge included).

## Learned

- An application's need is composed at the application first; only the residue is the base's (B1): the manifest's
  §compose-at-the-application, `_method/plan.md` Gate 0; proposed upstream as a `_core/patterns/` pattern.
- A look in a hidden pane logged a false finding (the legend's late row): the look reads and shows the pane first (B2,
  `_method/loop.md`).
- A draft's field names checked against the language before Gate 0 (B3), a new placement tested on what it draws (B4),
  a slice's size deltas estimates under the targets (B5): `_method/plan.md`, `_method/loop.md`.
- The fold-back's decision: merged, "As recommended".

## Left open

- The values that follow a host's signal in place (S6) and the region-read fixtures at a genome's scale (S4):
  `packages/seq/TODO.md`.
- The upstream proposal of the application-composition pattern: the manifest line stays until a re-sync takes it.
- The lane worktrees of LINK, FOLD, BESIDE and FOLD-2 are merged or reverted; their folders may remain locked by the
  harness and go with it.
- Next: the next plan, not yet written; it starts from the TODO's lines above and the after-v1 draft.

## Self-check

The claim "B1–B5 make the loop truer to what was built" was checked in `foldback.md`'s Self-check: integrated, with one
standing tension carried (a gate answered in bulk still passes a misread; B1 asks for the composition written out, not
a yes or no).
