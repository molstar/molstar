# slice-6: canaries and the open questions (2026-12-07)

## Asked

- "ok, this slice 6 is last for now right?"; Gate 0: "as recommended, start slice 6".
- At GATE 1, on the range's count: "Yes, add it" (one announcer). On the sizes: "Raise to +2", "Raise to +2.5",
  "Raise to +3".
- GATE 1's look, in Struct\*'s viewer: the selection's "16 residues" should say where; Clear selection's "X" reads as
  close; v5's selection queries are gone ("maybe "Query" (or Queries) menu? and it opens up the command menu?").
  Decided: "Ranges, then count", `square-dashed-x`.
- "Accept and finalize"; the fold-back: "Yes, as recommended".

## Decided

- Gate 0 as recommended: the three lanes together; Shift+Home/End range to the ends; a select opens on its current
  option, typing into its search; a key caption a hint, the control named by its action; a partly hidden parent's eye
  in two states, its line "some hidden"; an eye's constant name with `aria-pressed`; the inspector header's eye reads
  its row; the screen-effects extension filed for Struct\*'s authors; the views' budgets +1 kB.
- One announcer in `@molstar/ui` (`announce`), in the topmost live modal else the body; a range's count said.
- The rail corner keeps "Search commands" (Gate 0's example "Commands"; the button shows no words).
- The selection's words: the ranges, then the count; Clear selection `square-dashed-x`; v5's queries in the command
  menu's Select group, opened by Queries in the Selection tab's header.
- The shell view's budget raised to +3 kB from 271.3 kB (three raises, each the authors').
- The fold-back's B1–B3 merged into `_method/` and the instance's AGENTS.

## Delivered

| Lane | What | Commits | Verified by |
|---|---|---|---|
| CANARIES | every shared check with its canary (axe in the shell and Struct\*'s viewer, the allocation guard's verdict, the sheets' parse); the shell's axe test under its styles | `5128f02b8` | review; each canary blinded by hand |
| RESIDUE | the scene tree's picking split out; one `rowsUnder`; the saved line's cut; the story model typed; the effect order's sends in order; two flakes | `946861c72` | review |
| QUESTIONS | Gate 0's answers 2–7 | `7c676bfe2` | review and re-review |
| ANNOUNCE | one announcer; the parts' regions on it (Seq\*'s too); a range's count said | `cb3ae2a59` | review and re-review |
| FIXES | the selection says where; the clear icon; the queries back | `2ecc98085` | review and re-review |
| the fold-back | B1–B3 | `bd079419f` | the method's checks |

Quick lane 11 320, medium lane 1092, perf 30, type check, lint, format, styles, workspace and the method's checks green
on the merged tree. Sizes: the shell view 274.0 kB (291; 271.3 at the start, +3 budget), the stage view 214.7 kB
(225; 214.0), commands alone 190.2 kB (193), headless models 217.4 kB (220). Struct\*'s plugin size row
`engine, default` 1402.2 against 1393 kB, failing since origin/master's merge, not this slice's.

## Learned

- A merge conflict hidden by a filtered output let the checks run on an unmerged tree: B1, a merge's result read
  first, merged.
- Three budget raises asked after the code: B2, a size estimated in the brief, merged.
- Two flakes found their causes by a seeded shuffle: B3, a flake reproduced by order first, merged.
- The re-reviews found twelve of the orchestrator's calls partly built behind green checks: slice-5's B3 held.
- Fold-back: proposed (foldback.md); merged by the authors.

## Left open

- Small, from FIXES' re-review: the hover's count of a residue with two variants against the bar's; a keyword name
  with no usable character logged as taken; a residue query enabled for a chain an assembly leaves out; the
  selection's words not redrawn when the numbering config changes.
- The announcer's modal rule follows VoiceOver's known pruning; no real screen reader was run.
- The scene tests' `rowsUnder` copied in two extensions (no published test export for one helper).
- No next slice is planned: the authors called slice-6 the last for now.

## Self-check

- Claim: B1–B3 make the loop truer to what was built. Integrated: a merge read before checks; budget questions before
  code; flake fixes reproduced. Standing tension: the authors' look remains the net for what no estimate foresees.
