# Findings: independent-ui

## Lanes and gates

| Lane or gate | Merged | Items | Failures | Polish | Left |
|---|---|---|---|---|---|
| SCAF | 2026-12-22 (`8a723696d`) | 1 ✓ planted cases, self-checks; 2 ✓; 3 ✓ test types; 4 ✓; 5 ✓ | 1: a gate's tick said less than the gate asked; its evidence found in CI and written | 0 | struct slices 5 to 9 exempt by name: closed without a fold-back |
| PICS | 2026-12-22 (outside the repository) | 1 ✓ 2 ✓ 89 pictures; 3 ✓ two runs equal but one named scale-bar pixel, a planted pixel caught; 4 ✓; 5 ✓ | 0 | 0 | what looks wrong on the base, below; WebGPU and network loads not pictured |
| IDS | 2026-12-22 (`1a1d4772c`) | 1 ✓ 14 red id tests, one spec over every open door; 2 ✓ 3 red, 300,000 numbers 4.2 → 88.7 ms only with a long run of digits; 3 ✓ conformance over each codec; 4 ✓ | 5, by the review: ids rounded in a union's column, a list mixing short and long, 400 digits read as Infinity, a numbering named by digits, a helper written four times; all red, then fixed | 0 | `uint64` in Seq\* files refused until a source needs it; small ids of such a column are text in a rule |

## Open items

- **failure**: types of Seq\*'s tests and stories: 2 from IDS (a cell read may be a bigint: `examples/src/_test/consumer/read.ts`,
  `nightingale-adapter.ts`) and 69 older ones over core, examples, ext-rondo and storybook, hidden since the check stopped at
  the first project. Done when: `check merge --only types` is green for seq (IDS).

- **failure**: the review of IDS's fix round: a union's check doubles its work a nesting level, walks plain lists twice and
  still rounds one record; a short id in a list with long ones matches nothing (`(item :cell 5)`). A rule for each given to
  the lane (what rounds least wins, counted where it rounds; an integer operand meets text by its digits). Done when: its
  red tests pass and it is merged again.

- **failure**: the nightly heavy tests fail on the main line at `e6918d9ee`, before this work. Done when: the close's heavy
  lane is compared with the base's failures, so ours are told from those.

- **failure**: size bounds already red on the base: ui's headless models and commands alone, struct's engine default and
  plugin minimal. Done when: DOORS and CMD bring them under, or a bound is raised with its cause.
- Seen on the base's pictures, each for the lane named; done when its after picture is right:
  - **failure**: settings show the background as "0, 0, 0" on a white canvas (BUGS).
  - **failure**: a log row's details run into "Retry"; a text band's bar covers the last letter; the command menu's last row
    is cut (FIND, TEXT).
  - **failure**: tab labels run together at 390 px (SHELL); the selection bar covers the scale bar (TOOLS).
  - **failure**: "REA" overlaps the ruler's last tick and the fold button (SEQOWN).
  - **failure**: Seq\*'s canvas stays light in blue and contrast; Struct\*'s band and toolbar keep a blue accent in contrast
    (BUGS 11, THEME).
- **failure**: a ribbon's card shows a whole number to 4 digits, so an id `12345678` reads 12350000
  (`packages/seq/ext-rondo/src/words.ts:41`), before this work. Done when: whole numbers are whole there (SEQOWN).

## Questions for the next gate
