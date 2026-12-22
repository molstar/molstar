# Findings: independent-ui

## Lanes and gates

| Lane or gate | Merged | Items | Failures | Polish | Left |
|---|---|---|---|---|---|
| SCAF | 2026-12-22 (`8a723696d`) | 1 ✓ planted cases, self-checks; 2 ✓; 3 ✓ test types; 4 ✓; 5 ✓ | 1: a gate's tick said less than the gate asked; its evidence found in CI and written | 0 | struct slices 5 to 9 exempt by name: closed without a fold-back |
| PICS | 2026-12-22 (outside the repository) | 1 ✓ 2 ✓ 89 pictures; 3 ✓ two runs equal but one named scale-bar pixel, a planted pixel caught; 4 ✓; 5 ✓ | 0 | 0 | what looks wrong on the base, below; WebGPU and network loads not pictured |

## Open items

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

## Questions for the next gate
