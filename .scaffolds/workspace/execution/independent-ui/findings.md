# Findings: independent-ui

## Lanes and gates

| Lane or gate | Merged | Items | Failures | Polish | Left |
|---|---|---|---|---|---|
| SCAF | 2026-12-22 (`8a723696d`) | 1 ✓ planted cases, self-checks; 2 ✓; 3 ✓ test types; 4 ✓; 5 ✓ | 1: a gate's tick said less than the gate asked; its evidence found in CI and written | 0 | struct slices 5 to 9 exempt by name: closed without a fold-back |

## Open items

- **failure**: the nightly heavy tests fail on the main line at `e6918d9ee`, before this work. Done when: the close's heavy
  lane is compared with the base's failures, so ours are told from those.

## Questions for the next gate
