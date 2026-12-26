# Findings: slice-12

## Lanes and gates

| Lane or gate | Merged | Items | Failures | Polish | Left |
|---|---|---|---|---|---|

## Open items

- **failure**: after an undo removes the picked row, no key works until a click (seen twice in Struct\*, 2026-12-24). Done when: N70's test.
- **failure**: "i think that's missing a loading state" (the author, 2026-12-24, on Stream density). Done when: ACTIVITY, used by Struct\*.
- **failure**: "every action the user takes should have "instant feedback", even if takes longer" (the author, 2026-12-24): a rule of the
  design, D3. Done when: ACTIVITY's tests, and WAITING's walk over every control of Struct\*'s.
- **failure**: the scale is drawn with the canvas's font, "a mistake" (the author, 2026-12-24, with a picture of soft, outlined
  words and a bar of uneven ends). Done when: SCALE-BAR, looked at beside the canvas's at a pixel ratio of 1 and 2.
- **failure**: "zoom here is an action, but it looks same as text you can't interact with" (the author, 2026-12-24, on the lens);
  "this is a general pattern … actions should look like actions?" (the same day). Done when: N72.

## Questions for the next gate

The plan's, Gate 0.
