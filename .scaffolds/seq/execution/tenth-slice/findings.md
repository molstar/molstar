# Findings: the tenth slice

## Lanes and gates

| Lane or gate | Merged | Items | Failures | Polish | Left |
|---|---|---|---|---|---|

## Open items

- **failure**: a focus cleared leaves the sequence zoomed (the author, 2026-12-24: "clearing the focus doesn't zoom the seq view
  back"). The host link cannot say a focus ended (`viewer/src/link-host.ts:46`). Done when: BACK's test, and the use in the app.
- **failure**: the way back is only a double-click on the rail (the author: "currently you have to double-click the rail to go
  back"). Done when: a novice finds it.
- **polish**: a track whose data are on the way says nothing (`packages/seq/TODO.md`, known). Stays there.

- **failure**: a linear section of a circular sequence whose window passes the origin draws no ruler or letters past it (`core/src/render/axis.ts:244`), and
  its letters past the origin are never read (`layer-data.ts:166`, called from `letters.ts:354`). Seen on the plasmid's lens. Done when: a test over the origin.
- **measured** ([the mock's notes](reviews/lens-mock.md)): a second viewer that shares nothing: made in under 1 ms, its first picture in 2 to 5, 0.5 ms a frame of
  script while it follows, the same at 137 and 35,000 residues. Drawing on the GPU is not counted, and the pointer was a script's.

## Questions for the next gate

The plan's, Gate 0.
