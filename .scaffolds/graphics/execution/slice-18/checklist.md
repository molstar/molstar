# Checklist: slice-18

<!-- Before stage 1 -->
- [x] The dark line where atoms meet, in the trace's march (`slice-17`), and the dark facets of coarse meshes
      (`8c06c7180`)
- [x] GATE 0: questions 1–4 answered (the author: "Your pick")

<!-- Stage 1: each light by its own rays -->
- [x] LIGHTS: the ambient light's part in the shaded input; the lights by shadow rays; both backends, with tests
      (`8c06c7180`)
- [x] Several lights, timed: all traced, none picked
- [x] Emission counted once, if the author says so: not said, carried to `packages/graphics/TODO.md` as undecided
- [x] The default, by pictures turning and at rest: on (`8c06c7180`; the author: "Switch on")
- [x] Asked for by the author after it ("both, reflected light first"): reflected light, where a bounced ray starts
      (`069341bf4`)
- [x] MARCH, asked for with it: rays looked at where they may hit something (`TraceRanges`); both backends, with tests
      (`069341bf4`)
- [x] One review, with `slice-17`'s, by agents that did not write it: its findings verified and listed
- [x] The failures it found, fixed (`ade0dc811`; the author: "fix all six", `slice-17`'s among them)
- [x] GATE 1: what of stages 2 to 4: none, as recommended (the author: "close slice-17 and slice-18")

<!-- Last stage -->
- [x] GATE: last (the author: the same)
- [x] FINALIZE: the open items to `packages/graphics/TODO.md`; the fold-back; the record; `state.md`'s closing line
