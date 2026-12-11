# Lane TIMELINE: a timed row for several clocks

**Model**: strong. Branch `ui7/timeline`. Beside you: MOVE (`components/tree/`, `components/legend/`'s eyes); you
never edit their files.

**Why**: components design C18: one track for every clock's events, lanes under it aligned with the scrubber.

**Read first**: `.scaffolds/ui/design/components.md` C3, C18 and the Defaults; `components/playback/_spec/README.md`;
the code: `components/playback/timeline-row.tsx`, `timeline-model.ts`, `playback.tsx`, `clock.ts`, their tests and
stories; who composes `TimelineRow` (search Struct\*, Seq\*, extensions).

**You own**: `components/playback/` (timeline row, model, css, spec, tests, stories).

**Items**, a commit each (a test of the row as it stands first):

1. **Marks** (`marks?: ReadonlyState<readonly { at; label; glyph? }[]>`): 6 px ticks on the scrubber's track, each a
   button (in the tab order after the scrubber? say and test: one tab stop for the marks group with arrows), its words
   in the tip; a press seeks to `at`.
2. **`format` as a state**: the readout follows it.
3. **Lanes** (`lanes?`): rows of spans (bars) and instants (ticks) under the row, aligned with the scrubber's left and
   right edges, grouped as a tree; a folded group is one lane of its children's marks with a count at its end; names
   where they fit, the rest in the tip; one playhead (1 px, the accent) across every lane; lanes 16 px.
4. **`columns?: 'own' | 'host'`**: with `host` the row's parts are placed on the host's grid columns (names column, the
   track, the readout and controls) via `display: contents` or subgrid: say which and why.
5. **Spec**: playback spec § 3 bold lead "Timeline rows" gains the rules (marks, lanes, format state, columns).
6. **Stories**: `Components/Playback/Clocks` (three clocks' marks, lanes in two groups, a folded group, the readout
   switched), axe clean. Composition sites unchanged in behaviour (their tests).
