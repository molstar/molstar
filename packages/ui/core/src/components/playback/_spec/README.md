# Playback: the specification

`components/playback/`: generic playback controls over small DOM-free models. A model says what it knows; a row shows
only what that allows. Code comments cite its sections (`playback §2`). No app's names: what is stepped or played (a
story's scenes, a recording's frames, a spin) is the app's.

| File                 | What                                                                                                                                          |
| -------------------- | --------------------------------------------------------------------------------------------------------------------------------------------- |
| `stepper-model.ts`   | `StepperModel` (interface), `Stepper` (reference), `headingRepeatsTitle`, `withoutTitle` (§1–3)                                               |
| `timeline-model.ts`  | `TimelineModel`, `timelineKind`, what a row shows and says, `TimelineMark`, `TimelineLane`, `Timeline`, `Durationless` (§1–3)                 |
| `clock.ts`           | `PlaybackClock`, `TimerClock`: the reference models' ticks (§2)                                                                               |
| `labels.ts`          | `PlaybackLabels`, `DefaultPlaybackLabels`, `formatElapsed`: every word the views say (§3)                                                     |
| `playback-deck.tsx`  | `PlaybackDeck`, and a row's leading icon (`Lead`) (§3)                                                                                        |
| `playback-parts.tsx` | `MuteButton`, and what the views share (`PlayButton`, the labels) (§3): no sheet, so the bar brings none of the rows'                         |
| `stepper.tsx`        | `StepperRow`, `StepperBar` (a card's too), `MaxDots` (§3)                                                                                     |
| `step-card.tsx`      | `StepCard` (§4): a file of its own, so only it brings the markdown                                                                            |
| `playback-bar.tsx`   | `PlaybackBar` (§4)                                                                                                                            |
| `timeline-row.tsx`   | `TimelineRow` (§3): a file of its own, so a start that uses the bar alone does not carry the row, nor a row the bar; its lanes live in it too |
| `step-list.tsx`      | `StepList`: the steps' list, the stepper's and the bar's (§3, §4)                                                                             |
| `*.module.css`       | A sheet for what is taken alone: `playback` (deck, rows, card), `bar`, `step-list`, and `scrubber`, the rows' and the bar's                   |
| `bar-model.ts`       | `PlaybackSequenceModel`, `ClipModel`, `clipAction`, `playbackBarShown`, `ReferenceStory` (§4)                                                 |

## 1. Three kinds

- **Stepped** (`StepperModel`): a count of steps with titles, the current one (-1: none), a description (markdown, or
  plain text), playing (a slideshow); previous, next, go to, toggle play, `openLink`. From none, next is the first and
  previous the last; `goTo` holds to the steps and ignores NaN.
- **Timed** (`TimelineModel` with a `duration` in seconds: `time`, `step`) and **counted** (with a `count` of frames:
  `index`, 0-based): `seek` to a time or a frame, playing, toggle play; `periodic`: past the end to the start.
- **Durationless** (`TimelineModel` with neither): something that runs until stopped (a spin, a live feed, a stream).
  Play and pause, how long it ran (`elapsed`, s) and/or how far (`steps`), an optional `restart`, `stepOnce` (one step
  while paused). No scrubber, nothing to seek, no end. Why: not every playback has a length, and a scrubber over an
  unknown end lies.
- Any kind may offer a `speed` from a few `speeds` (`setSpeed`). `timelineKind` decides by the fields present, a
  `duration` first; the kind of a model never changes.

## 2. Models

- **Headless** (ui §0.1): models are DOM-free and tested in plain Node; every operation is a method. What a row says is
  a pure function of the model and the labels (`timelinePosition`, `timelineValueText`, `timelineShown`), so a headless
  host and the row agree.
- **Models hold no words**: no name, no unit. A row's name is the view's `label` prop (a string or a state), the same on
  `StepperRow`, `StepCard` and `TimelineRow`; what a frame is called ("model") is the app's `labels`. Why: one way to
  name a row, and every word through `labels`.
- **The reference models** (`Stepper`, `Timeline`, `Durationless`) are for stories, tests and a headless host; an app
  implements the interfaces over what it plays. They tick through an injected `PlaybackClock` (default the host's
  `setInterval`), **only while playing**: paused, they hold no timer. Why: idle is idle, and fake timers drive them.
- A timeline shortened to nothing to play (no length, one frame) stops (`setLength`; a tick finding it so too): no NaN
  time, no tick past it. `seek(NaN)` does nothing.
- A durationless model's `elapsed` is run time: a step takes `stepMs` over the speed it ran at, counted on from the last
  speed change (no drift from summing; half as long a step at 2×).

## 3. Views

- **Views render state; they never tick.** A row binds the model's states; hidden (a paused scope) it holds nothing.
- **Every word is `labels`** (`PlaybackLabels`, `DefaultPlaybackLabels` English; parametrized ones are functions), one
  prop on each view, the screen reader's value text too (`timedValue`, `countedValue`, `running`, `paused`).
- **`PlaybackDeck`** (`section`, named `labels.deck`): a floating surface (raised, hairline, float shadow), a row a
  header high each, a hairline between; not there when no row shows (`:has([data-row])`), so a row of the app's own
  carries `data-row`.
- **`StepperRow`** (from two steps on): a dot a step up to `MaxDots` (7; `aria-current="step"`, each named by its
  title), past it "i / N", a button that opens the titles' list under the row (a filter from 12, by title or a step's
  number; a pick goes there and closes it; Esc closes it; the focus comes back to the button). Previous, play, next,
  then `actions` (a `MuteButton`).
- **The steps' list** opens with the current step in view (centred in its rows once laid out), the focus on the filter
  (else on the current step). Its rows are one Tab stop, the current step's (else the first shown): Tab from the filter
  lands there; ↑↓ move between the rows, stopping at the ends, Home and End to them; ↓ or ↑ in the filter goes into the
  rows, at the current step when it shows (else the first, or for ↑ the last), as a select's search does, and ↑ on the
  first row back to the filter (a modified arrow in it, and an IME's key, is the field's). Why: only Tab reached the
  rows, every row a Tab stop from the first, the current step out of view.
- **`StepCard`**: the title, the stepper's controls from two steps on, the description in its own scroll. A first
  heading that repeats the title (`headingRepeatsTitle`: trimmed, case and whitespace aside, either a prefix of the
  other) keeps its place and the title goes (its place kept empty). Why: the heading is the author's words in their own
  type; one of the two is enough; `bare` inside a surface: in a view's body it pads a block's inset (`--msui-inner`),
  not a card's, so its text starts on the view's text column and its last button ends where the header's ✕ does (styles
  §8.3). **Its slots**: `step`, the host's row in place of the controls under the title (a playback bar, `inline`), at
  the card's inset; `footer`, the host's row under the description (an audio bar), a hairline above it, never in the
  text; `title: false` leaves the title to the frame around it (a shell card's header says the step) and the heading
  rule then is the frame's. `maxImageHeight` bounds the description's images (Markdown §4). `textSize` is the
  description's: `sm`, the UI's 12/16 (default), or `md`, reading text at 14/20 for a card read for itself, markdown
  (its `size`) and plain text alike (styles §10, small parts). Why slots: a story card holds the app's bar and player,
  and the card keeps its order (title, step row, text, footer) for every host.
- **`TimelineRow`**: timed and counted: where it is ("0.4 s / 2.0 s", "3 / 10"), a range scrubber (`aria-valuetext` "1.2
  s of 4.0 s", "frame 3 of 10": as people count), previous and next frame (counted), play; shown while it has a length
  (counted: more than one frame). The scrubber offers its value to a frame state that seeks once a frame (dom §3; never
  equal, so a value sought before seeks again after the model moved), its drag the fields' one edit (field §3): Escape
  or a lost pointer seeks back to where it was. Durationless: play, a status (`role="progressbar"` with no value:
  indeterminate, its `aria-valuetext` "running, 12 s", "paused at step 340"; not live, it changes every step), one step
  (disabled while running), restart, speed (a `Select` named by its name and the speed it shows, "Speed 2×": styles §10,
  a name holds the visible words). Then the host's `actions` (a playback mode's menu, a periodic box's), last: what the
  host adds never moves play or the scrubber under the pointer.
- In a row's text column (a `ViewRow`'s `content`, styles §8.5) it is as high as the row (`--msui-bar-height`; a
  header's height on its own), shrinks with the column and draws nothing past its box: the name, the position and a
  durationless status shrink (cut text, styles §10), the scrubber down to 40 px; under 200 px its name goes (the row
  names it) and the scrubber's margins halve, under 150 px its position (the scrubber still says it), under 170 px a
  counted row's speed is its chevron alone (it has the most fixed parts: previous, play, next; the control keeps its
  name and its list, never removed). So play is never cut at a docked group's least width (180). Why shrink and not a
  threshold per position: a position's width is the app's (`format`), so no width can say when it fits; the thresholds
  only drop what the fixed parts leave no room for. The host's `actions` are the host's width: a row that must hold them
  gives the column room. A test lays the row out (Chromium, heavy lane: the components' markup and CSS in a page) and
  reads the boxes for every kind, speed and column width from 180 up, and the bar's layouts from 240 up (its least with
  every part; a narrower container takes `compact`).
- **Timeline rows' marks** (`marks`, `TimelineMark`: `at` in the model's unit, what `seek` takes; `label`; `glyph` tick,
  dot or diamond; a state or a list): drawn on a timed or counted row's track (none past its ends; a durationless row
  has no track), each a button that seeks to `at`, a 6 px tick in an 8 × 12 px target, its words in the tip and its name
  the words and the place ("Bound, 0.5 s", `labels.mark`). One Tab stop after the scrubber (`labels.marks` names the
  group), ← → between them stopping at the ends, Home, End; a mark removed with the focus gives it to the mark in its
  place, else the last, and with none left to the scrubber. Why one stop: a long run of marks is not a long run of Tabs,
  and the scrubber comes first (it says where it is). A place is from the knob's centre at either end, so a mark at the
  scrubber's value sits under the knob; a mark within the knob's reach (its half and a mark's half: 9 px, from the
  track's width as it resizes) takes no pointer press, so the knob always drags (the keyboard still reaches the mark).
  On a counted row `at` is a frame rounded as the model seeks it (2.5 is the frame `seek` goes to, 3). With marks the
  scrubber and its marks are one track in its place.
- **Timeline rows' lanes** (`lanes`, `TimelineLane`: a label, spans `{ from; to; label }` and instants `{ at; label }`
  in the model's unit, a group's `lanes`, `folded` at first; a state or a list): rows under a timed or counted row (a
  durationless one has no track: none), 16 px each, their names column ending where the scrubber starts and their track
  the scrubber's edges (measured from the scrubber as it resizes), so a time is at one place in the row and every lane.
  Spans are bars, their name inside only while it fits whole; instants are ticks; each says and tips its words and
  places ("Bound, 0.5 s – 2.0 s", `labels.laneSpan`, `labels.mark`); an item wholly out of the track is not there (as a
  mark), a span partly in is clamped to it, shown and said; a counted row's are frames rounded as a mark's. The lanes
  are a list (`labels.lanes`), each lane an item with its `aria-level`, so the nesting is said; the heads, their only
  controls, are one Tab stop, ↑ ↓ between them stopping at the ends, Home, End. No lanes (an empty list) draw nothing.
  Groups are a tree: a group's head is a button that folds it (`aria-expanded`), the focus staying on it; folded, it is
  one lane of its own and every lane's marks under it and their count after the track (`labels.laneCount`). The row
  keeps a fold by the group's path (its ids, default their labels, as a list: a "/" in one is no step of it) as the
  lanes' state changes; a focused head found again by its path keeps the focus, else the lanes' group takes it (never
  the page); a focus in the lanes whose clock goes is the row's, given to its line as a control's. The edges are
  measured by reads, then writes; the span names fitted once a frame by the lanes (whichever lane asked), again as the
  lanes or the scrubber resize (on the host's columns too: the track column is the scrubber's). One playhead, a 1 px
  line in the accent, across every lane at the row's position. A lane without a fold, in lanes that hold a group, keeps
  the fold's room (its name where a group's starts). Why the row's and not a second component: the lanes share its
  scrubber (a video editor's timeline).
- **Timeline rows' lanes shown** (`lanesShown`, a state; default shown, the row's own when the host gives none): a
  button after the speed (`labels.lanes`, `aria-expanded`, `aria-controls` the lanes) shows and hides them while the row
  has lanes; the focus stays on it. Why: lanes take most of a row's height; a person who only plays the clock folds them
  away, and the host's state keeps the choice.
- **Timeline rows' columns** (`columns`: `own`, default, the row lays out its parts; `host`): on the host's grid, its
  columns named by their lines `names` (the icon and name), `track` (the scrubber and its marks), `readout` (where it
  is), `controls` (its buttons, then the host's `actions`); the row and its lanes are subgrids across them
  (`grid-column: 1 / -1`), its parts in cells on those columns, nothing measured. So rows of several clocks and their
  lanes in one grid share one names column and one track. Subgrid, not `display: contents`: the row keeps its box (its
  group's role and name, the focus target when its clock goes, its height and the deck's hairline). The Tab order stays
  the row's. A row is one line of the grid (its cells on its first row: each names its column only, and a sparse
  placement would wrap a cell written before an earlier column's). Its play is at the controls column's centre, what
  comes before it (previous) at its left and after it (next, the speed, the lanes' button, the host's) at its right, so
  every row's play is on one line down the grid. With `controls: 'start'` the cell lays its parts at their widths from
  the column's start, play not centred. Why: centring counts what comes after play again before it, so a host's wide
  actions after play took twice their width and crushed the track.
- **Positions through `format(position, unit)`** (`PositionFormat`; the unit `seconds` or `frames`, a frame 1-based):
  the row's and the bar's one way to write a position, shown and said (`aria-valuetext`, the tooltip); default
  `formatPosition`, the number with its unit ("1.2 s", the frame's number). The labels only join what it wrote
  (`position`: "0.4 s / 2.0 s", `timedValue`: "1.2 s of 4.0 s"), never add a unit. Why: a unit is the app's (a minutes
  and seconds, a scaled unit); words stay the labels'. A durationless row's elapsed time and steps are not positions:
  `labels.elapsed`, `labels.stepCount`.
- **Timeline rows' format as a state** (`format`, a `PositionFormat` or a state of one): the readout, the scrubber's
  value text and the marks' names follow it, so a host switches the clock a row shows (a simulation's time, the frame it
  is at) without rebuilding the row. A function given is a value, never followed as a getter.
- **No clock** (`model` undefined: nothing loaded yet): one muted line, `labels.noClock`, in the row's place at its
  height, behind its leading icon; no control (not the host's `actions` either), since none can act. Why: a row that
  appears and vanishes moves what is under it; a row of dead controls says play is possible. `model` may be a state of
  one: the row and the line swap as the clock comes and goes; a control that held the focus when its clock went gives it
  to the line (the row's group, `tabindex=-1`), never the page (dom §7).
- A row's leading icon is shown unless `lead={false}`: a host whose row already has the icon in its slot (a tree row)
  turns it off, so the row has one icon. It is decoration (hidden from the accessibility tree, no pointer, no hover
  fill, a press does nothing): the position opens the list.
- Play is one button whose name says what a press does (Play, Pause). Buttons are sm ghost, muted over content.
- Not here: a periodic box, or an app's names for what it plays (its `label`, its `labels`).

## 4. The playback bar

- **One bar for what plays over a canvas** (`PlaybackBar`): a sequence (`PlaybackSequenceModel`: a stepper's moves;
  `Stepper` is one) and, for steps, the current step's clip (`ClipModel`: duration and time in seconds, playing, loop;
  seek, play, pause). With `frames` the scrubber goes over the sequence instead (a recording). Why one: a story, a
  recording and a particle list's frames are learned once.
- **The sequence's group leads** (previous, play, next, "3 / 8"), then a hairline and the clip's (loop, scrubber, time,
  its button), then the host's `actions`. Why: the step buttons never move under the pointer; what comes and goes is at
  the end.
- **The clip's button by what a press does** (`clipAction`): Pause while it plays; Replay at the end of one that does
  not loop (it plays from the start); else Play from where it is ("Play the animation from here"). The sign says the
  same: `rotate-ccw` only at its end, ▶ whenever a press starts it or goes on; in a circle (`circle-play`) beside the
  sequence's own ▶, plain where it is the bar's only play. Why: a turned arrow on what never played says it did; the
  same ▶ twice in a bar read as one button.
- **Shown** (`playbackBarShown`) with more than one step or a clip's part; the sequence's group from two steps. The
  clip's part shows with a clip; a step without one shows nothing of it, unless `reserve` (a host's choice: another step
  has one): then disabled with why (`labels.noAnimation`): the group and each control in it give the reason as their tip
  and description, never a control's enabled tip (the step's title, what a press does); its buttons greyed but focusable
  (`Button`'s `reason`) in the toolbar's disabled ink (subtle text, dimmed: subtle is a few percent from the bar's
  muted), the scrubber `disabled`. Why nothing by default: what does not play has no controls; the bar grows from its
  start, so the step buttons stay put. Why each control: a tip on the control under the pointer is read before the
  group's, and a disabled control's own tip said what it would do.
- **The fold** (`foldable`): the clip's part folds behind the animation's control (`film`, a disclosure:
  `aria-expanded`, `aria-controls` the part; one name, `labels.animationScrubber`, its tooltip what a press does; the
  part opens sideways, `Show`'s `reveal`), so folded the bar is its step controls and that control, as wide as its
  buttons. `expanded` and `onExpand` as `Expandable`'s `open` and `onToggle` (a `State` is set by the press: the host
  keeps it). Folded while it plays, a hairline under the control is its progress. With one step there is nothing beside
  it: the part shows, no control. Why: most steps are read, not rewatched; a bar over a canvas should cover little.
- **`variant`**: `floating` (default) the pill; `inline` a row in a surface (a card's step row): no surface, no
  entrance, the row's width.
- **The loop**: a toggle (pressed) where the model has `setLoop`; else a mark while it loops, never a dead toggle.
- **The scrubber** offers its value to a frame state that seeks once a frame (dom §3), as a timeline row's, Escape too;
  the model's `seek` stops what plays (frames: the bar stops the sequence's play first). Its native keys (arrows a
  `step`, Page a tenth, Home, End). Its tooltip: the step's title (full) or the time and the loop (compact; frames: the
  frame); its value text says "looping" while it loops.
- **The position** ("3 / 8") takes the keyboard's focus (its tooltip the step's title) and is a polite live region
  (`role="status"`) saying "Step 3 of 8: title" (`labels.barPositionSaid`): the title by keyboard and screen reader.
  With the sequence's `titles` it is a button (`labels.goToStep`) opening the titles' list in a `Popover`, as
  `StepperRow`'s list (a filter from 12, matching a title or a step's number; a pick goes there and closes it; Esc
  closes it; the focus back on the button), each move said by the announcer (dom §7: a button is no live region). At
  rest it has no fill, as the icon buttons beside it, and a chevron is its sign: filled, it read as pressed. Why: a long
  story's nth step is one pick away, not n presses.
- **Layouts** (`layout`, a value or a state): `full`; `compact` drops the time and the loop mark (the scrubber's value
  text says them). In its own container: under 360 px the time goes, under 280 px the position and the mark; with a
  finger's buttons under 460 and 368. Tested in Chromium at every width (`bar-width.browser.ts`).
- **`size: 'lg'`**: buttons 44 px high, a finger's, their icons 20. Why its own: the row it is in may be a finger's
  while the UI around is not.
- **Previous and Next say where they go**, with the sequence's `titles`: "Next: Detail" is the tooltip and the name
  (`labels.nextStep`, `previousStep`), around the end too where they go round; plain at an end they stop at. Why: what
  comes is why one goes on, and a text need not say it again over the bar.
- **`wrap: false`**: Previous at the first step and Next at the last are off with why (`labels.atFirst`, `atLast`),
  still focusable. Default they go round (the model's moves). Why a choice: a recording goes round, a text has an end.
- **A floating pill** (raised, a hairline, the float shadow; styles §6), buttons a row high (24 px targets), icons the
  object size; sizes by custom properties (`--msui-playback-width` 448, `--msui-playback-compact-width` 320,
  `--msui-playback-scrubber-min` 64). It enters with `--msui-enter` (0 under reduced motion: the tokens'); the progress
  is the scrubber's fill, no motion of its own.
- **`ReferenceStory`**: steps with optional clips (length, loop, autoplay; `keepClip` its `reserve`), for stories, tests
  and a headless host; ticks through the injected clock only while something plays; a scrub or a clip's play stops the
  story.

## Tests

`_test/models.test.ts` (Node, fake timers: stepping, the three kinds, what is said, no timer while paused),
`without-title.test.ts`, `playback.test.tsx` (jsdom: which rows show, presses and scrubs reach the model, axe),
`timeline-clocks.test.tsx` (jsdom: a row's marks, their keys and focus, its format as a state, its lanes: folds, focus,
the playhead, the measured edges, axe; the host's columns), `bar-model.test.ts` (Node, fake timers: shown, the clip's
button by state, steps and clips, no timer while idle), `playback-bar.test.tsx` (jsdom: groups in order, presses and
scrubs, disabled with why, loop mark or toggle, layouts, frames, axe). Stories: UI › Playback (Stepper, Timeline,
Durationless, StepCard, Deck, Clocks: `clocks-story.test.tsx`, axe); UI › Playback bar (Full, Compact, States, Frames,
InStage, InStagePhone, Folded, NoAnimation, InCard, Ends, Finger).
