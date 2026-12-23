# Checklist: independent-ui

Stage 0: before anything moves
- [x] **SCAF** (`briefs/scaf.md`, normal) the scaffold checks green in ui, core, seq, struct; the guides' commands; public mentions removed (`8a723696d`)
- [x] **PICS** (`briefs/pics.md`, normal) both apps built from the base, pictures and measures before
- [x] **BUGS** (`briefs/bugs.md`, normal) a failing test, then the fix, for each bug found by reading

Stage 1: core and the build
- [x] **IDS** (`briefs/ids.md`, core) long integers exact in text, schema, JSON; Seq\*'s readers; the `uint64` column with its guards
- [x] **CORESMALL** (`briefs/coresmall.md`, normal) no dependency cycle; assembly without targets; NDJSON line; sheets in DOM tests; the WebAssembly rule
- [x] **IDKEYS** (`briefs/idkeys.md`, normal) a short id found by its number in a list that also holds a long one

Stage 2: remove, move, one way
- [x] **CUT** (normal) items 1 and 2: removed parts, what is an app's to Struct\*
- [x] **LAYERS** (core) item 3 and 4: layers one way, the lint rule, `testing/` open, the look check over Seq\*

Stage 3: small parts right
- [x] **THEME** (normal) item 5: theme and tokens for a drawing; Seq\*'s colours
- [x] **CMD** (core) item 7: the command core
- [x] **FIELDS** (core) item 6: one form row, one drag for every field
- [x] **DOORS** (normal) item 8: one icon alone, `sideEffects`, commands without `ParamDefinition`, no barrels
- [x] **INPUT** (normal) item 9: the pointer rested, the last input a key; a viewer's keys

Stage 4: the parts that carry others
- [x] **ACTION** (core) item 10: one action shape
- [x] **FLOAT** (core) item 11: one floating part, one floating card
- [x] **TEXT** (core) item 12: one rule for cut text, one scroll bar
- [x] **FIND** (normal) item 13: one search box; status and log finished
- [x] **SHELL** (core) item 14, first: the shell as a core with parts, holds, who changed the layout, names clear at 390 px
- [x] **SHELL2** (core) item 14, rest: the main area as a frame, a view's place, a bare strip, a count beside a tab's name, 24 px
- [x] **TOOLS** (normal) item 15: one line of items; `stageTools` and the corner stack in the apps
- [x] **VIDEO** (`briefs/video.md`, normal) item 16: the video encoder without a viewer
- [x] **EXPORT** (normal) item 16: picture export as parts
- [x] **OUTSIDE** (small) three of the hard places the React example met: a disabled row's click, a text field's undo step, a part's
  children from React

Stage 5: Seq\*
- [x] **SEQOWN** (normal) item 17: ring labels, names said by name, a menu's title
- [x] **SEQDOM** (normal) item 18: keys panel, hover card, badge; the legend if measured as fast
- [x] **SEQCMD** (normal) item 19: the command layer, by its measured weight

The end
- [x] **BRIDGE** (small) the React bridge's example built in CI: `examples/ui-react`
- [x] **NOVICE** one pass: a third app from the entries and specs alone
- [x] **START** (normal) its failures: one way to start, true names, no icon set with a table
- [x] **SLIM** the app's start no heavier than the base's; code and tests nobody needs gone
- [x] pictures and measures after, each difference named under "Seen"
- [x] specs, designs, status files, the changelog entry true
- [x] the close check in ui, core, seq, struct; the workspace's own checks
- [x] the pull request's message drafted, with what to click through
- [ ] FINALIZE: all but the maintainer's word on the fold-back and the closing line
