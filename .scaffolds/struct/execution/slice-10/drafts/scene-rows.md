# Scene rows: a row gives its actions, its marks act, an optional thing is a switch

<!-- A draft of 2026-12-24, not agreed: Gate 0 of slice-10. Evidence: ../audit/scene.md. Revised the same day
     after a review (../reviews/scene.md): D1 a table of the viewer's, D5 the switch's contract, D6 the split kept, D7 a section. -->

## Intent

A person clicks a row and finds there what they can do with it, without looking for a menu; presses a mark and it acts; turns on
an optional thing with one press.

## Precedents

- The Focus row: taken, one `actions()` feeds its menu, its buttons and its inspector. It is the only row that never disagrees with itself.
- The selection bar: taken, words dropped before actions as room goes.
- The unit cell's node: taken, a node its row owns is not listed twice.

## Decision

**D1. One table of row actions, the viewer's**, not the tree's: the canvas's menu needs it while Scene is closed.

```ts
interface RowActionPart {
  readonly id: string;                                       // `core.node.focus`: slice-12's part id
  readonly kinds: readonly string[];
  readonly common?: number;                                  // its order in the bar; absent, in the menus only
  applies(on: RowsOn): boolean | ReadonlyState<boolean>;     // cheap: says too whether there is a "…"
  action(on: RowsOn): Action;                                // ui's, its fields live: a bar stands, a menu opens
}
interface RowsOn { readonly plugin: StructPlugin; readonly rows: readonly RowRef[] } // one row today, several later
```

- The right-click, the "…", the inspector's bar and the canvas's menu filter it; `rowHasMenu`, a list kept by hand, goes. F2 and the header's pencil run its rename.
- An extension's entries reach every kind of row, not nodes alone. A bar that is full puts the built-ins first; the rest is in "…".
- "Focus" on a row is always that row; "Focus the selection" is an action of its own (today one turns into the other).

**D2. Every inspector has, from its frame and never from its body**: the header (icon, name, kind, rename, the row's own eye, "…") and
a bar of at most four common actions with words. A thing with no form is complete with those. Dangerous actions are in "…" only.

| Kind | In the bar |
|---|---|
| Structure | Preset ›, Focus, Select |
| Component | Focus, Select, Add representation ›, Color › |
| Representation | Select, Legend; Focus is new |
| Entity, chain, residue | Focus, Select, Add to the focus |
| Volume, particle list | Add representation ›, then Clip (volume) or Focus (particles) |
| Shape | Move… |
| Measurement | Focus, Edit in Selection; its value, atoms and color as facts; Focus and Edit are new |
| Group, section | its count, its eye, its one adding action |

**D3. A mark acts where it stands.** A color opens its picker, without picking the row; a themed color opens its theme's swatches and "More…".
An own look offers its reset; a warning leads to its cause. What only informs has no box and no hover.

**D4. A row's inspector edits what the row names.** A density channel: its level on its histogram, color, opacity, wireframe; then
one line, "Density: Auto, 5 Å ›". The parent keeps view, radius, detail and the levels, and drops its form a channel.

**D5. A click only picks; the eye does it all.** A lazy part's stub declares `eye: { command }` and `about` ("Computed here with
ANVIL", "From RCSB PDB"), both data. The first click shows the name, that sentence and one button, the same action as the eye.
One press loads the code, fetches or computes, and shows, waiting on the eye. "Loads when opened" goes: loading code is not the person's business.

- `about` is a sentence or a function of the row (symmetry's server is a setting); a thing with no eye declares `opens`.
- **Computing is a read, then a short commit** (`eye.first`, there already), so undo and other edits do not wait for it.
- **Off hides and keeps** its look, for every switch; Remove is in "…". Today off deletes a membrane and hides a unit cell.
- **Its node is hidden from the tree only while its row shows the node's whole form**, else its color and other settings are lost.
- Cancel only once the work reads its signal: neither the membrane nor symmetry does today.

**D6. A click on a picked row keeps it.** Escape, or a click on the tree's empty space, unpicks; by touch, the inspector's close. The split
stays as it is with nothing picked: "so it the ui doesn't move" is the author's rule (`viewer/_spec/scene.md`).

**D7. The state tree is a section of Scene**, shown in its place: a button at the toolbar's end, the pick carried both ways, a Back to the row
one came from. `view.state-tree` opens `{ view: 'core.tab.scene', section: 'state-tree' }`, which `view.open` takes already.

- The button is a part with an id, shown only where the plugin has `state.get`; a host that left out the old tab does not get it.
- A kept layout that names the old tab is read to the new place. The section and State tree's drafts are the viewer's, so they outlive a closed Scene.
- Lost: both trees side by side.

## Defaults

**Mock**: `Design/Mocks/SceneRows`: the tree of 1TQN with a component, a channel, a membrane off and working and failed, a measurement, the state tree's mode, at 320 and 480 px.

Empty: no inspector, a line in the tree. Small: the bar's words go first, then its last actions into "…". Dark: ui's tokens.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| actions in the bar | 4 | eleven is the menu again | 0 to 6 |
| the section at start | the scene | cells are an expert's detour | `cells` |

## Rejected alternatives

- **The inspector draws the whole menu**: eleven buttons on a component.
- **A stub that computes at the click**: a pick would then cost a minute, or a request, unasked.
- **Cells mixed into Scene's rows**: plumbing among things, for everyone.

## Consequences

Amended: `viewer/_spec/scene.md` (Inspector, Picking, Other rows, Volume), `panels.md` (State tree), `frame.md` (tabs, marks, retired ids);
EC-223. Kept: "no implementation words except the state tree". Action ids are parts' ids (slice-12's `core.node.*`), so a host leaves one out of all three places at once.

## Tensions

- One press that calls a server, against saying so first: settled by `about` on the row and in the inspector.
- A bar on every inspector, against calm: four words, no icons-only row.

## In the specs

| Decision | Where |
|---|---|
| D1 to D6 | viewer › Scene |
| D7 | viewer › Scene, State tree |
