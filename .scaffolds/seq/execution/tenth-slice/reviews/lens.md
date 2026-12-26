# Review: tenth slice, the lens and the way back

**Verdict: build with changes.** Section 0's idea holds; its mechanism (a derived spec over the first's context and store, joined by Location) does not work on today's code. A smaller seam does. V = read in code at cf97bca87, I = inferred. Nothing was run. `V/` = `packages/seq/viewer/src/`, `C/` = `packages/seq/core/src/`.

## 1. A second SeqViewer cannot share context and store today (V)

The constructor makes and retires everything; nothing can be passed in.

| Owned | Made / retired | For two viewers |
|---|---|---|
| context | `V/viewer.ts:252`, `:261` | The first retired ends the lens's ports. `renderConfig` is on it, so sharing it means the lens has no render settings of its own (Struct\*'s band: `labelWidth: 0`), against `LensOptions.viewer`. `extend` updates only the viewer it is called on (`viewer-extend.ts`, `kindsChanged`) |
| SpecModel | `:273` | Its own resolver and entry cache (`C/resolve/model.ts:483`): another spec gives other `SourceEntry` objects |
| StoreModel | `:281`, `:337` | `sync`/`detachStale` detach every source whose entry is not the model's object (`V/models/store.ts:181-185`). **Two specs detach each other's sources on every change** |
| overlay | `store.ts:99`, `:212`, `:266` | `_synced`, `holdShown` and the builder's `last` are single slots: two views take turns, letting go of the nodes the other shows |
| `setRuntimes`, `holdSession` | `store.ts:253`, `:278` | Harmless with one context, else each frame flips it; holds are keyed by name, the last viewer wins |
| selection, highlight, legends, addresses, tokens | `:271`, `:311-337` | Each its own; the lens is told of no `setTokens` |

The lens must dispose on the first's `retiredSignal` (it aborts before the models retire) and never retire what it borrowed.

**Change: the lens has no spec.** It is a view *node* over the first's `SpecModel`, resolved by `resolveViewNode` (`C/view/view.ts:535`), as a navigator's picture is (`C/render/navigator-parts.ts:144`):

```ts
interface SeqViewerSpec {
  readonly over?: { readonly viewer: SeqViewer; readonly view: ReadonlyState<Node | undefined> };
}
```

- Borrowed: context, SpecModel, sources, SelectionModel, HighlightModel, tokens. Own: ViewModel, HoverModel, input, frame, wanter, and the overlay slots (made per view).
- Its renderer must take the first's `images` and `domains`, as `V/navigator.ts:392` does. `ViewerFrame` passes neither (`viewer-frame.ts:127`).
- Loses: editing inside the lens (its tracks have no address in the spec; refuse those behaviors), and its own core render settings unless `over` takes a derived `RenderConfig` (`pictureConfig` is the precedent).

## 2. `settled` needs two answers, not one flag (V)

- `settled` is in the renderer's key (`C/render/renderer.ts`, `equals`): each lens read that waits lays the first out twice more.
- `ambient` fixes the first and breaks the lens: its own frame reads the same store-wide state (`viewer-frame.ts:177`), so it would lay out half-loaded data as settled (`C/render/ranges.ts:351` records lane counts then).
- **Change**: `Wanter.settled` as a state (today only the promise `whenSettled`, per wanter); the lens reads its own. Keep `ambient` for leaving it out of the store's. A tile both want counts for the first.

## 3. Joining by Location loses things; share the models (V)

- **"One step in the first's" history is wrong**: selection is session state in Seq\* (`viewer/_spec/models.md`, SelectionModel) and a `view` command in Struct\*. No undo step exists.
- `linkHost` as the join: selection arrives without its elements (`V/link-host.ts:250`), a frame late (`:188`); **disposing it clears the first's selection** (`:300`), so closing a lens would deselect; highlights are never sent out (`:269`).
- Struct\*'s clicks are `picked`, not a selection. Joined, a click in the lens reaches nobody. With the SelectionModel shared, the existing link hears it.
- **Change**: share SelectionModel and HighlightModel. Join hover only: it is bound to its view.
- To decide: the keyboard cursor lives in SelectionModel and names a section. It must become per viewer.

## 4. The way back is under-specified

- **§8 contradicts itself**: `_landed`/`_named` compare ranges (`V/models/view.ts:552-559`); four bullets later they must not be, as a resize changes them. Drop the first.
- **"Counted" has no counting point** (V). Hands, jumps and automatic moves use the same mutators. Automatic ones outside `jump`: a press during a jump's motion (`viewer-motion.ts:227`), `revealLinked` (`viewer-selection.ts:45`), scroll clamps (`section-scroll.ts:137`, `behaviors/rows.ts:562`). Unless exempt, a click during the animation cancels the return. Name them (Struct\*'s band has no motion and will not show this).
- **When to send `null`** (V): `structure-side.ts` also returns early when the focus moved to *another* structure; that must send `null` too. A focus *lost* to a model or assembly switch (`focus.lost`) also reads as cleared, and may be set again at once (`holdFocus`; `on-switch`, off by default): the band would jump out and in. Lost: drop, do not return.
- **Two focuses** leave two steps, each with its Location. After the return, Back goes to one and focuses it in 3D again (`followJumps`). Decide: the return takes the focus steps away (`dropSteps` exists).
- **A reveal between focus and clear** (a selection from 3D) is a jump and no hand: say whether home stands. I would let it stand.
- **Where home lives**: in ViewModel, dropped by `clearHistory`. In the link's closure it dies at each `#relink`.
- **`fitted` is per scroll group**; one boolean cannot say which section `view.fit` takes. Make it per section. An opened ring is a cut (`section.include`, `ring-cut.ts`), which `fitted` does not see, so "a ring's has it too" is false.
- §7 lists none of this API: `onFocus(target | null)`, `fitted`, the restore of a snapshot (only `record` is public).

## 5. Left over from the first shape

- §4 puts the lens in `HoverCardPort.lens`; §7 in `LensPlace`. One popover, two owners. Held, it occupies the card's surface: the next card is a second one.
- §2 Marks ("the viewer's own emphasis object") and §6 ("one lens frame after the view's own") assume one viewer; two have two clocks.
- §3's reasons to go (press, wheel, leave) are false for held and the page.
- `createLens(viewer)` comes after composition, but `lens.*` commands, keys and config need a composed behavior, and `extend` refuses one with a part over the canvas.
- The rejected "strip that is always there" is `lensIn`; `createLens(of, …)` cannot express a lens with no first viewer.

## 6. Does `follow` already give this?

Partly. A follower shows its leader's *window* (`V/models/view-follow.ts`), never the pointer; over a fitted leader it shows everything. A ring with a follower, and a navigator over a zoomed view, already are overview plus detail; a *held lens in the page* adds only that the overview stays whole with no spec edit. *Following* is the new value: build it first.

## 7. Gate 0

1. Back: **agree**, with section 4's rules.
2. One control: **agree**; not through a global `fitted`.
3. Defaults: **agree**.
4. Foreign overview: **disagree, drop it**. An ordinary small viewer and `view.setRange` do it: an example, no API.
5. A small viewer: **agree on what, not on how** (sections 1 and 3). Drop the two-painter fallback.

## 8. The plan

- LENS-MOCK measures "a second viewer" before the seam exists: today that is one sharing nothing. It is an upper bound, no ground to reject the design.
- LENS-VIEW hides a constructor refactor. Split: **SEAM** (`over`, per-view overlay slots, `Wanter.settled`; test: two viewers interleaved, either retired first), then **LENS**.
- "A person finds the way back" is checked only in Stage 3, which Gate 1 may cut. Move that check to Stage 1.
- Undecided for held: where keyboard focus goes on hold and on Esc, its accessible name, one announcer or two.
