## Struct\*: shared row and split patterns

- `@molstar/ui`: one section row: an `Expandable` well's chevron at the header's end whatever its title does;
  `SectionList` draws a slot's well sections with `fixedTitle`, as Home's own wells (Home's load sections and the
  extensions' sections, Zenodo Import and Tunnels, are one row).
- `@molstar/ui`: `ViewSplit` keeps one ratio of the room (`size` and `onResize` are the lower part's share, 0–1, half by
  default; `ratio`), each part scrolling inside its share, so what a part shows never moves the divider. Scene's tree
  and inspector are a `ViewSplit` (resizable, the share kept in `splits.scene`); the state tree's, Snapshots' and
  History's shares are kept as ratios (a kept pixel height of before is read as none).
- `@molstar/ui`: a row's async state: `Pending` (a key's work from the press until it settles), `Button`'s `busy` (a
  spinner in the icon's place, disabled, `aria-busy`), `Tree`'s `working`; Scene's eyes (Density, a stream channel,
  every node), the extensions' rows and the state tree's eyes use it.
- `@molstar/ui`: a list's rows show their trailing actions always, a tree's (`treeitem`) on hover. A cut's "Draw it in
  the scene" is a "Show the plane" switch in its options.
- `@molstar/ui/dom`: `rovingOptions` (a listbox's options one Tab stop, the arrows through them, the controls inside an
  option out of the Tab order); `rovingFocus`'s `itemControls` and modified arrows left to the item. Snapshots' list
  and the particle targets' list use it.
- Struct\*'s Storybook docs pages: code in prose wraps inside the page's width (one docs style for every page).
