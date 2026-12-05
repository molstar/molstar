## Struct\*: shared UI patterns

- Grouped selects set their categories apart, and long lists are searchable.
- Submenus stay open while the pointer heads into them.
- Menus open on the press; a drag onto an item and a release runs it.
- Tooltips show at once within a toolbar after the first.
- ↑/↓ move through rows in Scene, the State tree and Snapshots; Space shows or hides a row with an eye, Enter picks it
  (Shift+Enter adds); right-click opens a row's menu.
- The status toast counts down as a subtle ring around its action (Undo), about 3 s by default, longer for loads and
  removals.
- Settings', Scene's and the State tree's search stays at the top while their content scrolls.
- Double-clicking a resize bar fits its pane to its content.
- Icon strips share one size; row eyes line up; Scene's tree keeps a minimum height.
- The Preset menu's rows use standard icons.
- `@molstar/ui`: `installMenuPress`, `aimsAt`, `AimStopMs`, `RowMore`, `TreeProps.onShowHide`, `StatusPill.countdown`
  (replaces `band`), `StatusPostOptions.costly`, `messageMs`, `ShellModel.fit`, `fitSize`, `SearchFrom`, strip tokens.
