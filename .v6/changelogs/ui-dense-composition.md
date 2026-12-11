## @molstar/ui: what a dense app composes

- The toolbar line yields by item: each item a priority and its forms (words, icon, a menu row), an activity after the
  tools while held, tool groups, a stretching subject (`subject`, the selection's words at the line's size cut in the
  middle with its count), compact keeping four controls; a line without priorities lays out as before
- `CutText` (an end or a middle cut by measured widths, `measureText`), `SelectionSummary` (the selection bar's content
  without a surface), `Contributions<T>` (a registration that returns its undo, for every contribution point)
- Placements: an over view as a raised card (`overFrame: 'card'`), its name, menu and close as a line item (`overItem`),
  a replace that keeps the content's chrome (`replaceKeeps: 'chrome'`), `contentInsets` and a stage's slot insets
  (`stageInsets`), a grid over the free rectangle in one call (`grid(refs, '2x2')`), a placed view's size by side or as
  a share, a marks layer under the chrome (`Stage.marks`)
- A view's handle (`viewHandle`) drags it or opens its places; Over and In place as drop targets for a view that opts in
  (`placements.drop: 'stage'`); a view's first placement; a docked home it returns to when closed
- Bands: a cap of open bands per edge (`band.maxOpen`), a band's own header with its edge's bands in one menu, `order`
  as a state, views unregistered leave as hidden ones do
- New parts: `TabStrip` (tabs with kept panels, overflow to a menu or one select), `Table` (a bounded, virtualised grid
  with sort, widths, keys and "First N of M"), `ZoomView` and `zoomModel` (an SVG drawing that pans, zooms and fits),
  timeline rows with marks, lanes (shown or hidden by a button: `lanesShown`) and the host's columns, a tree's rows
  moved by drag and keys (`move`), a toggle column painted by a drag (`paintToggles`), `filterTree`
- Smaller: a meter's mark and over-range, meters on shared columns (`MeterList`), legend counts, an empty-openable tree
  row, `SwitchRow`'s boolean `onChange`, a `clock` glyph, `HistoryModel.record`, a command's values as rows in the menu
  (`listValues`), a form row that wraps, menus and popovers under a CSS-scaled root, a submenu built when it opens
  (`items` as a function, `submenuRows`)
- `@molstar/core`: `formatCount` (counts in words: exact, short, "N of M", an estimate, by locale)
