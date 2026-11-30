## Struct\*: shared UI patterns

- Viewer: actions are icon toolbars (a disabled action says why); a row's options open under it in a well; sub-panels
  fold concisely.
- Toasts show a timer band (5 s by default, Settings › Appearance › Messages), held on hover and focus, and sit above
  the selection bar; the selection bar's Restore is a toast.
- The inspector's Reset shows only while a look param differs, and never changes what is drawn (a level stays).
- Menus are one shared menu (the Log's filters, the view menu) and show keys per platform (⌘ or Ctrl).
- Color's Kind and Export's output are icon strips; coordinates show 2 decimals, the full value on focus; Home's
  descriptions are tooltips.
- `@molstar/ui`: `ActionToolbar`, `Button`'s `reason`, `RowOptions`, `Expandable`'s `concise` variant, the status
  line's band and hold, `keyHint`, `openMenuBelow`, `NumberInput`'s `digits`; the multi-select dialog loads lazily.
