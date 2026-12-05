## Struct*: extensions bring their own icons

- An icon is a name or a glyph (`IconRef`): `Icon` and the parts' `icon` fields also take inner SVG markup on the 24-unit
  grid (a string starting with `<`, `IconGlyph`), parsed once and cloned like a name
- Model Archive's PAE has its own glyph (a square split in four with blocks on its diagonal) on its toolbar button,
  stage pane, Scene row and atom menu row, in place of the generic panel and grid icons
