# Backgrounds: the Struct\* entry

`@molstar/backgrounds-extension`'s Struct\* entry (`src/struct-plugin.ts`): v5's background styles in the canvas
background's Presets. The v5 behavior (`index.ts`) stays as it is.

- **One entry, eager**: `Backgrounds` (a `StructExtension`) offers v5's four styles (Off, Light Radial Gradient, Normal
  Cells Image, Purple Nebula Skybox: the same values) through `models.canvas.addBackgroundStyles` in its `init` (plugin
  › Canvas › Background styles), undone with it; a composition without the canvas feature offers none. Why eager: the
  part is the styles' names and their files' addresses; the images are read by the engine only when a style naming them
  is drawn (lazy by nature), so a stub would save nothing.
- **No viewer part**: the canvas settings draw the offered styles as the style's Presets (viewer › Canvas settings); a
  pick is a `canvas.set` (one step).
- **The images** are imported as files: the app's build copies them beside the bundle (`images/`) and the import is
  their address.
