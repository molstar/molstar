## Plugin: the component manager's options

- [Breaking] `StructureComponentManager.setOptions` moves only the representations that had the previous value of a changed
  option; one given its own value keeps it. `reset` writes options to every representation; `reprOptionOverrides`,
  `reprHasOption`, `applyReprOption`, `reprOptionValue` read and write a representation's options. Representation
  presets give their representations the material, clip objects, interior and animation of the options, as
  `addRepresentation` does.
