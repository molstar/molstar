## Mol\* UI v-next, phase 1

- Tooltips open in the top layer (a manual popover), so a transformed, filtered or contained ancestor (a host's dialog,
  an animated panel, a docs page's story frame) no longer offsets them.
- A `ViewStack` inside another takes its content's height: only the outermost fills the view's body, so a section header
  under a closed fold no longer jumps when the fold opens.
- A params form's label column is at most 40% of a narrow form (the form is a size container), so the values keep room
  in a docked group at its least width.
- `Segmented` has an `lg` size: 32px segments with 20px icons, for a strip of primary choices.
