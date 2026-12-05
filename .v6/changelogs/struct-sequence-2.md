## Struct\*: the sequence band

- The band clicks like the structure: a click adds a residue, one click on a selected residue removes it, Shift
  extends, Cmd/Ctrl toggles; the selection's level and the double-click binding apply in both.
- Unobserved residues are drawn on a grey background and are inert (no hover, no selection).
- Chain names on the ruler are smaller and bold, on the numbers' line.
- Style is Tracks or Text, with Compact as Text's option.
- The panel keeps the band's background when resized taller; the band's wells read in dark mode (`@molstar/ui`'s
  `--msui-surface-well`).
