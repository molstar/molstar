## Struct\*: annotations and analyses

- ANVIL membranes (a Membrane row: show, look, Fit…, select embedded residues; v5's preset), DNATCO's confal pyramids
  and NtC tube (for nucleic acids with NtC annotations), SB NCBR partial charges (theme, preset, hover, a Charges
  inspector section with the charge set) and tunnels (ChannelsDB or a URL, Home's Tunnels section, v5's preset), and
  kinemage files through Open files; all loaded on first use; their state kept by undo and sessions.
- Every structure load has v5's model and structure properties nodes again (one commit a load), so an extension's
  property follows undo, redo and sessions.
- v5's custom model and structure properties transformers set a property back to its defaults when their params drop
  it or the node is removed, and skip a property no longer registered (an unmounted extension) instead of failing.
- Labels of non-atom picks (shapes, data) are plain text.
