## Struct\*: the command menu

- While nothing is loaded, the command menu suggests loading first (a command declares `priority`).
- Aliases are found by search ("fetch", "load", "open" find Download structure; "fetch 1cbs" fills the ID); an alias
  with words never takes over a command the text names.
- Enter runs from any field once the required ones are set; IME composition is left alone.
- A command's `primary` params are inline, each chip naming its param; the rest sit under a concise Options fold
  ("N changed").
- Every load command is described; Preset previews only after a move through the list.
- A structure field takes a loaded structure by name, starts at the one loaded, and takes names from scripts and
  agents too.
- `@molstar/ui`: `CommandDefinition.priority` and `primary`, `CommandFormat.label`, `CommandMenuProps.returnFocus`.
