## UI: markdown button links

- `Markdown` renders `[[label]](!command)` (MolViewSpec's button form) as a button-styled link, so the commands in a
  MolViewSpec story's description run instead of showing as text
- `@molstar/ui` Markdown: a link's destination may hold balanced parentheses (CommonMark), as a MolScript query link does.
