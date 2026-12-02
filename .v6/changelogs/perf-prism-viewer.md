## Plugin: state performance, snapshot navigation, HTML entities

- Plugin: `StructureInfo` walks the tree for the max model index only when a model or a structure is created or
  removed, not for every created object; a removed model lowers the max at once, and a model or structure replaced in
  place (another frame) gets it at once (100 structures: first overpaint over
  all 101 → 39 ms, transparency 79 → 16 ms)
- Plugin: the measurement manager's sync, on every state change, searches the tree for the measurement group once per
  tree instead of six walks (none when there is no group); it still reports an update on every sync, as before
- Plugin: `managers.snapshot.setNavigator({ applyKey, applyNext, applyId })` routes the manager's `applyKey` / `applyNext` / new `applyId` (the keyboard's first and last; with no snapshot they do nothing instead of throwing) through
  a host's own path (unset: as before), and `clearCurrent()` marks no snapshot current
- Character references in snapshot descriptions and hover labels are the characters they name: `&#x2B05;`, `&nbsp;`,
  `&mdash;`, `&Aring;` no longer show as written (code stays literal)
- Bold and italic hold links and code: a story's `**[heme group](!query=…)**` is a command link again, not its source
- Core: `@molstar/core/util/html-entities` (`decodeHtmlEntities`), one DOM-free decoder for numeric and common named
  references, used by core's markdown parser
