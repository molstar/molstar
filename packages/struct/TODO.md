# Struct\*: open items

- **Run ids in `plugin.events.command`** (HOVER, slice-1): a group's inner runs report their own run ids until
  `@molstar/ui`'s `CommandRun` has a parent link (slice-2).
- **`@molstar/ui`'s `LogEntry` gains `code`, `context`, `action`, `count`**: then the plugin's extras map goes
  (slice-2).
- **`struct.command.confirm-required`** back in the catalog once a destructive command raises it.
- **Per-args `coalesce` keys** (`representation.update`: one undo step per ref and path).
- **`@molstar/seqx-viewer` headless subpaths** allowed by the plugin's layer rule when SEQ adds them.
