## Struct\*: optimistic transactions

- Edits are optimistic transactions: a drag shows at once in every view that reads the value, is one undo step, and
  rolls back with its reason when refused (`plugin.commands.transactions`, the plugin's read models composed as
  committed and pending).
- Density's sliders scrub without the panel jumping; hiding an entity no longer flashes the Scene tree or leaves the
  Ligand loading; the hide's History step names the entity.
- [Breaking] `StateObjectSelector.isOk` is false for a cell cleared below a Null object (status `ok`, no object).
