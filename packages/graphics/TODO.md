# Graphics: open items

## Particle page store

- An update interrupted after a reset (a member that fails to build, a cancelled task) keeps `list` and `currentProps`
  of the list before it, so the next update diffs against pages the empty store no longer has
  (`repr/particles/representation/target/paged.ts`, `update`): take the new list's identity at the reset, or reset again
  on the next update.
