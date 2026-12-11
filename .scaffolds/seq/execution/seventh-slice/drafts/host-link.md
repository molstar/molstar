# Draft: a link to a host's own objects, the structure link one caller (amends structure-syncing)

Amends [structure-syncing](../../../design/structure-syncing.md). Need S1 ([inventory](inventory.md)).

## Intent

A host whose objects are not a structure viewer's (a list of particles, a map's regions, a table's rows) links them to
Seq\* both ways with the structure link's guarantees (no echo, a stale hover dropped, a size gate, a map waiting for its
description sent again once it resolves), giving only the two maps between a Location and its own targets. Without
it, each such host writes the wiring and its echo guard again.

## Precedents

- The structure link itself: taken whole, its mechanism; its unit maps become one host's maps.
- Linked brushing in Vega and Observable (a selection shared through a mapping each view supplies): taken, each view
  translates, the link only carries.

## Decision

- **H1. `linkHost<T>(viewer, side: HostSide<T>, map: HostMap<T>, options?)`** (`viewer/src/link-host.ts`, export
  `@molstar/seq-viewer/link-host`, re-exported from the headless entry): `HostSide<T>` is `StructureSide` with
  `StructureTarget` replaced by `T` (`highlight`, `select`, `focus`, `pick?`, `onHover?`, `onSelect?`, `onFocus?`,
  `onChannel?`, `signal?`). `HostMap<T>`: `toHost(location, limits): { target: T | null; pending?: boolean }` (one
  Location to any number of the host's objects: `T` is the host's, a set or an array when it maps to many),
  `fromHost(target: T): Location` (many to one: the union is the host's), `same?(a, b)` (the echo test by value;
  default `===`). Options: `hover`, `select`, `focus` directions, `revealOnSelect`, `followJumps`, `limits` (the size
  gate, a `SyncLimits` a direction: a Location past it is not sent, `over: 'skip'`, or sent as the map's coarse form,
  `over: 'coarse'`, which `toHost` reads from `limits`).
- **H2. `linkStructure` on it**: its `toUnits`, `fromUnits` with the shown systems, `complexes` and `ligand` become a
  `HostMap<StructureTarget>` (`structureMap(viewer, options)`); its signature, options and behaviour unchanged (its tests
  unchanged, Struct\*'s plugin unchanged).
- **H3. What the link keeps**: the owner of the hover (a pointer's hover takes it from the link), echoes by value both
  ways, a message from the side applied without being sent back, one selection message a frame, `pending` maps sent
  again on the store's `nodeVersion`, the disposer clearing both ends once; all as the structure link's spec says,
  moved, not rewritten.

## Defaults

Nothing drawn. **Mock**: none (no visible part); the story `Features/Host link` (a list of fake objects beside a
sequence, hover and selection both ways) is the lane's.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `limits` | `DefaultSyncLimits` | the structure link's | |
| `same` | `===` | | `locationsEqual` for Location targets |

## Rejected alternatives

- A host adapter that speaks Locations only (the host maps inside its side): every host rewrites the size gate and the
  echo by value against its own types.

## Consequences

- `link-structure.ts` shrinks to its map and its options; the mechanism in `link-host.ts`.
- The viewer spec's Structure link section splits: Host link (the mechanism), Structure link (its map).

## Tensions

- `T` by value versus identity: the echo test is the host's (`same`), never the link's guess.

## In the specs

| Decision | Where |
|---|---|
| H1, H3 | viewer › Structure link (renamed Host link, the structure link a subsection) |
| H2 | viewer › Structure link |
