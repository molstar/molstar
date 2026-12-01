# Assembly symmetry: the Struct\* entries

`@molstar/assembly-symmetry-extension`'s Struct\* entries: RCSB PDB's symmetry annotation of a PDB assembly (BioJava's,
from data.rcsb.org; PDBe's when the engine is configured so), its axes in 3D and the coloring by its clusters. The
engine part (`prop.ts`, `transforms.ts`, `representation.ts`, `color.ts`) is v5's; the v5 (`behavior.ts`, `ui.tsx`) and
Prism (`prism-viewer.ts`) entries stay as they are. This spec is for working on the Struct\* code
(`src/struct-plugin.ts`, `src/struct-viewer.tsx`, `src/struct/`); code comments cite its sections.

## Two entries, both lazy

- `./struct-plugin` exports `AssemblySymmetry` (a `LazyStructExtension`, plugin › Extensions › Lazy) and the shapes
  (`src/struct/types.ts`: ids, params, the row's model); `./struct-viewer` exports `AssemblySymmetryViews` (a
  `LazyStructViewerExtension`). The stubs import `types.ts` only (the plugin stub's preset: the plugin's `autoPreset`
  and params, eager already); the loaded parts are `src/struct/plugin.ts` (with `engine.ts`) and `src/struct/viewer.ts`
  (with `labels.ts`). Why: the app's start carries the stubs only (+2.4 kB with the chunk graph's exports), the engine
  part loads at the first use (a command, the row picked).
- The viewer part imports the plugin part's shapes and command ids, never the engine. Biome holds both entries and
  `src/struct/` to core, io, model, graphics, the Struct\* plugin and viewer and ui (no `@molstar/plugin`): the engine
  is reached through the hook's handle and the package's own engine modules (relative imports).

## Plugin part

- **The engine hook** (plugin › Extensions › Engine hook) registers the cluster theme (`assembly-symmetry-cluster`,
  wrapped so it never fetches: it colors by what a command fetched), v5's preset and state action, and the property
  (`molstar_struct_symmetry`, auto-attach off); it keeps the engine and a revision per plugin (`engine.ts`), the
  revision moved by each engine update. Everything is undone with the extension.
- **The model** (`plugin.models.ext['assembly-symmetry'].symmetry`): `applies(structure)` and `row(structure)`, states
  read from the engine at each update and fetch. `applies`: v5's `isApplicable` (a PDB entry's biological assembly, or
  integrative) and two polymer units or more. Why the second: one chain has no symmetry but C1, so the row would only
  ever say so (EC-222). The row: `service`, `fetching`, `error`, `symmetries` (all, C1 too), `chosen`, `shown`,
  `colorByCluster`.
- **The preset** (`ext:assembly-symmetry`, "Assembly Symmetry" in Annotation): declared by the stub, so in Struct\*'s
  catalog from creation (plugin › Extensions › Lazy); v5's params (the common ones, Color by cluster for its
  `ApplyColors`, on by default; the service is the engine's config). It chooses the automatic look, then (`after`,
  through the loaded part) fetches with `ifCovered` (a structure the service does not cover answers none), shows the
  first symmetry not C1 and, with Color by cluster, colors by its clusters: one step. Not covered or C1 only: the look
  kept, as v5's; a failed fetch fails the apply. The menu offers it where v5's `isApplicable` would, by the facts
  (`offered`: one model of a PDB entry, two polymer units or more), greyed elsewhere; a load naming it still applies.
  Why in the stub: a lazy part's presets are read at creation only (plugin › Extensions).
- **Commands** (each `assembly-symmetry.<verb>`, declared by the stub with its params and effect):
  - `fetch { structure, ifCovered? }`: a read (no step); `ifCovered`: a structure not covered answers none. The
    symmetries the service has, attached once per structure.
  - `show { structure, symmetry?, visible? }`: a step. Fetches if needed, chooses the symmetry (its number from 1; none:
    the chosen one, else the first not C1) and adds its axes. `visible: false` hides (the row's eye passes it).
  - `hide { structure }`: a step; the axes removed, the choice kept.
  - `set { structure, symmetry?, colorByCluster? }`: a step. The choice (the axes follow when shown) and the coloring of
    the structure's representations by the chosen symmetry's clusters; off puts back each representation's color from
    before, else its type's default.
  - `set-axes { ref, path, value }`: a step (coalesced, a slider's drag one). One of the axes' params by its path (a
    mapped `name` starts its choice's defaults; plugin › Scene › Commands, `setParamPath`): the inspector's full form
    over the axes' node; needs a loaded structure. A path its params lack (a prototype's key too) is
    `struct.assembly-symmetry.no-path`, a value its param refuses `struct.assembly-symmetry.bad-value`.
  - Failures by code: no structure `struct.scene.not-found`; not applicable `struct.properties.not-applicable`; the
    fetch `struct.properties.failed` ("Could not get the symmetry of "4HHB" from RCSB PDB: …"); C1 only or a number
    without axes `struct.structure.no-symmetry`.
- **The choice is state**: the structure's custom-properties node holds `symmetryIndex` (inserted when the structure has
  none), the axes hang under it; the property is never in its `autoAttach`, and the command computes the choice itself
  through its run's assets. Why: undo, redo and sessions carry the choice, a new choice updates the axes in place (the
  node is their parent), and nothing re-attaches the property outside a command (an auto-attach would read through the
  engine's manager, unscoped).
- **Reads** (EC-344 lifted): the fetch reads through the run's asset manager (`ctx.assets`) only, so the read policy
  judges it by the run's origin; without one (no security feature) it is refused, never read through the engine's
  manager. The engine's later work (the axes, the properties node) finds the property attached and reads nothing; a
  restored state whose structure has no symmetries shows the row asking to fetch. The service is the engine's config
  (`assembly-symmetry.server-type`, `.server-url`): a host sets them through the spec's `finalize` or an engine hook's
  `registrar.config`. A GraphQL query is a POST: refused for `url` and `file` origins (plugin › Security › Policy), and
  `link` runs only safe commands, so a session, a URL parameter or a link cannot send it.
- **One fetch a structure**: concurrent asks (a double Fetch, a Retry while one runs) join the one in flight, by the
  structure object; the query is cancelled when its last asker is. A result for a structure removed or replaced
  meanwhile is dropped (the ask fails `struct.scene.not-found`); no status is kept for a structure gone.
- **The axes' node** (`ext:assembly-symmetry-axes`, a scene kind the loaded part registers in its `init`): under its
  structure's Other group (its label the engine's, "Global Symmetry"), not a root shape; its kind's `update` is
  `set-axes`, so Scene's inspector draws v5's params as the full form (plugin › Scene › Kinds). Why: the axes belong to
  their structure, beside the row that shows them.
- **Sessions**: the axes' transformer is the stub's session kind (`assembly-symmetry-3d`, the engine's transformer): a
  session holding axes loads the extension first.

## Viewer part

- **The row** (viewer › Places, Scene other row; `assembly-symmetry.row.symmetry`, icon `axis-3d`): the stub's `when`
  reads the plugin's facts only (a PDB entry of two polymer chain instances or more: no extension code; a Model Archive
  entry has no RCSB symmetry, so it is never offered), the loaded one keeps it. What only the model or the service
  answers (`applies` false, C1 only) is the row's `unavailable`: the row stays, muted, "Not available: RCSB PDB lists no
  symmetry for this assembly but C1", Open and the eye disabled, the status line saying it once, ⋯ › Hide (ui tree §4).
  Why: a row offered and then taken away under the person's hand says nothing.
- **One action, Show** (the author: "too many states for this one"): the eye shows the axes in one click, fetching what
  it needs first (`show` with `visible`); the line says so before a fetch ("Show fetches from RCSB PDB"). Why: a fetch
  is a means, not a state the person manages.
- **The line**: "Fetching from RCSB PDB…", "RCSB PDB failed", "C2 axes" (shown), "2 symmetries" / "1 symmetry" / "C1
  only" (fetched), "Show fetches from RCSB PDB" (before a fetch).
- **The eye**: the axes, the body's Show exactly (`eye.first`: `fetch`, then `show` with `visible` where there are
  axes).
- **The body**: before a fetch, the hint and Show (the same action: `fetch`, then `show` when there are axes, so an
  answer of C1 only is the row's reason alone, said once); fetching, a line; a failure naming the service with Retry
  (Show again, EC-223); C1 only (the unavailable reason replaces the body); then the Symmetry select only when there is
  more than one (C1 left out; `D3 · global · A3B3`: point group, kind, stoichiometry; one is the line's "C2 axes") and
  the Color by cluster switch. Each control a command.
- **No compact body**: nothing under the row in the tree (a Fetch line there was a state of its own). Why: one action;
  the symmetry is chosen in the inspector.

## v5's options

| v5                                                                      | Struct\*                                                                                                    |
| ----------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------- |
| the symmetry select (non-C1, `i: symbol kind`), first non-C1 by default | the body's Symmetry select (`D3 · global · A3B3`), the same default (`show`, `set`)                         |
| its Off                                                                 | the eye (`hide`) and Color by cluster off                                                                   |
| No Symmetries for Assembly                                              | the empty state                                                                                             |
| hidden unless one applicable structure is picked                        | the row's `when` (EC-222)                                                                                   |
| `serverType`, `serverUrl` (hidden params; config items)                 | the engine's config items, set by a host; the row and errors name the service                               |
| the property's params (custom properties)                               | `structure.list-properties` (the Source panel's properties)                                                 |
| the axes' params (visuals, scale, axes and cage colors, mesh)           | the axes' node under the structure's Other group, its inspector's full form (`set-axes`)                    |
| the cluster theme and its palette                                       | Color by cluster; the theme in Color by once loaded                                                         |
| Enable (the preset), `ApplyColors`                                      | the preset "Assembly Symmetry" (the stub's, Annotation; its Color by cluster), the eye and Color by cluster |
| the behavior's `autoAttach`                                             | off; `structure.compute-properties` attaches on demand                                                      |
