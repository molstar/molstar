# Persistence: what the plugin keeps between visits

Linked from composition.md (Ports and options).

## Intent

A person comes back and finds their theme, layout, key remaps, saved looks, the sessions they kept in the browser and,
if they asked, the scene they left; a host decides whether anything is kept at all. This draft says what is kept through the `storage` port,
under which keys, how versions and budgets work, what happens when storage fails, and what is preference (kept per
browser) versus document (kept in a session file).

The plugin's part: the stores, their keys, versions, budgets and commands. The viewer's: the Storage view in Settings.

## Precedents

- **Seq\*'s stores and the storage port**: taken, a port with browser and Node defaults, namespaced keys.
- **Browser storage** (`localStorage` small and synchronous, IndexedDB large and asynchronous, both blockable and
  cleared by the person or a private window): taken as the default implementation's two backends.

## Decision

### Preference or document

| Kept | Where | Why |
|---|---|---|
| theme, layout, key remaps, settings that differ from defaults (canvas defaults, history limit, presets' defaults) | storage (preference) | how this person likes the viewer, on this browser |
| saved presets, saved sessions, the light restore | storage (the person's) | theirs, on this browser; never in a session |
| the scene, its looks, selections by name, cameras, snapshots, held files | the session (document) | what is shared, reopened, versioned (session.md) |

A preference is never written into a session and a session never changes a preference; opening a session leaves the
theme and layout as they are.

### The port and the default implementation

```ts
interface StructStorage {
  get<T>(key: string): Promise<T | undefined>;
  set<T>(key: string, value: T): Promise<void>;     // rejects with a coded error when full or blocked
  remove(key: string): Promise<void>;
  keys(prefix: string): Promise<string[]>;
  estimate?(prefix: string): Promise<{ bytes: number }>;
  readSync?<T>(key: string): T | undefined;         // small values needed before the first paint (the theme)
  watch?(prefix: string, onChange: (key: string) => void): () => void;   // another tab's writes (F-STORE-7)
  onLeave?(fn: () => void): () => void;             // the page may go: what is pending is written
}
```

- **The plugin keeps nothing by default** (`options.storage`: an in-memory store for the run; the plugin imports no
  DOM). The app passes `browserStorage()` (`@molstar/struct-viewer`): IndexedDB for every store; the theme alone also
  under a `localStorage` key the page reads before its first paint (no flash of the wrong theme). Node: in memory; tests: a fake store with injectable failures.
- **Keys**: `<persistKey>/<store>/v<version>[/<id>]` (`struct-viewer/settings/v1`, `struct-viewer/sessions/v1/<id>`).
  One plugin per `persistKey` on a page (composition.md, Several plugins); two tabs with the same key share it, last
  write wins per key, and a store re-reads when another tab writes it (the browser's `storage` event or a
  `BroadcastChannel`).

### The stores

Which of them are kept is `config.persist.keep` (the plugin's `_spec/security.md`, Stores): the settings and the layout by
default; a saved look then lasts the visit, and `core.behavior.keep-light` is composed with `keep.restore` only.

| Store | What | Written | Budget (configured) | Eviction |
|---|---|---|---|---|
| `settings` | the settings that differ from defaults; each behavior's on/off and params that differ from the composition's (`behaviors.<id>`) | on change, debounced | 64 KB | none (fails with a code past it) |
| `keymap` | remaps: the keys behavior's table where it differs from the composition's | on change | 16 KB | none |
| `layout` | docks, sizes, pins, open tabs; each stage pane's place (docked or floating) and floating box; the snapshot list's view (compact or expanded) (not in the embedded layout) | on change, debounced | 16 KB | none |
| `presets` | saved looks (presets.md, data presets); removed and exported in Settings › Storage (`preset.remove-saved`, `preset.export`) | by the person's command | 100 items, 2 MB | none (fails with a code) |
| `sessions` | sessions saved in the browser (the tree form, held files included up to the budget) | by `session.save({ to: 'storage' })` | 20 items, 500 MB | none (fails with a code, the hint to download) |
| `restore` | the light restore (F-SESS-9): the session serialized without held files (session.md), after each step | by `core.behavior.keep-light` (on each history step: `session.keep-light`, `safe`, so a link's commit keeps it too), debounced, only when on | one, 10 MB | replaced |

**Deferred**: a `recents` store (ids, URLs, file names a person loaded) and F-STORE-4, until a view reads them (Home
shows no Recent); the command menu's Recent is the command manager's own, in memory.

Every number is a configuration item (`config.persist.<store>.*`). A store's value carries its version; a reader
migrates a known older version, and drops an unknown or newer one with one info line in the log (never an error).

### Failures

Storage blocked, throwing, full or of another version breaks nothing (EC-243): the store runs in memory for the rest of
the visit, says so once in the log, and every command that only reads or writes a preference succeeds. Only a command
whose purpose is to store (`session.save({ to: 'storage' })`, `preset.save-current`) fails, with
`struct.storage.unavailable` or `struct.storage.full` (what is taken, the budget, the hint: download instead, or
forget something in Storage).

Other codes: `struct.storage.dropped` (a stored value that cannot be read or migrated is dropped, with an issue);
`struct.settings.invalid` (a setting refused by its params) and `struct.settings.dropped` (a stored setting no longer
valid, its default used). A destructive storage command without `confirm` is `invalid` on `field: 'confirm'`.

### Privacy

- Nothing is kept unless the host passes a store; the app keeps preferences once a person changes one.
- `storage.clear` (everything under this `persistKey`) and `storage.forget({ store, id? })` are commands; the Storage
  view (F-STORE-3) lists each store with its size and age and runs them. Only Forget everything asks first; forgetting
  one item or one store does not (it says what went). Forgetting `settings` (or `keymap`) also resets the running
  values to their defaults, so what is shown is what is kept. A private window keeps nothing past the visit (the
  browser's rule; the viewer says nothing).
- Stored locations keep no credentials and no file contents.

### Commands

`storage.list` (read), `storage.forget`, `storage.clear`, `session.save({ to: 'storage' })`, `session.keep-light`
(what `core.behavior.keep-light` runs), `session.open({ from: 'storage', id })`, `session.restore-light`; all through
the port, all headless. A behavior's on/off and params are kept only from runs of origin `person`; a host's are held
for the run (composition.md, Behaviors).

## Defaults

What persistence draws is one view, in [views.md](views.md), Settings: the Storage view at the end of Settings (what this
browser keeps, its saved presets with Remove and Export, Forget, Forget everything, which alone asks, inline and once).
With no store passed it says "This viewer keeps nothing between visits". **Mock**: `Viewer/Settings` (the mock retired) (storage empty and full).
**Precedent**: a browser's site-data panel, per-item Forget beside Clear all.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `options.storage` | in memory for the run | a library keeps nothing unless asked | `browserStorage()` (`@molstar/struct-viewer`), a host's store |
| `options.persistKey` | none; the app's `struct-viewer` | namespaces every key; one plugin per key | a host's |
| `config.persist.keep` | the settings and the layout | a viewer opens on what it is asked for, not on the last visit's | a switch a store; `settings` also by area |
| `config.persist.crossTab` | `reread` (last write wins per key, the other tab re-reads) | two tabs agree without locks | `off` (each tab keeps its own until reload) |
| `core.behavior.keep-light` | composed, and on, with `config.persist.keep.restore` only | keeping the scene is the host's choice | off by the person |
| `config.persist.settings.maxBytes` | 64 KB | settings are small; growth means a bug | a host's |
| `config.persist.keymap.maxBytes`, `.layout.maxBytes` | 16 KB each | as above | a host's |
| `config.persist.presets.max`, `.maxBytes` | 100, 2 MB | looks are small trees | a host's |
| `config.persist.sessions.max`, `.maxBytes` | 20, 500 MB | browsers allow it; a person downloads past it | a host's |
| `config.persist.restore.maxBytes` | 10 MB | a scene without held files | a host's |
| `config.persist.debounceMs` | 500 | a slider drag writes once | a host's |

## Rejected alternatives

- **`localStorage` for everything**: 5 MB a site and synchronous; sessions and presets do not fit.
- **Preferences in the session**: opening a colleague's session would change your theme.
- **Silent eviction of saved sessions and presets**: what a person saved is never dropped without them.

## Consequences

- plugin-context.md: the `storage` port's row and the `storage.namespace` row follow this draft (edits below).
- composition.md: Ports and options links here.
- views.md: the Storage view at the end of Settings (Mock: `Viewer/Settings` (the mock retired), storage empty and full).
- Tests: each store round-trips; a newer version dropped; a throwing store keeps the visit working; budgets refused
  with their codes; two plugins with one key refused; a fake second tab's write re-read.

## In the specs

| Decision | Where |
|---|---|
| Preference or document | plugin/security › Persistence |
| The port, keys, two tabs | plugin/commands › Ports › Storage |
| The stores, versions, budgets | plugin/security › Persistence › Stores |
| Failures | plugin/security › Persistence › Failures |
| Privacy and the commands | plugin/security › Persistence › Privacy |

## Features

In [features.md](features.md): F-STORE-4 to F-STORE-7.

## Edge cases

In [edge-cases.md](edge-cases.md), Storage: EC-290 to EC-295.

