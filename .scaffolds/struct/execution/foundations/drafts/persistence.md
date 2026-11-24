# Persistence: what the plugin keeps between visits

**Provisional: for review with the other drafts.** Linked from composition.md (Ports and options).

## Intent

A person comes back and finds their theme, layout, key remaps, recent files, saved looks and, if they asked, the scene
they left; a host decides whether anything is kept at all. This draft says what is kept through the `storage` port,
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
| recents (ids, URLs, file names), saved presets, saved sessions, the light restore | storage (the person's) | theirs, on this browser; never in a session |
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
}
```

- **The plugin keeps nothing by default** (`options.storage`: an in-memory store for the run; the plugin imports no
  DOM). The app passes `browserStorage()` (`@molstar/struct-viewer`, over `@molstar/ui`'s storage adapter): IndexedDB for every store, with a `localStorage` mirror of the theme and layout for `readSync`
  (no flash of the wrong theme). Node: in memory; tests: a fake store with injectable failures.
- **Keys**: `<persistKey>/<store>/v<version>[/<id>]` (`struct-viewer/settings/v1`, `struct-viewer/sessions/v1/<id>`).
  One plugin per `persistKey` on a page (composition.md, Several plugins); two tabs with the same key share it, last
  write wins per key, and a store re-reads when another tab writes it (the browser's `storage` event or a
  `BroadcastChannel`).

### The stores

| Store | What | Written | Budget (configured) | Eviction |
|---|---|---|---|---|
| `settings` | the settings that differ from defaults | on change, debounced | 64 KB | none (fails with a code past it) |
| `keymap` | remaps | on change | 16 KB | none |
| `layout` | docks, sizes, pins, open tabs (not in the embedded layout) | on change, debounced | 16 KB | none |
| `recents` | ids, URLs (no credentials, EC-288), file names (no bytes), with time | on a load by the person | 50 items | oldest first |
| `presets` | saved looks (presets.md, data presets) | by the person's command | 100 items, 2 MB | none (fails with a code) |
| `sessions` | sessions saved in the browser (the tree form, held files included up to the budget) | by `session.save({ to: 'storage' })` | 20 items, 500 MB | none (fails with a code, the hint to download) |
| `restore` | the light restore (F-SESS-9): the session serialized without held files (session.md), after each step | after each commit, debounced, only when on | one, 10 MB | replaced |

Every number is a configuration item (`config.persist.<store>.*`). A store's value carries its version; a reader
migrates a known older version, and drops an unknown or newer one with one info line in the log (never an error).

### Failures

Storage blocked, throwing, full or of another version breaks nothing (EC-243): the store runs in memory for the rest of
the visit, says so once in the log, and every command that only reads or writes a preference succeeds. Only a command
whose purpose is to store (`session.save({ to: 'storage' })`, `preset.save-current`) fails, with
`struct.storage.unavailable` or `struct.storage.full` (what is taken, the budget, the hint: download instead, or
forget something in Storage).

### Privacy

- Nothing is kept unless the host passes a store; the app keeps preferences once a person changes one, and recents
  only while `config.persist.recents` is on (on in the app).
- `storage.clear` (everything under this `persistKey`) and `storage.forget({ store, id? })` are commands; the Storage
  view (F-STORE-3) lists each store with its size and age and runs them. A private window keeps nothing past the visit
  (the browser's rule; the viewer says nothing).
- Recents keep no file contents and no credentials; a recent local file reopens only by picking it again.

### Commands

`storage.list` (read), `storage.forget`, `storage.clear`, `session.save({ to: 'storage' })`, `session.open({ from:
'storage', id })`, `session.restore-light`; all through the port, all headless.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `options.storage` | in memory for the run | a library keeps nothing unless asked | `browserStorage()` (`@molstar/struct-viewer`), a host's store |
| `options.persistKey` | none; the app's `struct-viewer` | namespaces every key; one plugin per key | a host's |
| `config.persist.recents` | on in the app | reopening what was open is the common case | off |
| `config.persist.restore` | off (the app with `?restore`) | keeping the scene is a choice | on |
| `config.persist.settings.maxBytes` | 64 KB | settings are small; growth means a bug | a host's |
| `config.persist.keymap.maxBytes`, `.layout.maxBytes` | 16 KB each | as above | a host's |
| `config.persist.recents.max` | 50 | a list a person scans | a host's |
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
- views.md: the Storage view at the end of Settings (Mock: `Mocks/Settings`, storage empty and full).
- Tests: each store round-trips; a newer version dropped; a throwing store keeps the visit working; budgets refused
  with their codes; two plugins with one key refused; a fake second tab's write re-read.

## In the specs

| Decision | Where |
|---|---|
| Preference or document | plugin › Persistence |
| The port, keys, two tabs | plugin › Ports › Storage |
| The stores, versions, budgets | plugin › Persistence › Stores |
| Failures | plugin › Persistence › Failures |
| Privacy and the commands | plugin › Persistence › Privacy |

## Features

In [features.md](features.md): F-STORE-4 to F-STORE-7.

## Edge cases

In [edge-cases.md](edge-cases.md), Storage: EC-290 to EC-295.

## Gate questions

1. **The library keeps nothing by default**, the app opts in: recommended yes.
2. **IndexedDB for every store**, a `localStorage` mirror only for what the first paint needs: recommended yes.
3. **Sessions kept in the browser** (F-STORE-5) in the first version: recommended yes (small on top of the store).
4. **Recents on in the app**, file names but no contents: recommended yes.
5. **Last write wins between tabs**, re-read on another tab's write: recommended yes.
