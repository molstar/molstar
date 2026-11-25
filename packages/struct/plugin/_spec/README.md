# @molstar/struct-plugin: the spec

The headless plugin's rules, each with its reason. Code cites a section by its heading (`_spec/README.md`, Security ›
Policy).

## Ports

### Storage

- **The port**: `StructStorage` is `get`, `set`, `remove`, `keys(prefix)`, optional `estimate(prefix)`, `readSync` (a
  small value before the first paint: the theme) and `watch(prefix, onChange)` (another tab wrote a key). `set` rejects
  with a `StorageError`, `struct.storage.full` or `struct.storage.unavailable`. Why: the host owns storage; the plugin
  imports no DOM.
- **Default: memory for the run** (`memoryStorage()`): a library keeps nothing between visits unless the host passes a
  store (`options.storage`). The in-memory storage copies values in and out as JSON, and its `MemoryStorageArea` is
  shared by the storages of one browser's tabs in tests.
- **Keys**: `<persistKey>/<store>/v<version>[/<id>]`; no `persistKey`, no prefix. One plugin per `persistKey` on a page:
  a second one fails to create (`struct.storage.unavailable`) until the first is disposed. Why: two writers of one key
  overwrite each other.
- **Two tabs**: last write wins per key; with `config.persist.crossTab: 'reread'` the stores watch their prefix and the
  settings re-read a store another tab wrote. `off`: each tab keeps its own until it reloads.

## Security

### Origins

- Every read has an origin: `person` (a gesture), `host` (the host's code), `url` (URL parameters), `file` (a location
  inside an opened file), `link` (a command link). `script` reads as `person`. A read with no scope (an engine behavior
  fetching on its own) is `file`, the strictest. Why: a file's locations are judged as the file's, never as the
  opener's.
- The origin comes from the command run's scope: the runner gives the policy-checking manager `scope()`; a load that
  knows its scope reads through `manager.forScope(scope)`.

### Policy

- **Over core's policy, never a copy**: schemes, relative locations under a base, `file:` under a root and credentials
  in a location are `@molstar/core/util/assets-policy`'s `checkLocation`; the plugin adds origins, hosts (`'any'` or a
  list), the private network, a file's unknown hosts, `data:` (bounded by `dataUrlMaxBytes`, measured before decoding)
  and `blob:` (only the plugin's own).
- **Judged as read**: the location's scheme, whether it is relative, and the `data:` and `blob:` branches come from
  core's result (`checkLocation`'s `url` and `relative`), never from the raw string: the parser drops controls and tabs
  (`"\u0001https://…"`, `"ht\ttps://…"`, `"da\nta:…"` are what they read as). Why: a check on other text than the one
  read is no check.
- **The private network** (localhost, `*.localhost`, `*.local`, a trailing dot dropped, loopback, link-local, RFC 1918,
  shared, benchmarking, multicast and reserved IPv4, unique-local IPv6, and IPv4 inside IPv6: mapped, NAT64, 6to4) is
  refused where the origin's policy says, unless the host is listed, and before any prompt: a file's opener is never
  asked to allow a private address. A relative location is the page's own and is not judged as a host.
- **The manager**: `policyAssetManager(inner, policy, { scope, onRefused })` wraps the `assets` port's manager;
  `resolve` of a URL is judged before the inner manager is asked, and the inner manager is told the grant's credentials,
  redirect rule and `maxBytes` (the stricter of the caller's and the grant's); a read past `timeoutMs` rejects (core's
  `bounded`). Files the person picked pass. `check(location, origin)` answers without reading, so a view disables an
  action before a press.
- **A held asset** is judged by the origin of each read, and served with the net options it was first read with (the
  inner manager refuses held bytes to a read with other credentials or redirect rule): a cell the person loaded re-runs
  with no scope.
- **No body or headers** from `url`, `file` and `link` origins (or none): a file must not make its opener POST or send a
  header. Refused, `location-refused`.
- **The inner manager's errors** are rethrown with their locations redacted (`redactText`), the original as `cause`.
- **Redirects**: a redirect is a new read. A manager that follows by itself cannot re-judge a hop, so the grant says
  `follow` only where no hop could reach what the policy refuses (any host, private network allowed); elsewhere `error`,
  and a network port that follows hop by hop judges each with `checkRedirect`.
- **A refusal is an issue on its source**: inside a read it rejects with `SecurityRefusal` (its `code`, `reason`, and
  the location whole in `detail`); the load that started the read reports it and the rest of the file loads.
- The plugin's own readers (Seq\*'s `AssetReader`, archives) are `policyReader(manager, scope)`: core's reader shape on
  the same manager. Relative locations are not read through it.

### Defaults

Each is `config.security.<host>`, one policy per origin:

|                                 | app                                                 | embedded                              | Node                                                   | tests    |
| ------------------------------- | --------------------------------------------------- | ------------------------------------- | ------------------------------------------------------ | -------- |
| schemes                         | `https:`, `blob:`, `data:`, relative under the page | the same                              | `file:` under the root; `https:` when hosts are listed | none     |
| hosts for `person`, `host`      | any                                                 | any                                   | listed                                                 | none     |
| hosts for `url`, `file`, `link` | any                                                 | the host's list, else the page's host | listed                                                 | none     |
| private network                 | refused for `url`, `file`, `link`                   | the same                              | refused unless listed                                  | —        |
| credentials                     | `omit`                                              | `omit`                                | `omit`                                                 | —        |
| redirects                       | `follow` (see Policy)                               | `follow`                              | `error`                                                | `error`  |
| unknown hosts of a file         | `ask`                                               | `refuse`                              | `refuse`                                               | `refuse` |
| one read                        | 1 GB, 600 s                                         | 512 MB, 300 s                         | 1 GB, 600 s                                            | —        |

Why Node lists hosts: a server fetching what a file names is server-side request forgery. Why any public host in the
app: reading public data without credentials is what the app is for; the harm is reaching what only the opener can.

### Files

- An opened file reads as origin `file`. Its hosts outside the list are asked once for the whole file, before anything
  changes (`fileScope`): the `HostsPromptModel` holds a pending request (each host and what it serves, "rcsb.org: 2
  structures") that a host answers, Allow once (those hosts for this open's scope) or Cancel (nothing opens,
  `host-unconfirmed`); requests wait in order, the open's signal and disposal cancel. Headless and embedded refuse per
  read instead.
- No file loads code, and nothing reachable from a file sends or stores (links run only safe commands).

### Bounds

- Everything a file sizes is bounded (`config.security.bounds`, `DefaultSecurityBounds`): a session 256 MB decoded, a v5
  session's JSON 256 MB, depth 512 (queries 64), 2,000,000 nodes, 1 MB a string, 10,000 snapshots, 100 issues a node and
  the first 10 places a code, archives 1,000 entries, 256 MB together (a session's: `config.session .maxHeldBytes`), 64
  MB an entry (a data file's 1 GB), ratio 200 above 64 KB, names of 256. A session's raw bytes (`checkRawSize`) are
  checked before decoding.
- Refused before allocating, `struct.security.bound-exceeded` naming what, the bound and the size; a size equal to the
  bound passes. A JSON text is scanned (size, depth, strings) before it is parsed; a decoded tree is walked without
  recursion; an archive's central directory is read before any entry is inflated (core's `readArchiveListing`).

### Text

- Text from data is plain text: C0 controls but tab and newline, DEL, C1 controls, the bidi embeddings, overrides and
  isolates are stripped; a label is cut at `labelMaxChars` code points with `…`, the full text kept for the hover; text
  that reads as a sentence is quoted (`quoteText`). Nothing here builds markup: the views draw it as text nodes.

### Redaction

- A location in a message, an issue or the log is written without credentials, query and fragment
  (`https://host/path?…`), a `data:` or `blob:` location as its scheme; the whole location stays in the issue's detail,
  for the host, never in a toast or a session. `redactText` does it for every location inside a message. Why: a URL's
  query carries tokens.

## Commands

### Links

- A link and a snapshot's on-load commands run as origin `link`; only commands flagged `safe` run, and
  `config.security.linkCommands` (default `'safe'`; a list of ids or `area.*`) only narrows them. A refused link is
  `struct.security.link-refused`, its reason naming the command ("runs `data.load-url`: not allowed from a
  description").
- The flag's rule, in the conformance suite (`checkSafeFlag`): a safe command's effect is `view`, `read` or `transient`;
  a `commit` one is safe only when it changes nothing but visibility; `settings.*` and `storage.*` never are, and a link
  refuses them even when flagged (they change what the person keeps). Why: the flag sits where the effect is known.

## Persistence

A preference (theme, layout, keys, settings that differ from defaults) is kept per browser through the storage port; the
document (the scene, its looks, cameras, snapshots) is the session's. A preference is never written into a session, and
opening a session never changes a preference.

### Stores

| Store      | What                                                                                    | Budget (`config.persist.*`) |
| ---------- | --------------------------------------------------------------------------------------- | --------------------------- |
| `settings` | the settings areas' differences from their defaults, by area                            | 64 KB                       |
| `keymap`   | the `keys` area                                                                         | 16 KB                       |
| `layout`   | the `layout` area                                                                       | 16 KB                       |
| `presets`  | saved looks, by id under an index                                                       | 100 items, 2 MB             |
| `sessions` | sessions kept in the browser, by id under an index (`sessions.enabled`, off by default) | 20 items, 500 MB            |
| `restore`  | the light restore, replaced                                                             | 10 MB                       |

- A value carries its version and time. A reader migrates a known older version (`migrations[store][from]`), items too,
  and drops a newer or unknown one, or one whose migration throws, with one info line (`struct.storage.dropped`), the
  defaults used; a read never rejects for it.
- Preferences are written debounced (`config.persist.debounceMs`, 500), only what differs from the defaults.
- An item store's items are found by their keys, so two tabs saving at once keep both; its index (sizes and times,
  re-read and merged on each write) spares reading the items, an item it lacks is sized from itself.

### Failures

- A storage that throws turns the stores to memory for the rest of the visit, said once (`struct.storage.unavailable`, a
  warning); every preference command still succeeds. A preference past its budget is not kept, with one warning. Only a
  write whose purpose is to store fails: `writeItem` with `struct.storage.full` (what is taken, the budget, the hint:
  download instead, or forget something in Storage) or `struct.storage.unavailable`; nothing half-written remains.
- The light restore past its budget is not kept, said once, and the previous one removed: a stale scene never comes
  back.
- Every write and `clear` go through one queue: a clear waits for the save before it. Disposal writes what is pending,
  then frees the persist key.

### Privacy

- `storage.list` (read), `storage.forget({ store, id? })` and `storage.clear({ confirm })`: all through the port, all
  headless, never undone (effect `view`). Only Forget everything asks: without `confirm` its check refuses it
  (`invalid`). An empty `id` is no id: the whole store. Forgetting `settings`, `keymap` or `layout` resets the running
  values of their areas: what is shown is what is kept.
- `settings.get({ area? })` and `settings.set({ area, values })`: preferences only, never an undo step and never safe. A
  patch is checked deeply by its area's params (`@molstar/ui`'s `checkArgs`: unknown names fail with the allowed keys,
  values out of range with the range); "already so" is `changed: false` and keeps nothing. A kept area that no longer
  fits its params is dropped with one line (`struct.settings.dropped`).

## Errors

### Security

`struct.security.*`, issues on their source: `location-refused` (scheme, host, private network: the location and the
rule), `host-unconfirmed` (the person cancelled the prompt, or it is pending), `bound-exceeded` (what, the bound, the
size; a read's time and size too), `link-refused` (the command), `redirect-refused`, `credentials-refused` (a location
with credentials in it, EC-288). A refused read never shows the response's body. Storage: `struct.storage.unavailable`,
`struct.storage.full`, `struct.storage.dropped` (info); settings: `struct.settings.invalid`, `struct.settings.dropped`.
