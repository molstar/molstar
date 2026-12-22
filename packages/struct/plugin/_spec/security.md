# Struct\* plugin: security, persistence, extensions

Part of the specification indexed in [README.md](README.md).

## Security

### Origins

- Every read has an origin: `person` (a gesture), `host` (the host's code), `url` (URL parameters), `file` (a location
  inside an opened file), `link` (a command link). `script` reads as `person`. A read with no scope (an engine behavior
  fetching on its own) is `file`, the strictest. Why: a file's locations are judged as the file's, never as the
  opener's.
- **A run's origin travels with the run, not the lane.** The link guard judges the run's own origin (`options.origin`,
  its fourth argument). A nested run inherits it from the run it is part of: a group's bound `run` (ui), a group's own
  origin at `groupHooks.begin` (else a person's), a run given another run's signal (the runner finds that run by the
  manager's `callerSignal`), unless it names its own. Engine reads during a lane run take that lane run's scope
  (`runner.scope()`: only lane runs write the engine). Every run's command gets `ctx.assets`, the policy-checking
  manager bound to the run's own scope (`forScope`): a `view` or `read` run beside the lane is judged as itself, never
  as the lane, and never as the strictest `file` when it has its own origin. A read with no run at all is `file`. Why: a
  link's read must never borrow a person's lane, nor a person's run a link's.
- **One sweep over every path** (`src/_test/origins.test.ts`): a load, a file's locations, an archive's entries, a
  behavior's state trigger, streaming, a link's commands and a lazy part's replayed call, each caused by a person (read)
  and by an origin that may not read the location (refused), a file's reads refused whoever opened it. A part that adds
  a read path or a reaction adds its row. Why: the same class of bug (a reaction or a path judged as the lane's,
  `host`'s or the last run's) was found one lane at a time; a row a path, not a finding.
- **The policy is outermost and built in**: the security feature's seam (`readPolicy`) wraps every other built-in's,
  whatever the spec's order; a seam listed after it fails `struct.compose.assets-outside-policy`, and the feature as an
  extension or a lazy part fails `struct.compose.policy-not-built-in` (it would read unjudged until it loads).

### Policy

- **Over core's policy, never a copy**: schemes, relative locations under a base, `file:` under a root and credentials
  in a location are `@molstar/core/util/assets-policy`'s `checkLocation`; the plugin adds origins, hosts (`'any'` or a
  list), the private network, a file's unknown hosts, `data:` (bounded by `dataUrlMaxBytes`, measured before decoding)
  and `blob:` (only the plugin's own).
- **Judged as read**: the location's scheme, whether it is relative, and the `data:` and `blob:` branches come from
  core's result (`checkLocation`'s `url` and `relative`), never from the raw string: the parser drops controls and tabs
  (`"\u0001https://…"`, `"ht\ttps://…"`, `"da\nta:…"` are what they read as). Why: a check on other text than the one
  read is no check.
- **The private network** (localhost, a single-label name, `*.localhost`, `*.local`, `*.internal`, `*.home.arpa`,
  `*.lan`, a trailing dot dropped, loopback, link-local, RFC 1918, shared, benchmarking, multicast and reserved IPv4,
  unique-local IPv6, and IPv4 inside IPv6: mapped, NAT64, 6to4) is refused where the origin's policy says, unless the
  host is listed, and before any prompt: a file's opener is never asked to allow a private address. A relative location
  is the page's own and is not judged as a host.
- **The manager**: `policyAssetManager(inner, policy, { scope, onRefused })` wraps the `assets` port's manager;
  `resolve` of a URL is judged before the inner manager is asked, and the inner manager is told the grant's credentials,
  redirect rule and `maxBytes` (the stricter of the caller's and the grant's); a read past `timeoutMs` rejects (core's
  `bounded`) or past `maxBytes` is `struct.security.bound-exceeded` saying the bound ("larger than the 50 MB this viewer
  reads"); the engine reverts the node of a failed read and its reason with it, so `refusalOf(location)` keeps the
  latest bound's refusal and the load that asked fails with it, not with "nothing was read". Files the person picked
  pass. `check(location, origin)` answers without reading, so a view disables an action before a press
  (`plugin.models.readPolicy`, the security feature's: an extension's row disables its fetch with the reason).
- **A held asset** is judged by the origin of each read, and served with the net options it was first read with (the
  inner manager refuses held bytes to a read with other credentials or redirect rule): a cell the person loaded re-runs
  with no scope.
- **No body or headers** from `url`, `file` and `link` origins (or none): a file must not make its opener POST or send a
  header. Refused, `location-refused`.
- **The engine's own `fetch`** (a density server's header, the EMDB and PDBe APIs, a state's snapshot) is answered by
  the policy-checking manager (`routeEngineFetch`, by the security feature's `init`, per plugin; its disposal puts the
  engine's own back only while the routed one is still there). Why: the engine never fetches unjudged.
- **Bound reads** (`bindScope(prefix, scope)`): the engine's reads under a prefix judged as a scope bound to them (a
  density stream's, by the origin that set it up), the latest binding winning, before the running command's scope; a
  run's own view (`forScope`) is never bound.
- **The inner manager's errors** are rethrown with their locations redacted (`redactText`), the original as `cause`.
- **Redirects**: a redirect is a new read. A manager that follows by itself cannot re-judge a hop, so the grant says
  `follow` only where no hop could reach what the policy refuses (any host, private network allowed); elsewhere `error`,
  and a network port that follows hop by hop judges each with `checkRedirect`.
- **A refusal is an issue on its source**: inside a read it rejects with `SecurityRefusal` (its `code`, `reason`, and
  the location whole in `detail`); the load that started the read reports it and the rest of the file loads.
- The plugin's own readers (Seq\*'s `AssetReader`, archives) are `policyReader(manager, scope)`: core's reader shape on
  the same manager. Relative locations are not read through it.

### Defaults

Each is `config.security.<host>`, one policy per origin. The browser's two (the app's and an embedding's) allow by
default; the options are for who wants less (below):

|                                 | app                                                 | embedded                                      | Node                                                   | tests                                  |
| ------------------------------- | --------------------------------------------------- | --------------------------------------------- | ------------------------------------------------------ | -------------------------------------- |
| schemes                         | `https:`, `blob:`, `data:`, relative under the page | the same                                      | `file:` under the root; `https:` when hosts are listed | `https:`, `fixture:`, `blob:`, `data:` |
| hosts for `person`, `host`      | any                                                 | any                                           | listed                                                 | those a test names                     |
| hosts for `url`, `file`, `link` | any                                                 | any; an embedding's list (`hosts`, or `page`) | listed                                                 | those a test names                     |
| private network                 | refused for `url`, `file`, `link`                   | the same                                      | refused unless listed                                  | as the app                             |
| credentials                     | `omit`                                              | `omit`                                        | `omit`                                                 | `omit`                                 |
| redirects                       | `follow` (see Policy)                               | `follow`                                      | `error`                                                | `error`                                |
| unknown hosts of a file         | `ask` (with a list)                                 | `refuse` (with a list)                        | `refuse`                                               | `refuse`                               |
| one read                        | 1 GB, 600 s                                         | 512 MB, 300 s                                 | 1 GB, 600 s                                            | 1 GB, 600 s                            |

The app says `app` (`apps/struct-viewer`'s spec); the config's default is `embedded` in a page and `node` outside one
(no `document`), and an embedding given no list or page outside a page keeps none for `url`, `file` and `link`. Tests
read through the fixture adapter, which never reaches the network: `fixture:` locations read (a location with no host is
not judged as one), a public host only when a test names it, redirects refused. Why any public host in the browser, for
every origin: reading public data without credentials is what a viewer is for, and a file naming a public host can do no
more than the person could; the harm is reaching what only the opener can, so the private network stays refused for what
a file, a URL parameter or a link names (a page's reads into the person's own network). A host is judged by its name
only: a DNS name is never resolved, so a public name pointing into the private network is not caught (the browser's own
private-network rules are the guard there). Why Node lists hosts: a server fetching what a file names is server-side
request forgery.

### Options

Who wants less sets them, one policy per origin under `config.security.<host>` (`StructSecurityPolicy`): `hosts` (a
list, or `'any'`), `unknownHosts` (`'refuse'`, `'ask'`: the file's prompt, Allow once; `'allow'`), `privateNetwork`
(`'refuse'`, `'allow'`), `credentials`, `redirect`, `maxBytes` and `timeoutMs`; besides them `base`, `root`,
`dataUrlMaxBytes`, `bounds` and `linkCommands`. `embeddedSecurityDefaults({ hosts })` (or `{ page }`, the page's own
host) is an embedding's list for `url`, `file` and `link` origins. A refusal names the option that would allow it, at
the defaults in force ("… is not allowed (allowed by listing www.ebi.ac.uk in config.security.embedded.file.hosts, or
config.security.embedded.file.hosts: 'any', or config.security.embedded.file.unknownHosts: 'allow')"). Why: a person who
sees a refusal is told where to change it, without reading the code.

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
  checked before decoding. A URL's read is bounded by the read policy's `maxBytes` for its origin (1 GB a person's, as
  `dataFileBytes`), in the asset manager every read goes through (a body past it stops there,
  `struct.security.bound-exceeded`): `data.download` and every load's URL need no bound of their own; `dataFileBytes`
  bounds what is handed in (a file, data, base64), which the manager never reads.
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

## Persistence

A preference (theme, layout, keys, settings that differ from defaults) is kept per browser through the storage port; the
document (the scene, its looks, cameras, snapshots) is the session's. A preference is never written into a session, and
opening a session never changes a preference.

### Stores

| Store      | What                                                                                    | Budget (`config.persist.*`) |
| ---------- | --------------------------------------------------------------------------------------- | --------------------------- |
| `settings` | the settings areas' differences from their defaults, by area                            | 64 KB                       |
| `keymap`   | nothing the plugin keeps: the keys are `settings`' (`behaviors.core.behavior.keys`)     | 16 KB                       |
| `layout`   | the `layout` area                                                                       | 16 KB                       |
| `presets`  | saved looks, by id under an index                                                       | 100 items, 2 MB             |
| `sessions` | sessions kept in the browser, by id under an index (`sessions.enabled`, off by default) | 20 items, 500 MB            |
| `restore`  | the light restore, replaced                                                             | 10 MB                       |

- A value carries its version and time. A reader migrates a known older version (`migrations[store][from]`), items too,
  and drops a newer or unknown one, or one whose migration throws, with one info line (`struct.storage.dropped`), the
  defaults used; a read never rejects for it.
- Preferences are written debounced (`config.persist.debounceMs`, 500), only what differs from the defaults. Dispose
  writes what is pending, then frees the key; a preference written after it is dropped. Why: its timer would write after
  the key was free, over the plugin made again under it.
- **A save holds no value half dragged**: `session.save`, `session.keep-light` and `snapshot.add` `awaitsEdits` (ui
  commands §4.8): they wait for the open transactions to end before they queue, then read the engine's tree. Why before
  the lane: a transaction's last send queued behind the save would wait for it.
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
  headless, never undone (effect `view`). Whether a store that keeps between visits is composed is
  `models.settings.keeps`, never read from a message. Only Forget everything asks: without `confirm` its check refuses
  it (`invalid`, `field: 'confirm'`); forgetting a preference store by `id` is refused the same way (`field: 'id'`). An
  empty `id` is no id: the whole store. Forgetting `settings`, `keymap` or `layout` resets the running values of their
  areas: what is shown is what is kept.
- `settings.get({ area? })` and `settings.set({ area, values })`: preferences only, never an undo step and never safe. A
  patch is checked deeply by its area's params (`@molstar/ui`'s `checkArgs`: unknown names fail with the allowed keys,
  values out of range with the range); "already so" is `changed: false` and keeps nothing. A kept area that no longer
  fits its params is dropped with one line (`struct.settings.dropped`).

## Extensions

The extension host (`src/extensions/`): an extension is a feature from another package (plugin › Composition), eager or
lazy, composed at creation or mounted at run time. `plugin.extensions` lists each (`ExtensionInfo`: id, title, `lazy`,
`mounted`, `state` `stub` | `loading` | `loaded` | `failed`, the last failure), loads a lazy one (`load(id)`, what first
use and Retry run; never throws: `{ ok }` or `{ ok: false, code, message }`, `code` a catalog code; an id unknown:
`struct.extension.unknown`) and mounts one (`mount`). Built features reach it through `StructFeatureContext.extensions`
(a lazy owner's `load`, the session part: none until the host loads). The host's code is its own chunk: loaded at
creation only when the composition has a lazy part or an eager extension with a hook or a session part, else at the
first `mount`. Why: a composition without extensions carries only the stub check and the facade.

- _*An extension package's Struct* parts are entries of their own_* (`./struct-plugin`, `./struct-viewer`, their
  `src/struct/` modules), never imported by its v5 modules: the v5 viewer composes an extension through its v5 entries
  (`behavior`, `ui`), so it never loads Struct*, `@molstar/ui` or the extension's panel. `biome.json` checks both ways:
  a Struct* part imports only core, model, the Struct* plugin and viewer and ui (per extension), and an extension's v5
  modules none of these nor its own Struct* parts (all extensions). Why: the author (2026-12-02), "make sure this stays
  separately importable so that the V5 viewer composition doesn't import these".
- **An extension's context is the narrow one** (`StructExtensionContext`): no engine, no guards; `checkpoint.add` only
  (a level of what its commands keep, so a step's Undo and a failed group put it back; its removal on the part's `init`
  disposal); its `commands` the manager's `run`, `group` and `registered` by id, so a lane command of its own composes
  others in a `group` as a feature's does (Commands, Runner); its behaviors' owner is its id. A lazy built-in (a stub in
  `features`) gets the built-in's context when it loads.
- **What is applied at run time** (a lazy load, a mount): `engine`, `engineHook`, `models` (`models.ext[id]`),
  `commands` (its overrides applied), its menu part (`groups`, `menu`), `init`, `behaviors` (their overrides applied),
  `formats`, `session`. `settings`, `labels`, `presets` and `loadActions` are read once at creation: an extension
  bringing them later is told so once (`struct.extension.not-applied`, a warning) and they are left out. The rule (slice
  2): a lazy extension declares its settings area and label sources in its stub, or the composition refuses those parts
  on it. A read seam (`assets`, `readPolicy`) is a built-in's only: `struct.compose.policy-not-built-in`.
- **All or nothing** (EC-220): an activation checks first, then runs in that order; a throw anywhere undoes what it did,
  in reverse (`init`'s disposal, then every behavior it owns, those `init` registered before a throw too, the menu part,
  the commands, the models, the hook and the registrar), and fails `struct.extension.failed`
  (`"<id>" could not load: <message>`); a coded composition error passes as it is. A removal (disposal, unmount) runs
  the same undo.

### Trust

- **Extensions are trusted; files are not.** An extension (eager, lazy or mounted) is code the host composed: it runs in
  the page as the person, with the person's reach (its commands, its views in the viewer's places, its engine hook).
  There is no sandbox: the narrow context keeps extensions off the plugin's insides, not off the page. What is judged is
  what comes in as data (a file, a URL, a session, a link: plugin › Security), never a composed part. Why: an extension
  is chosen by the host like any dependency; isolating it would cost every place a message boundary for no gain against
  code the host already runs. A host that loads extensions it does not trust is outside this model.

### Engine hook

- **`engine` and `engineHook` are an extension's only routes to the engine.** `engine` (registry entries, dynamic
  behaviors, config items) is composed into the engine spec at creation (plugin › Engine); a lazy or mounted one's goes
  through the registrar when it activates. `engineHook({ engine, registrar, models })` runs once, at creation (an eager
  extension, before the features' `init`) or when it loads or mounts; it may be async and may return its own undo.
- **The registrar** (`EngineRegistrar`, `engineRegistration`): `registryEntry` (the engine's `register`: checked against
  what is registered, a conflict throws and changes nothing; undone exactly), `behavior` (a cell of the behavior tree in
  its category; a cell that fails fails the activation; deleted when it goes), `config` (a stack per item and engine
  over the value before the first: one extension's undo leaves a later one's value, the last puts back the earlier
  value), `add(undo)`. Everything is undone in reverse when the extension goes; twice is once. Why: the list of
  extensions with a hook is the list of what must move when the engine is replaced, and nothing an extension did
  outlives it.
- A MolViewSpec runtime extension has no registrar method yet (the runtime has no registry of its own): TODO.

### Lazy

- **A stub composes** (F-COMPOSE-5): `LazyStructExtension.stub` declares its commands (each whole but its run, ui's
  commands §4.2.1: `params`, `when`, `icon`, …; without an `effect` the first run replays), behaviors (id, label),
  formats, generated prefixes, menu prefixes, sequence tracks (id, label, `auto`), its command `areas`, its color
  `themes` (name, label, category), its `presets` (pure choices), its label lines (`labels`: id, priority, group), its
  target `keywords` and `session` (`kinds`, the `v5` transformer ids it translates). The themes are in the catalog from
  creation and a theme of these named (a preset's, a pick, a document's) loads the part first (Themes › On demand); the
  presets, keywords and labels are composed at creation (a label's line is the loaded part's, none before; a preset's
  `after` runs the part's commands, so applying it loads the part: Presets › Apply). Why: what the start must offer (a
  model colored by its confidence on load, v5's presets and queries) without the part's code. Its commands are
  registered as proxies (an override's `null` leaves one out, a patch's title and key apply): listed, keyed, run.
  Declared `params` are checked before it loads (wrong args: `invalid`, nothing loaded) and open the menu's form as a
  loaded command's do. Its formats are listed `lazy`; its kinds and v5 ids are known to the session; its behaviors'
  overrides are checked at creation and applied when it loads.
- **Its menu prefixes** (`stub.prefixes`: `char`, `title`, `placeholder`; a palette prefix is a place, its label
  declared) are the menu's from creation: typing one loads the part (a row says it is loading; a failed load says why,
  its row retries); its `changed` is `plugin.extensions.list`, so as the part lands its rows are the loaded part's
  prefix of that char without a keystroke, and none when the loaded part brings no such prefix.
- **First use loads it**: a run of one of its commands (the plugin's `run` loads first, then runs: one outcome, the
  loaded command's), from the menu, a key or a group (the stub's own run: with a declared `effect`, the runner's run in
  its lane, which loads and runs the loaded command in place, its `check` first: one run, one outcome, its signal, so a
  cancel while it loads runs nothing; without, beside the lane, a load then a replay through the manager with the
  caller's signal, a group's run joining the group: two outcomes, the stub's and the replay's), a file of its format
  (plugin › Loading › Formats), a session naming its kinds or v5 transformers (plugin › Session › Extensions),
  `plugin.extensions.load`, a place's Retry. Calls while it loads share one load. The load is a task (`models.tasks`,
  `Loading <title>`).
- **Checked against the stub** before anything changes (its id, behaviors, formats, prefixes, session kinds with its
  transformers' kinds, v5 translators, sequence tracks: one it does not declare), and its commands once made (one
  undeclared, or one declared and missing): `struct.extension.stub-mismatch` naming them.
- **A failure keeps the stub** (EC-220): the state `failed` with its error, an error issue in the log naming the
  extension, the call `failed` with `detail.code` the failure's; the next use retries (no background retry). A chunk
  gone after a deploy (the bundlers' "dynamically imported module" errors) is `struct.extension.stale`: "A newer version
  is available: reload". A plugin disposed meanwhile: `struct.plugin.disposed`; the part unmounted meanwhile:
  `struct.extension.unmounted`; either way what the load did is undone. Disposal never waits for a chunk.
- **A loaded command's effect is its stub's** when the stub declares one, else `struct.extension.stub-mismatch`.
- **Session kinds** a stub declares are names; a transformer's kind is the language's (`stand.marker` is `stand:marker`,
  the engine's `ms-plugin.x` is `x`; plugin › Session › Data), checked so against the stub: the kind a session's node
  has is the one that loads the part. Its `session.properties` (custom property names) load it for a session whose
  properties node names one (plugin › Loading › Hierarchy).

### Mount

- **`plugin.extensions.mount(extension)`** (F-COMPOSE-6): an eager one activated at once, all or nothing (its failure
  rejects); a lazy one declared as a stub (its commands, its formats `lazy`, its kinds). Resolves with its removal: an
  async function that undoes what it registered (the stub's too); twice is once. An id composed or mounted fails
  `struct.compose.duplicate-id`; a dependency neither composed nor loaded, `struct.compose.missing-dependency`; a format
  id another part reads, `struct.extension.duplicate-format`; after disposal, `struct.plugin.disposed` (before any host
  is made). A lazy mount is all or nothing too: a stub whose formats fail takes its commands back.
- **Concurrency**: one host per plugin, whatever asks for it at once (its creation memoized; disposal meanwhile disposes
  it). An id is taken from the moment its mount starts: a second mount of it is refused (`struct.compose.duplicate-id`)
  until the first ends; a failed one frees it. Loads of one part share one load.
- **Dependent mounts**: a mounted extension's `depends` are kept; the removal of one another mounted extension needs is
  refused (`struct.extension.in-use`, naming it) until that one is removed. Disposal removes in reverse order of
  mounting, so dependents go first.
- A mounted extension's commands are registered and unregistered with the manager; its format list entries come and go
  with it (`FormatRegistry.add`), the list read again once its engine readers are gone.

### Places

The places' contracts as a headless model (`PlacesModel`, `src/extensions/places.ts`; the viewer draws them): the one
list (`PlaceNames`, the design's places in kebab case) and each place's rules (`PlaceContracts`).

- **What a place shows** (`shown(place, ctx, watch?)`): its entries in the order added (the viewer's built-ins first,
  then each extension's as composed), each whose `when` holds for the context, asked again for each (EC-40, EC-222). A
  `when` may return a state: read now and given to `watch` with the entries' `version` and the owners' list, so a view
  that follows them asks again when outside state changes (EC-40). A `when` that throws leaves the entry out, said once
  (`struct.place.when-threw`, a warning; EC-123, EC-321).
- **A lazy owner's entry** (added as a stub) shows as a placeholder (its label, the owner's state, its error, `retry()`:
  `plugin.extensions.load`) until the owner loads; then only its loaded entries show (EC-220). A loaded entry with the
  stub's id (`<owner>.<kind>.<name>`) takes the stub's place in the order, and a place open on the id stays open on it.
- **The viewer holds its places here** (viewer › Places): every entry, the spec's then each viewer part's by its id; a
  per-context place is read with `shown`, a lazy viewer part's Scene other rows are its stubs. The order lists and the
  overrides stay the viewer's (`resolvePlaces`), and so do the rules its shell keeps (one card at a time, a corner's
  cap, a conditional tab giving way, EC-209): `open`, `close`, `active` and `grouped` are the contracts' model, not
  wired to the shell yet (TODO). The owners' list it reads is the viewer's: a lazy part reads `loading` until its viewer
  part's rows are in too.
- **Exclusive places** (a card, a tool mode, an export output, the rail's tabs): `open` closes the one before; `close`
  ends it. A conditional tab whose `when` turns false while open gives way to the one opened before it (EC-209).
- **Grouped places** (a canvas overlay by its corner): each group's first `maxPerGroup`
  (`viewerSpec.overlay.maxPerCorner`, 2) shown, the rest behind its button.
- An entry id twice fails `struct.compose.duplicate-id` (but a loaded entry over its stub's); `add` returns the removal
  (an unmounted extension's entries), which forgets their `when` warnings.
