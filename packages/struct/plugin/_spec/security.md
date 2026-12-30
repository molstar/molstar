# Struct\* plugin: security, persistence, extensions

Part of the specification indexed in [README.md](README.md).

## Security

### Origins

- Every read has an origin: `person` (a gesture), `host` (the host's code), `url` (URL parameters), `file` (a location
  inside an opened file), `link` (a command link). `script` reads as `person`. A read with no scope (an engine behavior
  fetching on its own) is `file`, the strictest, but for what a cell was let read before (Policy, Reads again). Why: a
  file's locations are judged as the file's, never as the opener's.
- **A run's origin travels with the run, not the lane.** The link guard judges the run's own origin (`options.origin`,
  its fourth argument). A run in a group, or given the signal of the run or the group it is part of, has no more than
  that one (Commands › Runner, An inner run; given neither, nothing says what it is part of). Engine reads during a lane
  run take that lane run's scope (`runner.scope()`: only lane runs write the engine). Every run's command gets
  `ctx.assets`, the policy-checking manager bound to the run's own scope (`forScope`): a `view` or `read` run beside the
  lane is judged as itself, never as the lane, and never as the strictest `file` when it has its own origin. A read with
  no run at all is `file`. Why: a link's read must never borrow a person's lane, nor a person's run a link's.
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
  and `blob:` (only the plugin's own, and any the host names: it is a page's own memory).
- **Judged as read**: the location's scheme, whether it is relative, and the `data:` and `blob:` branches come from
  core's result (`checkLocation`'s `url` and `relative`), never from the raw string: the parser drops controls and tabs
  (`"\u0001https://…"`, `"ht\ttps://…"`, `"da\nta:…"` are what they read as). Why: a check on other text than the one
  read is no check.
- **The page's own** (an app's or an embedding's plugin with no `base`): relative locations resolve against the page
  (`<base>` where it is on the page's origin), read at each judgement. An absolute location on the page's own origin
  (scheme, host and port) is judged as the relative one it equals, so over `http:` and on a private host too. What
  `person` or `host` names may be anywhere on that origin; `url`, `file` and `link` under the page's folder only.
  Nothing else gains (but for what the host names, Defaults): another host, port or scheme, `//host`, credentials in the
  location, a redirect to the page's origin, and a scene file's own address are judged as before; what the ordinary
  rules allow stays allowed. A `base` given is the only folder, for every origin. Why: a page's author names their own
  server's files first, and the page could fetch them itself; a link or a file must not pick among the rest of that
  server.
- **`folders`**: more folders whose files are the page's own, each by an address in it, for every origin, never a hop's
  target; a server's (`http:`, `https:`) only. The host's config alone names them, no document, address or session. Why:
  a page that names a scene file (`/data/story.mvsj` from `/lesson/1`) means its neighbours too, and the file cannot
  name them by itself.
- **The private network** (localhost, a single-label name, `*.localhost`, `*.local`, `*.internal`, `*.home.arpa`,
  `*.lan`, a trailing dot dropped, loopback, link-local, RFC 1918, shared, benchmarking, multicast and reserved IPv4,
  unique-local IPv6, and IPv4 inside IPv6: mapped, NAT64, 6to4) is refused where the origin's policy says, unless the
  host is listed, and before any prompt: a file's opener is never asked to allow a private address. A relative location
  is the page's own and is not judged as a host.
- **The manager**: `policyAssetManager(inner, policy, { scope, onRefused })` wraps the `assets` port's manager;
  `resolve` of a URL is judged before the inner manager is asked, and the inner manager is told the grant's credentials,
  redirect rule and `maxBytes` (the stricter of the caller's and the grant's), and `referrerPolicy: 'no-referrer'` for
  origin `file`: the server a document names is not told whose page reads it, whatever the host's policy; a read past
  `timeoutMs` rejects (core's `bounded`) or past `maxBytes` is `struct.security.bound-exceeded` saying the bound
  ("larger than the 50 MB this viewer reads"); the engine reverts the node of a failed read and its reason with it, so
  `refusalOf(location)` keeps the latest bound's refusal and the load that asked fails with it, not with "nothing was
  read". Files the person picked pass. `check(location, origin)` answers without reading, so a view disables an action
  before a press (`plugin.models.readPolicy`, the security feature's: an extension's row disables its fetch with the
  reason).
- **One file with another** only when all is the same (`readKeyOf`): the address, the body, the headers, and how it was
  read: its credentials, its redirect rule, and whose policy it was (the origin). A read of another kind is judged as
  itself and makes its own (`ownOf`, `ResolveOptions.partition`), beside what is held; refused, it gets nothing. Bytes
  given to the manager (`set`: a file, an archive's entry) are no read's, and served to whoever is let through. Why:
  what the host read with cookies was given to a stranger's document that names the address.
- **`withFailed(failed, work)`**: a read in `work` of a URL its caller just read in vain, a document's files before its
  lane (plugin › Loading › MolViewSpec), fails for that reason and is not asked for again. It is judged first, as any.
- **Reads again** (`security/grants.ts`): an undo, a redo and a rollback evaluate cells outside any run. A cell reads
  there what a run let it read, as that run (`ReadGrants`: the transform's params object → the request, its address,
  body and headers → the first scope), and anything else as `file`. The record is no pass: the policy in force judges it
  again (the hosts, those the scope allowed then and still allows, redirects). A read in a run is the run's to judge,
  whatever is recorded, but for a document's writing: a cell that is not as the document says reads by its own record,
  else as `file` (`whileSaid`; `@molstar/mvs` › load.md §7, Trust). Params that keep the object without reading (a
  renamed download) take its record (`evaluated`). Why the params object: it is the same as long as a cell comes back by
  the history, and another when anyone edits it, a file says it or a session is parsed; a ref and a version a file could
  write. Why by request: one cell reads several (a manifest and what it names, a theme's data by the addresses a file
  named), and params changed in place must not name another. Which cell reads is the state's `evaluating`.
  `StateObject.Null`, which many cells share, has no record. What the policy lets through is served from the files the
  step holds (`again`, `KeptFiles`; plugin › History, Files of a step), by the same key, before any server is asked.
- **Steps**: a step of the story holds what others may have said, and any run may show it (a person's, a script's, the
  clock during somebody's run). What it evaluates reads what it was let read when the step was listed, else as `file`,
  never as who shows it (`ReadGrants.keep`, by the transform's version, for as long as steps are listed). A file being
  opened reads its first step as itself.
- **The canvas's images** (`security/canvas-owner.ts`): **every read has an owner**, one no cell makes too. A canvas
  reads the images its look names (the background's image, panorama or a skybox's six, the panorama that lights the
  scene) at its next draw, and again long after (a canvas attached later, a lost context, an image exported), so whose
  run happens to go on says nothing. It has its own view of the manager (`PolicyAssetManager.forCanvas`, given to the
  canvas host), which asks who named the address (`CanvasOwner`): never the running command, and `file` where nobody is
  known.
  - An owner **per address**, not per background: the other five faces of a stranger's skybox stay the file's when a
    person changes one. Kept by the background's own object, as the look, its history, a step and a document's record
    hold it: what an undo gives back is that object, what a file says is another.
  - **The background's and the light's are kept apart** (`CanvasImages`): each names its own, and a change of one says
    nothing of the other. An address both name, shown or being written, is read for the one that is trusted: it is one
    image, and a person may read it anyway.
  - **A background being written says only whose its own addresses are** (`as` takes it with the write). Why: while an
    app's is written the canvas may read a file's light too, which must not become the app's.
  - The canvas's own light object keeps the look's owner too (`drawn`): a story's step says nothing of the light, so it
    is made with the object the canvas has, and a person's light would else be the story's file's. Whose that object was
    before does not count: the canvas keeps its own where it is given an equal one, a file's in place of a person's.
  - **A command names what its patch says** (`canvas.set`), a control what its gesture changed (it sends the style
    whole; compared with the style the gesture, or its group, began with, so what a cancel puts back nobody named). An
    address shown already keeps its owner; named by a person or the host it becomes theirs and is read again at once, a
    step of its own when nothing else changes.
  - **A step, a frame of a transition** is owned from when it is listed (`stepImages`), by the file being opened with
    the hosts it was allowed, or by who had named the image. The engine tells each such write where it is made
    (`state.snapshotCanvas`), whoever asked for it and when: a seek, a play, the engine's own animation, a video.
  - A look a file opens is the file's, the same address too; the defaults' images are the host's.
  - Why: judged by the run that is there, a person's undo, seek or next update would read what a stranger's file names,
    and the app's own image would be refused outside a run. The background as light is the background's images. No other
    thing of a canvas or a representation reads by an address (a font is the page's, a texture's bytes a cell's).
- **A particle pack by address** is read by single requests through the manager (`openRequests`, core's assets spec
  §10): its address judged once, as it is opened, then each request under the grant's credentials, redirects and time.
  The size bound is a range's, not the pack's: a pack of many GB is read a part at a time. The run that opened it ends
  its requests while it lasts; a tile read later is no run's.
- **Nothing goes past the manager**: `fetch`, `XMLHttpRequest`, `WebSocket`, `EventSource`, `Image` and `Audio` are a
  lint error in the layers, the engine and Struct\* (`biome.json`; by `globalThis` or `window`, `sendBeacon`, and in the
  extensions: `scripts/workspace/direct-reads.mjs`, which names the known ones), but for core's own reads under the
  manager, the decoding of an image already resolved and an upload the person asks for. A test opens a session of every
  kind that has an address in its params. Why: one `fetch` in the engine let a stranger's session ask any host.
- **What ends a read**: the caller's signal, the plugin's stop, and for the engine's own reads the stop of the runs that
  write it (`runs.signals`), whatever the manager does with its signal (core's `bounded`). It rejects as aborted (core's
  `Task.Aborted`): no failure, so no log line and no Retry. A run's `ctx.assets` does not end with the run: runs share
  reads made through it, so a run gives its own signal to a read that is its own, and to what reads with none (a custom
  property's attach) a manager that has it (`stoppedBy`). Why: a task's abort is seen between a download's chunks only,
  so Cancel waited for a slow server. Two callers of one download: the one stopped leaves, the other gets it (core's
  §8).
- **No body or headers** from `url`, `file` and `link` origins (or none): a file must not make its opener POST or send a
  header. Refused, `location-refused`.
- **The engine's own `fetch`** (a density server's header, the EMDB and PDBe APIs, a state's snapshot) is answered by
  the policy-checking manager (`routeEngineFetch`, by the security feature's `init`, per plugin; its disposal puts the
  engine's own back only while the routed one is still there). Why: the engine never fetches unjudged.
- **Bound reads** (`bindScope(prefix, scope)`): the engine's reads under a prefix judged as a scope bound to them (a
  density stream's, by the origin that set it up, while its cell is its own), the latest binding winning, before the
  running command's scope; a run's own view (`forScope`) is never bound.
- **The inner manager's errors** are rethrown with their locations redacted (`redactText`), the original as `cause`.
- **Redirects**: a redirect is a new read. A manager that follows by itself cannot re-judge a hop, so the grant says
  `follow` only where no hop could reach what the policy refuses (any host, private network allowed); elsewhere `error`,
  and a network port that follows hop by hop judges each with `checkRedirect`.
- **A refusal is an issue on its source**: inside a read it rejects with `SecurityRefusal` (its `code`, `reason`, and
  the location whole in `detail`); the load that started the read reports it and the rest of the file loads.
- The plugin's own readers (Seq\*'s `AssetReader`, archives) are `policyReader(manager, scope)`: core's reader shape on
  the same manager. Relative locations are not read through it.

#### Packed files

A page may have its files with it (`packed-files.ts`, `@molstar/struct-plugin/packed-files`; the table alone, with no
reader, `packed-base.ts`): `globalThis.molstarPacked`, a table from the address a file is read from to its bytes
(`base64`) or to the file beside the page (`file`), written by the page's own script before Mol\* starts. `domPorts()`
then gives `PackedAssets`, an asset manager that reads the table and asks the network for any other address, so every
host in a page has it, and what a scene says is unchanged.

- **The policy stays outermost**: an address is judged as with no table, then the table answers. Nothing the plugin
  reads can add to the table.
- **A page from a disk** has no address, so its relative locations were refused. With a table they resolve under
  `PackedBase` (`https://packed.invalid/`, a name that no host can have), from the table alone: one it lacks fails by
  its name and is never asked for. No `file:` location is read.
- **Requests with a body, and single requests** (`openRequests`: a particle pack by address) are never the table's.
- **`files.get(address)`** is for the page's own scripts: the table, else `fetch`. No policy judges it.

### Defaults

Each is `config.security.<host>`, one policy per origin. The browser's two (the app's and an embedding's) allow by
default; the options are for who wants less (below):

|                                 | app                                                                     | embedded                                      | Node                                                   | tests                                  |
| ------------------------------- | ----------------------------------------------------------------------- | --------------------------------------------- | ------------------------------------------------------ | -------------------------------------- |
| schemes                         | `https:`, `blob:`, `data:`, the page's own (Policy); `http:` for `host` | the same                                      | `file:` under the root; `https:` when hosts are listed | `https:`, `fixture:`, `blob:`, `data:` |
| hosts for `person`, `host`      | any                                                                     | any                                           | listed                                                 | those a test names                     |
| hosts for `url`, `file`, `link` | any                                                                     | any; an embedding's list (`hosts`, or `page`) | listed                                                 | those a test names                     |
| private network                 | refused for `url`, `file`, `link`                                       | the same                                      | refused unless listed                                  | as the app                             |
| credentials                     | `omit`                                                                  | `omit`                                        | `omit`                                                 | `omit`                                 |
| redirects                       | `follow` (see Policy)                                                   | `follow`                                      | `error`                                                | `error`                                |
| unknown hosts of a file         | `ask` (with a list)                                                     | `refuse` (with a list)                        | `refuse`                                               | `refuse`                               |
| one read                        | 1 GB, 600 s                                                             | 512 MB, 300 s                                 | 1 GB, 600 s                                            | 1 GB, 600 s                            |

The app says `app` (`apps/struct-viewer`'s spec); the config's default is `embedded` in a page and `node` outside one
(no `document`), and an embedding given no list or page outside a page keeps none for `url`, `file` and `link`. Tests
read through the fixture adapter, which never reaches the network: `fixture:` locations read (a location with no host is
not judged as one), a public host only when a test names it, redirects refused. Why any public host in the browser, for
every origin: reading public data without credentials is what a viewer is for, and a file naming a public host can do no
more than the person could; the harm is reaching what only the opener can, so the private network stays refused for what
a file, a URL parameter or a link names (a page's reads into the person's own network). A host is judged by its name
only: a DNS name is never resolved, so a public name pointing into the private network is not caught (the browser's own
private-network rules are the guard there). Why `http:` for the host alone: its page could read it itself (a page over
`https:` could not, and the browser says so); from anybody else an address in the clear is a mistake or a trick. Why
Node lists hosts: a server fetching what a file names is server-side request forgery.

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
  `host-unconfirmed`); requests wait in order, the open's signal and disposal cancel. With nobody to ask the answer is
  no at once, its message naming the hosts and the options that allow them: somebody is a follower of `pending` (a page
  or a test that asks in its own way) or a prompt that says it is on the screen (`drawn`, following `shown`). The last
  follower gone while one waits, a prompt on the screen is told of it again, else the answer is no. Why: a page without
  the prompt, or with it in a hidden tab, waited for ever. Headless and embedded refuse per read instead.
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

- **A query's regular expression** never reaches JavaScript's own engine, which goes back over a text and cannot be
  stopped, but where code wrote it. Core's `Pattern` (`@molstar/core/util/pattern`) runs all the states of a pattern at
  once: letters times states, never more. It answers as `RegExp` does (held to it by a fuzz) and refuses by name what it
  does not run: a look ahead or behind, a group's text again, `\p`, flags in a group, `v`, over 2,000 states. Why no
  judging of patterns: three readers of what is safe each let one through, and refused ordinary ones.
- **Whose it is** goes by the call, never by its text: `MS.re` marks the object it makes, `trustPatterns(expression)`
  one the caller answers for (a MolViewSpec document read as the page's own), and these run in `RegExp`. No file, link
  or text of any language can hold the mark, and a copy loses it: what is not known is bounded
  (`struct-query-language`'s `language/regex`, where `core.type.regex` is compiled).
- **A query's work is bounded** over all its atoms and patterns (`QueryContext.spend`, `@molstar/model`'s
  `query-work.ts`): 10 million steps, 0.15 to 0.4 s, and 150 for each atom of the structure. A step is a letter of a
  pattern times its states, or a call at an atom; the calls count too, for a thousand comparisons take as long as a long
  pattern; so do the sets of atoms a query makes, the surroundings it looks up. Reading a pattern counts before it is
  read, 100 steps a letter; texts put together one for 8 letters. A pattern has 4,000 letters at most (the longest of
  the repository has 87) and looks through 100,000 letters of a text. A walk over the atoms whose calls are known to be
  too many is not begun. Past any of it the query ends with an error.
- **What says the same is asked once**, so the cost follows the distinct texts of a structure, not its atoms: a test
  that follows from an atom's chain, residue or name once of each, a pattern once of each text in a load, a long list of
  alternatives as one set (`script/runtime/query`: `columns.ts`, `simplify.ts`). Why: several hundred honest parts of a
  ribosome are to have ten times' room under a bound that still ends the hostile ones.
- **The queries of one load have one bound together** (`QueryWork`): 40 million steps and 10,000 an atom, about a minute
  for a ribosome, where the page has its turns meanwhile; 3,000 an atom where it has none. It belongs to one plugin and
  one change of its scene (`QueryWorkMeter`, `isUpdating`: a command, a load, a story's step, a Retry), found by the
  structure asked (`queryWorkOf`), never by the page: no other plugin has a part in it, nor a query run beside the
  change (a click, a command's target), and it ends with the plugin. A MolViewSpec's check has one of its own. Why: a
  thousand parts, each within its own, held the page for minutes; one bound a page let a load that waits for a file
  starve every viewer on it. The queries past it are failed cells with the reason, said once with how many; Retry or an
  edit runs one alone, in a session too, where they stay (`session/document.ts`); a document's next update asks them
  again. A light one (20,000 steps and one for four atoms) is run whatever the others took.
- **The page's turns** (`QueryTurns`): after 50 ms of the queries of a change, the next place where one can stop
  (between two cells; inside a query, between its atoms, sets and parts: `StructureQuery.ofParts`) lets the page answer,
  tells the load's row how far it is (cells made of those to make) and hears a stop: the queries left end at once, and
  the run is taken back as any that is stopped (`runs.signals`); a disposed plugin's end there too. A query that asks
  another anew for each atom and gives no turn ends after 6 million steps more. The order of the cells and of their
  events is that of one go, and an edit meanwhile waits: the state's update waits for the cell. A change with less than
  50 ms of queries has no turn. A frame of an animation has none (`QueryWorkMeter.asFrame`): half a picture is not
  shown; that is of its update alone, and one queued behind it has its turns. A task nobody hears (`isSynchronous`) has
  none, and the lower bound. What is not a query's (a file read, a surface, the reading of one text) is not in it. Why:
  what hurts is not a minute of work, it is a page that does not answer; so honest work is neither cut nor holds it, and
  the bound is the last stop.
- **The frames of an animation have one bound a second** (15 million steps, `frameShown`), which comes back with the
  time between them: past it the step stands still and says so (`struct.snapshot.too-heavy`). Why: each frame within its
  own would take all of the page's time. A recording waits for each and is not held.
- **A selection's text is read in a time that grows with its length** (`struct-query-language`'s `language/bounds.ts`):
  600,000 letters (a list of 20,000 residues, each with its chain) and 200 parts in one another at most, in every
  language; a chain of `or` or `and` is one call or halves of it, never each in the one before; what a grammar tries
  again at a place it remembers (`remembered`); a text over 2,000 letters that is not read is said by its place alone,
  for what is explained looks back over all of it. A fuzz of each language, in a process of its own that is ended, holds
  it (heavy).
- What fails so loses that one part, said in words, never the whole: in a session its cell
  (`struct.session.cell-failed`, saved again as it was), in a MolViewSpec a selector with a refused pattern selects
  nothing and a primitive placed by it is left out (`struct.mvs.selector-field`), a link's command answers with it.

### Text

- Text from data is plain text: C0 controls but tab and newline, DEL, C1 controls, the bidi embeddings, overrides and
  isolates are stripped; a label is cut at `labelMaxChars` code points with `…`, the full text kept for the hover; text
  that reads as a sentence is quoted (`quoteText`). In a line of words (the selection's, `describe()`) a name is
  `nameInWords`' and a text `oneLine`'s: no line break, nothing unseen (a joiner stays inside a word of a script that is
  written with it), cut between whole characters. They are cleaned where a name becomes words, not at each message: a
  scene node's `label`, the selection's words, the hover's lines, what fills a catalog message (`codeMessage`), the
  parts' issues. A new message made of these cannot forget. Nothing here builds markup: the views draw it as text nodes.

### Redaction

- A location in a message, an issue or the log is written without credentials, query and fragment
  (`https://host/path?…`; where the path names no file, with what of the query does, `https://host/get?id=1cbs&…`: short
  plain values of the parameters known to name a file or an entry, core's `queryInWords`), a `data:` or `blob:` location
  as its scheme, a `file:` one as the file's name (its folders say whose it is); the whole location stays in the issue's
  detail, for the host, never in a toast or a session. `redactText` does it for every location inside a message; an
  address inside an address (a proxy's) alike. A label is `locationName`'s, the file's name (plugin › Loading, An
  address in words). Why: a URL's query carries tokens. An error's `detail` is the host's too: the log has it by
  `redactText`.
- **Where a text leaves the plugin it is cleaned**, not where it is put together: a coded error's message as it is made
  (`codedError`), any other a run throws and a run's answer (the runner), the Log's entries and the issues
  (`StructLog`), a scene node's label and error (`StructSceneModel`), a load's and a step's label. A model that reads a
  cell's label itself cleans it there. Why: a label may be an address (a session's, a renamed download's), and each
  message that forgot was one more leak.
- **A session never holds `user:password@`** (`withoutPasswords`, an address inside an address alike, however often
  encoded, a step's `source` and a text's addresses too, `withoutPasswordsIn`, a parameter's without its `//` too:
  `?u=user:password@host/x`), saved, kept for the next visit or restored; opened, such a file is asked for without them.
  A save that left one out says so (`struct.session.password-left-out`); the classic `.molj`, `.molx` and upload go by
  the same rule (`PluginStateSnapshotManager.toJson`) and say it in the log. The open scene keeps its own. **A query is
  kept**: the file is not read without it. A save whose address has a parameter that looks like a key or a token
  (`token`, `X-Amz-Signature`, `sig`; `keysOf`) says so, in its message and as an issue (`struct.session.access-key`),
  by the parameter's name, never its value. One that may be a password with nothing to tell (`?q=a:b@c.d`) is kept and
  said too (`mayHoldPassword`, `struct.session.password-kept`): an address changed by mistake is not read again. The
  Log's Retry holds the arguments as given, in the page's memory alone. Why: a session is a file given on, and whoever
  has it has the key.

## Persistence

A preference (theme, layout, keys, settings that differ from defaults) is kept per browser through the storage port; the
document (the scene, its looks, cameras, snapshots) is the session's. A preference is never written into a session, and
opening a session never changes a preference.

### Stores

| Store      | What                                                                                | Budget (`config.persist.*`) |
| ---------- | ----------------------------------------------------------------------------------- | --------------------------- |
| `settings` | the settings areas' differences from their defaults, by area                        | 64 KB                       |
| `keymap`   | nothing the plugin keeps: the keys are `settings`' (`behaviors.core.behavior.keys`) | 16 KB                       |
| `layout`   | the `layout` area                                                                   | 16 KB                       |
| `presets`  | saved looks, by id under an index                                                   | 100 items, 2 MB             |
| `sessions` | sessions kept in the browser, by id under an index                                  | 20 items, 500 MB            |
| `restore`  | the light restore, replaced                                                         | 10 MB                       |

- **What is kept is `config.persist.keep`**, a switch a store: `settings` (every area's, none, or the areas named:
  `['device']`), `layout`, `presets`, `sessions`, `restore`. By default the settings and the layout: what is the same
  for any structure. Why: a viewer opens on what it is asked for, not on what the last visit had; what a person looked
  at stays on the machine only where the host says so. What is not kept works for the visit (a saved look "for this
  visit"), is neither read nor written, and an area not kept is left as it is by another tab's write; a session is
  refused (it is only for the next visit), the scene is not written. What an earlier composition kept of it is still
  listed and can be forgotten (which resets no value of the visit), and an area not kept here is written back as it was.
  An override that turns `core.behavior.keep-light` on without `keep.restore` fails the creation.
- **`keep.restore` is the light restore's one switch**: `core.behavior.keep-light` is composed (and on) with it only, so
  Settings offers no switch that keeps the scene in a viewer that does not. Nothing opens the kept scene yet.
- A value carries its version and time. A reader migrates a known older version (`migrations[store][from]`), items too,
  and drops a newer or unknown one, or one whose migration throws, with one info line (`struct.storage.dropped`), the
  defaults used; a read never rejects for it.
- Preferences are written debounced (`config.persist.debounceMs`, 500), only what differs from the defaults. Dispose
  writes what is pending, then frees the key; a preference written after it is dropped. Why: its timer would write after
  the key was free, over the plugin made again under it.
- As the page goes (the storage's `onLeave`) every preference not yet written is asked for at once, past the queue. Why:
  the queue starts a write once the one before it is done, and the page is gone by then.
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
  `formats`, `session`. `settings`, `labels`, `presets`, `loadActions` and the target keywords are read once at
  creation, an eager extension's as a feature's (`StructFeatureContext.parts`): an extension bringing them later is told
  so once (`struct.extension.not-applied`, a warning) and they are left out. The rule (slice 2): a lazy extension
  declares its settings area and label sources in its stub, or the composition refuses those parts on it. A read seam
  (`assets`, `readPolicy`) is a built-in's only: `struct.compose.policy-not-built-in`.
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
- **An added word gives a text no right it did not have** (plugin › Targets › Added words): the commands an added
  command runs, text or function, are runs of the group it stands in, so one that a link or a document runs reads and
  asks as the link or the document does. An argument is put into a command's text bound to what it selects or as a
  checked value, a text only inside quotes it cannot end: never read as a command.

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
  commands §4.2.1: `params`, `when`, `icon`, …), behaviors (id, label), formats, generated prefixes, menu prefixes,
  sequence tracks (id, label, `auto`), its command `areas`, its color `themes` (name, label, category), its `presets`
  (pure choices), its label lines (`labels`: id, priority, group), its target `keywords` and `session` (`kinds`, the
  `v5` transformer ids it translates). The themes are in the catalog from creation and a theme of these named (a
  preset's, a pick, a document's) loads the part first (Themes › On demand); the presets, keywords and labels are
  composed at creation (a label's line is the loaded part's, none before; a preset's `after` runs the part's commands,
  so applying it loads the part: Presets › Apply). Why: what the start must offer (a model colored by its confidence on
  load, v5's presets and queries) without the part's code. Its commands are registered as proxies (an override's `null`
  leaves one out, a patch's title and key apply): listed, keyed, run. Declared `params` are checked before it loads
  (wrong args: `invalid`, nothing loaded) and open the menu's form as a loaded command's do; a command without them is
  loaded before it asks, and the catalogue says `unloaded`. Its formats are listed `lazy`; its kinds and v5 ids are
  known to the session; its behaviors' overrides are checked at creation and applied when it loads.
- **Its menu prefixes** (`stub.prefixes`: `char`, `title`, `placeholder`; a palette prefix is a place, its label
  declared) are the menu's from creation: typing one loads the part (a row says it is loading; a failed load says why,
  its row retries); its `changed` is `plugin.extensions.list`, so as the part lands its rows are the loaded part's
  prefix of that char without a keystroke, and none when the loaded part brings no such prefix.
- **First use loads it**: one of its commands, from the menu, a key, a group or a host (its definition's `load`, which
  every way in waits for before it goes on with the loaded command: one run in that command's lane, one outcome, the
  caller's signal, so a cancel while it loads runs nothing), a file of its format (plugin › Loading › Formats), a
  session naming its kinds or v5 transformers (plugin › Session › Extensions), `plugin.extensions.load`, a place's
  Retry. Calls while it loads share one load. The load is a task (`models.tasks`, `Loading <title>`).
- **Checked against the stub** before anything changes (its id, behaviors, formats, prefixes, session kinds with its
  transformers' kinds, v5 translators, sequence tracks: one it does not declare), and its commands once made (one
  undeclared, or one declared and missing): `struct.extension.stub-mismatch` naming them.
- **A failure keeps the stub** (EC-220): the state `failed` with its error, an error issue in the log naming the
  extension, the call `failed` with `detail.code` the failure's; the next use retries (no background retry). A chunk
  gone after a deploy (`loadModule`, core's `util/load-module.ts`: the server has none; a network that failed is
  `struct.extension.failed`) is `struct.extension.stale`: "A newer version is available: reload". A plugin disposed
  meanwhile: `struct.plugin.disposed`; the part unmounted meanwhile: `struct.extension.unmounted`; either way what the
  load did is undone. Disposal never waits for a chunk.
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
