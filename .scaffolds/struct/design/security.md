# Security: opening files and links you did not write

## Intent

People open sessions, MolViewSpec and SeqViewSpec files and links that someone else made; hosts embed the viewer on
their pages and run the plugin on servers. A file must never make the viewer read what its opener did not expect
(another host on their private network, a server's own files), cost unbounded memory or time, run code, or run a
command that destroys or sends; text from data must never become markup. This draft is the policy the plugin applies
to everything that arrives from outside, and its defaults for each host.

The plugin's part: the asset policy (a wrapper over the `assets` port), the bounds, the link rules, the plain-text rule,
the codes. The viewer's: the one prompt for a file's unknown hosts, the Markdown renderer, quoting.

## Precedents

- **Seq\*'s security design** (`policyAssets` over the asset manager, defaults by host, bounds on everything a spec
  sizes, archive limits read from the central directory before inflating, escaping, links only through commands):
  taken whole; this draft applies it to sessions and MolViewSpec and adds origins and private networks.
- **Browsers' rules** (CORS, mixed content, credentials omitted by default, private network access): taken, no
  credentials unless the host says so, `https:` only for absolute locations in a browser, private-network addresses
  refused from untrusted origins.
- **The Mol\* plugin engine's snapshot descriptions** (Markdown with command links): taken, descriptions with links;
  not taken, links to any command.

## Decision

### Every read has an origin

A read is classified by who asked for it, and the policy is per origin:

| Origin | Who asked | Examples |
|---|---|---|
| `person` | the person, by a gesture | a typed URL or id in Home, a picked or dropped file, a pasted link they confirm |
| `host` | the host's code | `plugin.api.data.loadUrl(…)`, `createStructPlugin`'s loads, an app's preset |
| `url` | the page's URL parameters (anyone can make a link) | `?structure-url=…`, `?mvs-url=…`, `?snapshot-url=…` |
| `file` | a location named inside an opened file | a session's URL asset, an MVS `download` node, a SeqViewSpec source, an archive's entry |
| `link` | a command link in a description | `[Show the site](!focus-refs=lig)`, `[the pocket](!cmd=focus.set&target=A:12-40)` |

The origin comes from the scope of the command that reads (commands.md): a load command runs its engine work in a
scope carrying its origin, and the policy-checking manager (below) reads it from that scope, since the engine's
`resolve` takes no origin of its own. So a location a file names is judged as the file's, never as the person's who
opened the file; a read with no scope (an engine behavior fetching on its own) is judged as `file`, the strictest.

### The asset policy

**A policy-checking asset manager.** The engine's transforms read through `AssetManager.resolve`, not through a reader
(review 1, A3), so the plugin wraps the `assets` port's manager in one whose `resolve` judges each read by its origin
(from the command's scope) before delegating; the plugin's own readers (Seq\*'s `AssetReader`, the archive) sit on the
same manager. `policyAssets` and `ArchiveLimits` (Seq\*'s, promoted to `@molstar/core`, packages.md) give the rules and
the archive bounds. A read the policy refuses is an **issue on its source** (the cell, the node, the load), never an
exception; the rest of the file loads.

**Checked before a press.** The manager answers `check(location, origin)` without reading, so a view disables an
action whose read would be refused, with the reason (a PAE's Open on a host the policy refuses, extensions.md), rather
than failing after the press.

**Reads that bypass the manager.** Some engine and extension code fetches directly (`ajaxGet`, `fetchData`: structure
actions, volume streaming, validation reports, other extensions' services). Each is listed as found (slice 0 starts the
list, plugin-context.md) and moved onto the manager's `resolve` in the lane that wraps its feature or extension; until
moved, the plugin does not offer that path to a `url` or `file` origin (it is reachable only by `person` and `host`
commands), and the list is a row of the replacement list.

The list as slice 0's spike found it, with the lane of the slicing plan that wraps each:

| Where | The reads | Moved by |
|---|---|---|
| `@molstar/plugin` (core) | the volume-streaming header; the EMDB and PDBe APIs (`emdb.ts`); particle-pack range reads | slice-1, VOL-PART |
| `@molstar/plugin` (core) | the AlphaFold DB API | slice-1, DATA |
| `@molstar/plugin` (core) | snapshot upload, fetch and open-URL | slice-1, SESS |
| `@molstar/graphics` | `loadImage` and `decodeImage` accept URLs | slice-1, CANVAS |
| extensions | Model Archive (PAE, the AlphaFold DB) | slice-3, MA |
| extensions | Zenodo, G3D | slice-3, IMPORTS |
| extensions | SB NCBR (tunnels) | slice-4, INTER-TUNNELS |
| extensions | volumes and segmentations, its API client | slice-4, VOLSEG |

A read found later is added here by the lane that finds it.

```ts
interface StructSecurityPolicy {
  schemes: readonly string[];                    // absolute locations
  hosts: readonly string[] | 'any';              // per origin, below
  privateNetwork: 'refuse' | 'allow';            // localhost, loopback, link-local, RFC 1918, .local
  credentials: 'omit' | 'same-origin' | 'include';
  redirect: 'follow' | 'error';
  maxBytes: number; timeoutMs: number;           // one read
  unknownHosts: 'ask' | 'refuse' | 'allow';      // a `file` origin's host not in `hosts`
}
```

**Defaults by host** (each a configuration item, `config.security.<host>`):

| | the app (`apps/struct-viewer`) | the library in a page (an embedding) | Node (headless, a server) | tests |
|---|---|---|---|---|
| schemes | `https:`, relative, `blob:`, `data:` (bounded) | the same | `file:` under `root` only | none (the fixture adapter) |
| hosts for `person`, `host` | any | any | listed only (none by default) | none |
| hosts for `url`, `file`, `link` | any public host | any public host; restricted by the host's list (`hosts`, or `page`) | listed only | none |
| private network | refused for `url`, `file`, `link`; allowed for `person`, `host` | refused for `url`, `file`, `link` | refused unless listed | — |
| credentials | `omit` | `omit` unless the host sets it | `omit` | — |
| redirects | `follow`, re-judged at each hop | `follow`, re-judged | `error` | — |
| unknown hosts from a file | `ask` (one prompt) | `refuse` | `refuse` | `refuse` |
| one read | 1 GB, 10 min | 512 MB, 5 min | 1 GB, 10 min | — |

- **Defaults allow; options restrict** (the author, 2026-11-26: "allow things by default, and leave options for people
  who care about these"): a browser viewer, the app or an embedding, reads any public host; a host restricts by its
  list; the private network and the server's reads stay strict.
- **Why any public host in the app**: reading public data without credentials is what the app is for, and the browser
  already isolates it (CORS, no cookies sent); the harm is reaching what only the opener can reach, so private
  addresses are refused from origins the opener did not type. **Why Node lists hosts**: a server fetching what a file
  names is server-side request forgery.
- **A redirect is a new read**: its location is judged again by the same origin's policy. Until the network port
  follows hops one by one (slice-2), a read that could be redirected to a refused place is made with `redirect:
  'error'`, so a redirect fails closed for `url`, `file` and `link` (a browser reports a fetch failure, not
  `redirect-refused`): a known regression of the app until then.
- **A private address is refused before the unknown-hosts prompt**: the prompt never unlocks the private network (a
  prompt that did would invite a file to talk the person into reaching their intranet); `privateNetwork: 'allow'` is
  the host's.
- **A file's reads are the file's, inside any run**: opening a session or a file runs the reads it names under a scope
  narrowed to `file` (the hosts the prompt allowed), never the opener's; the runner narrows a scope for a piece of work
  and never widens one (`file`, `link` < `url` < `person`, `host`). A URL asset's request headers and body are not
  saved into a session (`config.session.keepRequestHeaders`, off): a token must not travel in a shared file.
- **A run's origin travels with the run**: the link guard and the reads of a run are judged by that run's own origin
  (its options, inherited by the runs a group or a lane run makes), never by whichever run holds the lane; the engine's
  reads during a commit take that commit run's scope, and a view or read run reads through a reader bound to its own.
- **The read policy is outermost**: no other part's read seam wraps it, and a plugin with the policy composed never
  reads around it (both are composition errors).
- **A plugin with no host named is `embedded`** (in a page or in Node): the strict column; the Node column is a host
  that names itself.
- **A location is judged as the reader will read it**: scheme, host and relative-ness come from the parsed location
  (controls, tabs and line breaks removed first, as a URL parser does), never from the raw text.
- **`data:` locations** are bounded (`config.security.dataUrlMaxBytes`); `blob:` only for blobs the plugin made (a dropped
  file).

### What an opened file may cause

- **Reads**, through the policy, as its origin `file`. Hosts not in the list: in the app one prompt for the whole
  file before anything changes, naming each host and what reads from it ("rcsb.org: 2 structures; files.example.org:
  1 volume"), with Allow once and Cancel; headless and embedded, refused with an issue per read (the file opens with
  placeholders, session.md, Opening).
- **No code.** A session, MolViewSpec or SeqViewSpec file never loads code: an extension it names must be composed by
  the host (a lazy stub the host listed may load its own chunk, composition.md); an unknown kind is a placeholder with
  an issue. No file holds a script that runs: the script console runs only what the person types, pastes or drops into
  it (F-EXT-CMDL-1), and a dropped script file opens in the console's composer, run by Enter.
- **Commands only through links, and only safe ones** (below).
- **Nothing sent.** No command reachable from a file uploads, posts or writes outside the plugin (a session's save to
  the storage port is the person's command, never a link's).

### Bounds on everything a file sizes

Refused with a coded issue before allocating (§bounded-work); each a configuration item (`config.security.bounds.*`).
The defaults below are the starting values; slice 1 measures them on the largest real sessions and MolViewSpec files
and raises any a real file passes:

| What | Default |
|---|---|
| a session tree, decoded | 256 MB |
| nesting depth (the tree, queries) | 512 (the tree core's reader bound), queries 64 |
| nodes in a session | 2,000,000 |
| one string (a label, a title, a description) | 1 MB; a label shown is cut at `viewerSpec.text.labelMaxChars` |
| snapshots in a session | 10,000 |
| issues kept for one open | 100 a node, the first 10 places per code |
| an archive | Seq\*'s `ArchiveLimits`: 1,000 entries, 256 MB expanded together (sessions: `config.session.maxHeldBytes`, 1 GiB, the one item for held files, owned by session.md), 64 MB an entry (data files: 1 GB), ratio 200 above 64 KB, names (no traversal, no absolute, no drive, no backslash, no control characters, ≤ 256, unique ignoring case), read from the central directory before inflating |
| a MolViewSpec document | the MVS runtime's bounds, mapped onto these where it has none |
| a v5 session | the same as a session after translation; its JSON before translation 256 MB |

### Links and on-load commands

- A command link (the engine's `!key=value&…` dialect, our commands as `!cmd=<id>&…`, in a snapshot description or
  Help; read through the link table, [markdown.md](markdown.md)) and a snapshot's on-load commands run
  as origin `link`. **Only commands marked `safe` run**: view effects and reads (`camera.*`, `focus.*`,
  `snapshot.apply`, `selection.set`, `highlight.*`); never a `commit` that
  removes, a load, a save, an export, a storage or settings change. The `safe` flag is on the command definition,
  checked by the registry's conformance suite (a `commit` command cannot be safe unless it only changes visibility).
- An unsafe link renders as plain text with its command named ("runs `data.load-url`: not allowed from a description")
  and never runs; the description's other links work.
- Web links (`https:` only) open in a new tab with `noopener`, `noreferrer`, showing their host on hover.

### Text from data is plain text

- **Labels, titles, entity and chain names, file names, MVS labels and tooltips, record titles from services,
  extension text, error details**: plain text in every view (text nodes, never `innerHTML`), quoted where it reads as
  a sentence (EC-229), control and bidirectional override characters stripped, cut at the configured length with the
  full text on hover.
- **Markdown** only where the format says Markdown (snapshot descriptions, MVS descriptions, Help): rendered by
  `@molstar/ui`'s Markdown component with HTML off, images and audio only through the asset policy (origin `file`)
  and bounded, links as above ([markdown.md](markdown.md)).
- **SVG and canvas text** (labels in 3D, exported SVGs) escaped by their backends.

### Extensions are trusted, files are not

An extension is code the host composed; it runs with the plugin's rights. It reads through the same policy (it has no
other `assets`), and its own text from data follows the plain-text rule (the places, extensions.md, render it as
text). A file can name an extension only as data.

### Errors

Codes under `struct.security.*`, issues on their source: `location-refused` (scheme, host, private network; the
location and the rule), `host-unconfirmed` (the person cancelled the prompt), `bound-exceeded` (what, the bound, the
size), `link-refused` (the command), `redirect-refused`, `credentials-refused`. A refused read never shows the
response's body.

**Locations in messages are redacted** {#redact-locations}: every message, issue and log entry that names a location
writes it without its credentials, query string and fragment (`https://host/path?…`), the full location kept only in
the issue's detail for the host, never shown in a toast or written to a session. Why: a URL's query carries tokens
(signed links, API keys), and the log and toasts are shown and copied.

### Tests

A fixture set of hostile files, each opened headless and in the app's policy, asserting the issue and that nothing
else changed: a zip bomb (ratio), path traversal names, 10,000 entries, a 20,000-deep tree, a 2 GB declared string,
a session and an MVS naming `http://localhost`, `http://192.168.0.1`, `file:///etc/passwd` and a redirect to them, a
description with `<script>`, `<img onerror>`, an unsafe link, bidi overrides in a label, a v5 session with a huge
JSON, a SeqViewSpec naming a local file. Each bound tested at its value and one past it. No test reaches the network.

## Defaults

What the policy draws is the default UI's: a refused read is a toast in the status line naming the location and why,
with Show (the Log); a link a description may not run stays text naming its command, muted, its reason in the tooltip
([markdown.md](markdown.md)); opening a file with unknown hosts asks once for the whole file, listing the hosts and what each serves, with Allow
once and Cancel ([views.md](views.md)). **Stories**: `Viewer/Snapshots` (Unsafe and unknown links); the hosts prompt is the stage's
bottom row (Allow once, Cancel), staying until answered: a toast another message replaces cannot hold a waiting open. **Precedent**: a browser's mixed-content and pop-up prompts.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `config.security.app` / `.embedded` / `.node` | the table above | the risk differs by host | a host's policy |
| `config.security.unknownHosts` | app `ask`; embedded and Node `refuse` | the opener decides once, a server never asks | `allow`, `refuse` |
| `config.security.privateNetwork` | refused for `url`, `file`, `link` | a file must not reach what only the opener can | `allow` for an intranet app |
| `config.security.credentials` | `omit` | a file must not read with the opener's cookies | `same-origin`, `include` (a host behind a login) |
| `config.security.read.maxBytes` | 1 GB (app, Node), 512 MB (embedded) | one large map or trajectory, not a page's memory | a host's |
| `config.security.read.timeoutMs` | 600,000 (app, Node), 300,000 (embedded) | a large download finishes; a stalled one ends | a host's; per call |
| `config.security.dataUrlMaxBytes` | 16 MB | small inline data only | a host's |
| `config.security.bounds.*` | the bounds table | refused before allocating | a host's, per item |
| `config.security.linkCommands` | the commands flagged `safe` | a description never destroys or sends | narrower per host |
| `viewerSpec.text.labelMaxChars` | 256 | rows and labels stay one line | a host's |

## Rejected alternatives

- **One policy for every read** (no origins): either a person cannot open their intranet file, or a link can reach it.
- **Ask for every unknown host, everywhere**: a server cannot ask, an embedding's page should not.
- **Label markup parsed as HTML** (`innerHTML` after a sanitizer): a label's `html` goes through an allowlist parser
  that builds nodes, so nothing unlisted is ever parsed by the browser (interaction.md, Label lines).
- **A safe list in configuration only**: the flag lives on the command, where its effect is known; configuration can
  only narrow it.

## Consequences

- packages.md: `policyAssets`, `AssetPolicy` and `ArchiveLimits` (with the zip reader's bounds) promoted from Seq\* to
  `@molstar/core`, one policy for both modules; Seq\* imports them from there.
- composition.md: the `assets` port is wrapped by the policy; a host passing its own manager passes its policy.
- commands.md: the `safe` flag on definitions; the origin on every run; `link` runs checked.
- session.md, formats.md: opening reads as origin `file`; the bounds row; the prompt before apply.
- views.md: the unknown-hosts prompt (not mocked: the prompt with two hosts, a refused link in a
  description, a label with bidi characters).
- Performance: the policy's check is a few string comparisons a read; the bounds read sizes before allocating.

## Tensions

- **Any public host in the app** trades some privacy (a file can make the opener's browser fetch a tracker URL) for
  opening real-world sessions without prompts; carried: `unknownHosts: 'ask'` with a host list is one setting away.
- **The prompt** interrupts opening; it shows once per file and lists hosts, never per read.

## Self-check

The claim: a file's reads are judged as the file's, never the opener's. Negated: a file the person made themselves
(their own intranet session) is refused its private hosts. The prompt does not cover it (a private address is refused
before the prompt); `privateNetwork: 'allow'` (an intranet host) does; carried as a tension if people hit it often.

## In the specs

| Decision | Where |
|---|---|
| Origins on every read | plugin/security › Security › Origins |
| The policy over the assets port; refusals are issues | plugin/security › Security › Policy |
| Defaults by host | plugin/security › Security › Defaults |
| What a file may cause; no code; nothing sent | plugin/security › Security › Files |
| Bounds | plugin/security › Security › Bounds |
| Safe links | plugin/commands › Commands › Links |
| Plain text from data | viewer › Text from data |
| Error codes | plugin/reporting › Errors › Security |

## Features

In [features.md](features.md): F-SEC-1 to F-SEC-5.

## Edge cases

In [edge-cases.md](edge-cases.md), Security: EC-280 to EC-289.

