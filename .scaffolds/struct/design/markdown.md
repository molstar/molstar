# Markdown in descriptions: the engine's dialect, run through commands

## Intent

MolViewSpec stories and sessions carry Markdown descriptions written for the Mol\* plugin engine: links that focus or
highlight parts of the scene on hover and click, step and play the snapshots, play narration, and inline color swatches
and palettes. Those files exist and must keep working unchanged. This draft says how the viewer reads that dialect, how
every link becomes a command (so the `link` origin and the `safe` rule of [security.md](security.md) hold), how images,
audio and inline renderers are resolved, and how extensions add to it.

The plugin's part: the link reader (an `href` to what it does), the link table (the engine's actions mapped to
commands), the resolvers (refs to scene nodes, `src` to a read through the policy), `models.audio`, the extension
entries. The viewer's: the Markdown host given to `@molstar/ui`'s `Markdown`, the inline renderers, the audio bar, the
typesetting.

## Precedents

- **The Mol\* plugin engine's Markdown extensions** (`MarkdownExtensionManager`: argument parsers by priority, ref
  resolvers, URI resolvers, extensions with `execute` per event and `reactRenderFn`; 14 built-in actions; the React
  renderer's `#key` snapshot links, web links in a new tab, `skipHtml`, GFM tables): taken, the dialect, the parsers and
  the resolvers as they are; not taken, `tryExecute` (it runs every extension against every link with the engine's
  managers, so neither an origin nor the `safe` rule can apply), React renderers, and raw image `src` loaded from
  anywhere.
- **The MolViewSpec runtime** (registers an `mvs` ref resolver, MVS refs as `mvs-ref:` tags, and an `mvs` URI resolver,
  an archive's files as data URIs; `description_format: 'markdown' | 'plaintext'`): taken whole; the plugin calls the
  resolvers it registers.
- **`@molstar/ui`'s `Markdown`** (no HTML parsed, everything DOM nodes; `MarkdownHost` with `link(href)` returning a
  handler per event `click | enter | leave`, `image(src, alt)` returning a URL, a promise or a node, and `media`; only
  `data:` and same-origin images unless the host resolves them; a link removed under the pointer still gets its
  `leave`): taken as the renderer; the viewer gives it the host.

## Decision

### One dialect: the engine's

- **Command links** are `!` followed by `key=value` pairs joined by `&`, URI-decoded (`[the site](!focus-refs=lig)`,
  `[next](!next-snapshot=1)`); the first parser that accepts the text gives the arguments (the engine's parsers, by
  priority: the default and any an engine extension registers). **`[[label]](!…)`** (MolViewSpec's button form) is the
  same link drawn as a button; the link table does not tell the two apart. An image whose `src` parses the same way is an **inline
  renderer** (`![](!color-swatch=#e66)`).
- **`#key`** applies the snapshot with that key; a `#key` to no snapshot is inert and muted, "No snapshot `key`" in its
  tooltip. **`https:` links** open in a new tab (security.md, Links).
- **Our own commands** are reached through one key of the same dialect: `!cmd=<command id>&<param>=<text>`, as in
  `[pocket](!cmd=focus.set&target=A:12-40)`; each param read from its text form by the command's param reader (the
  target reader for `Target`s, selection.md). No second syntax: the `!struct:` form of the earlier drafts is dropped.
- `description_format: 'plaintext'` (MolViewSpec) and every text a format does not mark as Markdown are plain text
  (security.md, Text from data).

### Every link runs a command

The plugin reads a link with `readLink(href)` (in `@molstar/struct-plugin`, no DOM): it parses the arguments and matches
them against the **link table**, giving one of `{ kind: 'command', events }` (each event's command id and arguments),
`{ kind: 'snapshot', key }`, `{ kind: 'web', url }`, `{ kind: 'blocked', command, reason }` or
`{ kind: 'unknown', key }`. The viewer's host runs the event's commands with
`plugin.commands.run(id, args, { origin: 'link' })`; the engine's `tryExecute` is never called. A custom UI and a test
read links the same way.

| Engine action (arguments)                                                                          | Event                                   | Command                                                                                                                             |
| -------------------------------------------------------------------------------------------------- | --------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------- |
| `apply-snapshot=<key>`, `#<key>`                                                                   | click                                   | `snapshot.apply { key }`                                                                                                            |
| `next-snapshot=<1 \| -1>`                                                                          | click                                   | `snapshot.next` or `snapshot.previous`                                                                                              |
| `play-snapshots`                                                                                   | click                                   | `snapshot.play { restart: true }`                                                                                                   |
| `stop-animation`                                                                                   | click                                   | `snapshot.stop`                                                                                                                     |
| `play-transition`                                                                                  | click                                   | `snapshot.play-transition` (a command of its own)                                                                                   |
| `center-camera`                                                                                    | click                                   | `camera.reset`                                                                                                                      |
| `focus-refs=<a,b>`                                                                                 | click                                   | `focus.set { target: { select: { combine: 'union', of: [{ node }…] } } }`                                                           |
| `highlight-refs=<a,b>`                                                                             | enter, leave                            | `highlight.set { channel: 'link', target }`, `highlight.clear { channel: 'link' }`                                                  |
| `query=<expr>&lang=<mol-script \| pymol \| vmd \| jmol>&action=<highlight,focus>&focus-radius=<Å>` | enter, leave (highlight); click (focus) | `highlight.set`/`.clear { channel: 'link', target: { select: { query, language } } }`; `focus.set { target, radius }` (default `config.markdown.focusRadius`) |
| `play-audio=<src>`, `toggle-audio[=<src>]`, `pause-audio`, `stop-audio`, `dispose-audio`           | click                                   | `audio.play { src }`, `audio.toggle { src? }`, `audio.pause`, `audio.stop`, `audio.close`                                           |
| `cmd=<id>&…`                                                                                       | click                                   | `<id>` with its params; enter and leave only for `highlight.*`                                                                      |

- **Refs** (`focus-refs`, `highlight-refs`) are resolved by the engine's ref resolvers (the default: state cell refs;
  MolViewSpec's: `mvs-ref:` tags) and mapped to scene node ids (scene-model.md). A ref that resolves to nothing leaves
  the link inert and muted, with "Nothing named `lig` in this scene" on hover (EC-362); some resolving is enough.
- **`safe`** is the command's flag (security.md): every command in the table is safe; a `cmd=` link to an unsafe command
  reads as `blocked` and renders muted as text, the reason in its tooltip (EC-284). Configuration only narrows the table
  (`config.markdown.links`).
- **The `link` highlight channel** is new (interaction.md, Highlight channels): below `hover`, above `preview`; cleared
  on leave, when the description is replaced (the next snapshot) and when the card closes.
- **Keyboard and touch**: a command link is a button-like link in the tab order; focus is `enter`, blur is `leave`,
  Enter is `click`. On touch a tap is `click` only; highlight-only links (no click command) get a tap that shows the
  highlight until the next tap elsewhere (EC-364).
- **A visual that links** (a MolViewSpec label's `snapshot_key` or `molstar_markdown_commands`, its representation's
  props): its click is the pointer input's `click-link` gesture first, which `snapshots.behavior.click-links` takes
  (plain, Interact mode) with `snapshot.follow-link`: its step, else its commands through the link table
  (each run as `link`; the click itself is the person's). Its own gesture, so the bindings' focus never also takes it
  (v5 skipped focus for such a visual); one nothing takes is a plain `click` (Select mode selects as ever).
- **The engine's own query action** highlights on enter only when `action` includes `focus` (an inverted check: with the
  default `action=highlight` nothing lights). The table follows the documented meaning; the engine is fixed in its own
  change.

### Extensions add links and renderers

- **`StructExtension.links`**: entries `{ key, events, map(args, ctx) → { id, args } }` added to the link table, so an
  extension's link runs one of its commands (with that command's `safe` flag). An engine-level Markdown extension
  (`StructExtension.engine` bringing `markdownExtensions`) with no entry in the table is `unknown`: shown as text with
  its key, never run through the engine (EC-363).
- **`StructViewerExtension.markdown`**: inline renderers `{ key, render(args, ctx) → Node }` for the image form. The
  viewer's built-ins are `color-swatch` (a 0.75 em squircle tile with a hairline edge, so white shows on white) and
  `color-palette` (`color-palette-name` from the color lists or `color-palette-colors`, `-width`, `-height`,
  `-discrete`; a bar with `--msui-radius-sm`). An engine `reactRenderFn` is not shown: its alt text is (EC-365).
- Extension keys are unique across the table and the renderers; a clash is a composition error naming both.

### Images and audio read through the policy

- **Images** (`host.image`): an inline renderer when the `src` parses as one; otherwise the engine's URI resolvers (an
  `.mvsx` archive's file as a data URI), then the asset policy with origin `file` (security.md). Unresolved and not
  allowed: `@molstar/ui`'s default, a link to the address under its alt text (EC-285). Bounded: an image's bytes
  (`config.markdown.maxImageBytes`, 8 MB) and images per description (`config.markdown.maxImages`, 32); shown at most
  the text's width and `viewerSpec.markdown.maxImageHeight` (320 px), click to see it whole.
- **Audio** is `models.audio` (`src`, `state: 'idle' | 'loading' | 'playing' | 'paused' | 'failed'`, `time`, `duration`)
  and the `audio.*` commands: one player per plugin, its `src` resolved like an image and read through the policy
  (origin `file`) within `config.markdown.maxAudioBytes`; the bytes go to the media port (`options.media`,
  plugin-context.md Ports: an `HTMLAudioElement` on a Blob URL in the DOM), the engine's audio element is not used.
  Started only by a gesture (a link click), so the browser's autoplay rule holds; headless (no media port), `audio.*`
  reports `struct.audio.unsupported`. The viewer's audio bar sits in the
  Story card's footer (play/pause, time, stop), never inside the text (EC-366).
- **Snapshot step**: changing the snapshot keeps the audio playing by default (a narration may span steps); a host
  switches on `audio.behavior.stop-on-step` (the audio feature's; off: on a step applied, the snapshots feature's
  `snapshot` event, `audio.stop`) to stop it; `audio.close` or closing the card stops it; a session never stores the player's state.

### Where Markdown is rendered

The Story card and the Snapshots editor's preview (views.md), the MolViewSpec global description in Home's loaded entry,
Help pages; extensions' text only where their format says Markdown (extensions.md). Each uses
`createMarkdownHost(plugin, { origin, snapshot?, inert? })` from `@molstar/struct-viewer`, which a custom UI reuses. The
editor's preview is `inert`: links render as links but run nothing (no click, no hover highlight), so a description
being written runs nothing. A renamed snapshot key renames the `#key` links to it in every description, in the same
edit (`snapshot.set-key`).

### Typesetting

[visual-language.md](visual-language.md), B8 (Markdown text). `@molstar/ui`'s `Markdown` gains the link states (inert,
blocked as text with its reason), focus and tap as events and the image height bound, in the snapshots slice.

### Tests

- `readLink` over every engine action and `#key`, `https:`, `cmd=` safe and unsafe, unknown keys, malformed escapes.
- A MolViewSpec story fixture with `focus-refs`, `highlight-refs`, `query`, `color-palette`, an archive image and audio:
  hover and click run the table's commands with origin `link`; the `link` channel clears on leave and on step.
- The policy: a remote image and audio from an unlisted host are refused with an issue; an archive's are read.
- A DOM test of the host with `@molstar/ui`'s `Markdown`: keyboard focus and blur run enter and leave.

## Defaults

What a description draws is the default UI's, in [views.md](views.md), Snapshots and the Story card: the description
rendered with its command links (hover highlights, inline swatches and palettes), the editor's preview showing links but
never running them, a `#key` to no snapshot inert and muted, a blocked link muted with its reason in the tooltip, the
audio bar in the Story card's footer. A link that runs nothing here stays text. **Stories**: `Viewer/Snapshots` (story
with links, unsafe and unknown links; the mock retired). **Precedent**: a story editor's linked description, read as written.

## Configuration

| Item | Default | Why | Alternatives |
|---|---|---|---|
| `config.markdown.links` | the table above | the stories in the wild use these | narrower only (never wider: `safe` holds) |
| `config.markdown.maxImages` | 32 | a description is a paragraph, not a gallery | any |
| `config.markdown.maxImageBytes` | 8 MB | one bound for an image read from a file | any |
| `config.markdown.focusRadius` | 3 Å | a query link's focus when the link gives none (the engine's) | any |
| `config.markdown.maxAudioBytes` (the core config's `markdown` area) | 32 MB | the bytes are read whole before the port plays them; a narration is minutes | any |
| `options.media` | none (headless: `audio.*` unsupported); `domPorts()`' `HTMLAudioElement` player | the plugin imports no DOM | a host's player |
| `audio.behavior.stop-on-step` | off (playing across a snapshot step) | a narration may span steps | on (a step stops it) |
| `viewerSpec.markdown.maxImageHeight` | 320 px | the text stays readable in a 340 px card | any |

## Rejected alternatives

- **Calling the engine's `tryExecute`**: the stories work with no table, but every link bypasses commands, the origin,
  the `safe` rule, undo's view of effects, the log and the headless API.
- **A new syntax (`!struct:`) beside the engine's**: two dialects for one feature; files written for the engine would
  need translating or would lose their links.
- **Running engine Markdown extensions without a table row when the composition marks them trusted**: the `safe` rule
  would hang on a flag; an extension adds a row instead (`StructExtension.links`).
- **`snapshot.play { transition: true }`** instead of `snapshot.play-transition`: one command would mean two acts.
- **Audio in the viewer only**: a story's narration would leave the headless contract, and a custom UI could not show
  it.
- **The engine's audio element**: an `HTMLAudioElement` made in the engine (DOM in the headless layer) and a URL read
  without the policy.

## Consequences

- The engine's dialect becomes part of the plugin's contract; a new engine action needs a table row before it works
  here.
- `snapshot.play-transition`, `audio.*`, `models.audio` and the `link` channel are new surface.
- Extensions that used `reactRenderFn` need a DOM renderer.

## Tensions

- **Engine extensions without a table row are text here**; the trade is the `safe` rule: an extension adds its row.
- **Highlight on hover from text** competes with the person's own hover; the `link` channel sits below `hover`.

## In the specs

| Decision                                | Where                     |
| --------------------------------------- | ------------------------- |
| The dialect, `readLink`, the link table | plugin/session › Markdown         |
| Links run commands with origin `link`   | plugin/commands › Commands › Links |
| Audio                                   | plugin/commands › Models › Audio   |
| The host, renderers, typesetting        | viewer/selection › Markdown         |

## Features

In [features.md](features.md): F-SNAP-4, F-SNAP-6, F-SNAP-7 to F-SNAP-9, F-SEC-4, F-SEC-5.

## Edge cases

In [edge-cases.md](edge-cases.md): EC-284, EC-285, EC-362 to EC-367.

