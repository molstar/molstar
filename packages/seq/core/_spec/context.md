# @molstar/seq-core: stories, search matchers, context

Part of the specification indexed in [README.md](README.md).

## Stories

`@molstar/seq-core/story`: a story's states, a transition planned from the diff of two states, sampled at any time.
DOM-free; Seq* runs no clock (the viewer's animation port is the application's).

- **A step's state** (`stateOf(spec, id, { cache, apply, config })`): a full state is its own tree; a patch applies over
  the spec given (the viewer passes its root with the preview), or over the state of the step it starts `from`. Cached
  by the spec's revision and the step (`createStoryCache`, core's `LRUCache`). Why over the spec by default: any step is
  reached directly and editing one step never changes another. A start missing or in a cycle is `seq.story.step.from` on
  the step and on each step after it, which applies over what it can reach. **A patch that no longer applies whole**
  applies op by op: the state is the ops that do, `applies` false, `skipped` the rest (`seq.story.step.stale`). `chain`
  counts the deltas to the step's keyframe; past `story.maxChain` it is `seq.story.step.chain` on the step. The walk
  back goes at most `maxChain` steps from the step asked (a step further back is read over the spec, `applies` false)
  and what such a walk computed is not cached. Why: a chain of any length is bounded work, and a step read alone is
  never given a state a capped walk made. `stepPatchOf(node)` reads a step's stored patch once a node.
- **The encoder** (`storeSteps(spec, steps, { store, maxChain })`, `withSteps`): `patch` a patch over the spec each,
  `full` full states, `smaller` the smallest of a patch over the spec, a full state and a delta from the step before
  while the chain is under `maxChain` (8): so reaching a step costs at most that many applies. `keep: full` stays a full
  state, `keep: spec` a patch over the spec. Sizes compare the stored forms' JSON. States compare without the story's
  own container (`stripStory`).
- **A plan** (`plan(from, to, options)`): plain data; a channel per change, each with its window (`t0`, `t1`,
  fractions), its easing and its slots in a frame. From each section's viewport both states name (`view`, field by
  field: `start` and `end`, `top`, `scale`, each band's `bandTop` and `rowScale`, a grid's `y`); from the diff of the
  roots in its order: a number set over a number (`number`; a section's `rotation` the short way round, its `labels`
  held `none` while it turns: placed once, at its end), a color over a color (`color`, in `story.color.space`: a hex
  literal, or a token through `resolveColor`, the viewer's token table, the end the token itself), an insert (`enter`)
  and a remove (`leave`): a node with a `height` grows from 0 or shrinks to it, one without comes at the window's start
  and goes at its end (what names it, a track naming entering data, never dangles); a move within its parent (`order`,
  at the cut); anything else (`cut`, at `story.cut.at`), the view shown too. Why a token without a resolver or a missing
  value is a cut: interpolation needs both values, never invented. The plan's `reducedMotion` (a viewer passes its
  `view.motion`'s answer) makes every window `[1, 1]`, each channel a cut at the end, and the plan's `duration` 0.
  `pending(section)` marks a view channel that waits on data: it holds its start and the frame counts it (`waiting`). A
  view's window **pans** (width geometric, centre linear: the content under the eye moves evenly) when the windows
  overlap or touch, else goes **out, across and in** (at the middle the window centred between the two and holding
  both); `cyclic` totals move the end's centre by a turn for the shortest arc. Sizes (`scale`, `rowScale`) move
  geometrically.
- **Sampling** (`sample(plan, t, out?)`): every channel at `t` eased, into `out` or the plan's own frame (kept by plan):
  deterministic and allocation-free warm. `sample(plan, 0)` is the start and `sample(plan, 1)` the end exactly (an angle
  ends its short way round, the same angle). Numbers, each color component, a pan's centre and width are monotone. The
  easings are this loop's own (inlined: a double returned from a call is boxed), one copy. Phases by channel
  (`ChannelPhase`: before, moving, done).
- **A frame's picture** (`frameRoot`, `frameView`): the start's root with each channel's value set (a cut once switched,
  an entering node at its grown height), a section's viewport its channel's fields over the start's (a field only the
  start holds kept to the end); the end's root itself once every channel is done, the start's before any began. Why the
  end's own root: `sample(plan, 1)` shows the `to` state exactly, and a frame never makes a revision.

## Search matchers

`@molstar/seq-core/search`: matchers over a system's stored letters, bounded, giving hits; the viewer's search model
runs them (its _spec, Search). The library ships exact, IUPAC and regex matchers and a registry entry; approximate
search, a server's BLAST and translated search are an application's matchers. The matchers are a lazy chunk: the
registry's built-in entries load it on first use.

### Kernels

- **A kernel** (`SearchKernel`) is the hot loop: synchronous, over a byte array, no alphabet knowledge (a code is a
  byte); `find(seq, n, from, to, edges, budget, visit)` calls `visit(start, end)` for every hit lying in `[0, n)` that
  starts in `[from, to)`, nothing allocated a hit. The visitor is the one callback of the surface, on purpose: a hit a
  call with no object made. Its letters are charged before it runs (`words` a letter); what it does past them (a regex's
  forward passes, Horspool's comparisons) it adds to the budget, returning false when the budget ran out. Not reentrant.
  **A step is charged the work it does**: a regex step `chunks × w` words (a table lookup a byte of the state) plus its
  mask, test and `RegexStepOverhead`; Horspool a shift a letter and each check's comparisons (O(n·m) at worst, `C` and
  999 `A` over poly-A). Why: the budget bounds time only if no pattern does more than it is charged.
- `exactKernel` is Horspool (sublinear); `classKernel(masks, m)` shift-and over a table of 256 masks, a word every 32
  positions (`classMasks` builds the table from a test). Why bytes: an application's matcher (a PROSITE reader, a
  mismatch kernel) writes a kernel and nothing else.

### Matchers

- **The port** (`SearchMatcher`, what a `search-matcher` entry holds): `name`, `title`, `alphabets`;
  `compile(pattern, options, bounds)` synchronous, bounded, reading no letters, the compiled pattern or its issues
  (`compileFailed`); `run(compiled, targets, ctx)` an `Observable` of batches (`SearchBatch`: the hits since the last
  one, `counted` past the held bound, `scanned` letters, `issues`). Unsubscribing, or the context's signal, cancels; a
  cancelled run ends with no error. A target (`SearchTarget`) is a system's address, alphabet, length, cyclic flag,
  `within` ranges and a `LetterReader` (`read(start, end, signal)`, by region). A server's matcher ignores `letters`:
  the network is the matcher's, never the library's. Why an observable: many values over time is a stream, and the hits
  so far are stepped through while a long run goes on.
- **`kernelMatcher(spec)`** makes a matcher of kernels (`kernelOf(compiled, target)`, a kernel or an issue that skips
  the target): each target's letters read in chunks of `chunkLetters` through its reader, overlapping by the longest hit
  less one (read on past gaps until the overlap holds that many letters), folded (upper case, U as T on nucleotides; `-`
  and `.` left out, a hit mapped back to the columns it spans), the kernel run on each strand, one batch a chunk,
  sorted. **Batches are a prefix of the final order**: targets in order, chunks in order, a hit in the chunk it starts
  in; the hits so far never reorder. The run yields after each batch (`ctx.yield`, the viewer's turn of the event loop)
  and reads its signal before each chunk. A lazy entry (`LazySearchMatcher`, `load()`) is a matcher whose code is a
  chunk: `loadMatcher(entry)`.

### Built-in matchers

- `exact` (each letter itself), `degenerate` (the default: IUPAC) and `regex`, unnamespaced. All three are
  case-insensitive (a genome's lowercase is soft-masking, never meaning), read a system's **stored** letters (the
  parent's letter of a modified residue, never a theme's), and take U as T on nucleotides.
- **Degenerate is subset matching**: a pattern letter is its IUPAC set (nucleotides `R Y K M S W B D H V N` from
  `resolve/codon.ts`'s `Iupac`; proteins `X` any residue, `B` D or N, `Z` E or Q, `J` I or L), and a sequence letter
  matches when its own set lies inside it: a sequence `N` matches only `N`, `R` matches `R`, `D`, `N`, never `A`. Why: a
  site reported over a run of `N` is not a site; overlap matching floods a draft genome's gaps.
- **Gaps are not letters**: an alignment row is searched over its residues, a hit's extent from its first residue's
  column to its last's.
- **The alphabet check**: a target whose alphabet cannot hold the pattern's letters (an `E` in a DNA pattern, a `U` in a
  protein pattern under `degenerate`) is skipped, `seq.search.alphabet` (a warning naming it), the others searched. The
  system's declared or detected alphabet decides, never a guess from the pattern (EC-37).

### Regular expressions

- **The language** (`parseRegex`, a subset of POSIX ERE): letters, `.`, classes `[…]` and `[^…]`, groups `(…)` and
  `(?:…)` (nothing captured), alternation, `?`, `*`, `+`, counted `{m}`, `{m,}`, `{m,n}`, `^` and `$` at the pattern's
  ends (a system's ends; a cyclic system has none: `seq.search.pattern.anchor`, its target skipped), `\` before a
  character to take it literally.
- **Refused with a reason** (`seq.search.pattern.unsupported`, its offset, the hint "a search runs in linear time: no
  backreferences or lookaround"): backreferences, lookaround, named groups, lazy and possessive repeats, `\b`, `\d`,
  `\w` and any `\` before a letter or digit, flags, an anchor inside. A pattern that does not read is
  `seq.search.pattern.syntax`; one that matches only the empty string `seq.search.pattern.empty`.
- **A Glushkov automaton** (`glushkov`: one state a letter position, no ε-moves, counted repeats copied out), simulated
  bit-parallel with a table a byte of the state (`regexTables`). Every bound (characters, positions, nesting) is checked
  before a table is allocated. Why: the cost is the letters times the words whatever the pattern (`(A|AA)*B` over a
  million `A`s costs what `AB` does); a `RegExp` backtracks, and a spec's or a link's pattern is untrusted.
- **A hit a start, the longest** (`regexKernel`): a backward pass of the reversed automaton marks where a match starts,
  then a bounded forward pass from each start finds its longest end, at most `maxHitLength` long, counted against the
  budget (a pattern long at every start ends at the budget, said, never a hang). An empty match is no hit.

### Hits

- **Columnar** (`SearchHits`, `HitList`): `target`, `start`, `end` as `Int32Array`s grown by doubling, `strand` an
  `Int8Array`; no object a hit. `strand` is `1`, `-1`, or `0` (a protein, or a site the same on both strands).
- **Both strands on nucleotides** (`strands: 'both'`, the default; `forward`): the minus strand is the pattern run over
  the reverse complement of the letters (`complementCode`), its hits mapped back to forward positions; a site equal on
  both strands (`GAATTC`) is one hit, strand `0`. Proteins have one strand. Why the letters' complement: one kernel, one
  compiled pattern, any matcher. A minus hit is the longest match leftward from its end, so the minus buffer keeps the
  previous chunk's last overlap of letters before the chunk's start (kept, not read again), and a minus hit is the
  chunk's when it starts in it: no match cut at a chunk's start (the oracle at chunks of 5, 7 and 11 letters).
- **A circle**: a hit may run across the origin, at most one lap (a pattern longer than the circle has none), held
  unrolled (`end` past the length): one hit, its Location two ranges (EC-9, EC-10).
- **Pieces are layout, not data**: a reversed section, a rotated plasmid or collapsed introns change nothing a search
  reads or finds; the minus strand is the `strands` option's, never a section's direction (EC-31, EC-233). Each sequence
  is its own target: no hit spans two systems or two blocks.
- **Overlaps are all kept** (`AA` in `AAA` is two hits). **The order**: targets in order, then start, end, strand (`1`,
  `0`, `-1`).

### Bounds

Every bound is checked before the work it sizes (`SearchBounds`, `DefaultSearchBounds`, `searchBounds(over)`; the
viewer's `search.*` items set them), each with its code (`SearchIssues`):

| Bound                                                 | Default      | Past it                                                                               |
| ----------------------------------------------------- | ------------ | ------------------------------------------------------------------------------------- |
| `maxPattern`: an exact or IUPAC pattern's letters     | 1,000        | `seq.search.pattern.size` (error)                                                     |
| `maxRegexChars`, `maxRegexPositions`, `maxRegexDepth` | 256, 128, 64 | `seq.search.pattern.size` (error)                                                     |
| `maxHitLength`: a regex hit                           | 1,000        | the longest match from a start stops there                                            |
| `maxLetters`: letters a run reads                     | 2^25         | the target that would pass it is skipped, `seq.search.letters.limit` (hint: `within`) |
| `maxSteps`: word steps a run takes                    | 2^28         | the run ends, incomplete, `seq.search.steps.limit`                                    |
| `maxHits`: hits held                                  | 10,000       | counting goes on (`counted`), holding stops, `seq.search.hits.limit`                  |
| `chunkLetters`: letters a batch reads                 | 2^20         | (the chunk's size)                                                                    |

- **Counted past the cap, never silently cut**: the count is exact within the step budget, the held hits are the first
  in order, and both are said; `IncompleteSearchCodes` are the codes that leave a result incomplete. A failed read skips
  its target (`seq.search.letters.failed`).
- **A compile is bounded too**: a repeat of what holds no letter folds to the empty match (no copies), and the
  automaton's nodes once repeats are copied out stay within 16 a position (`seq.search.pattern.size`): no pattern of 256
  characters builds 10^12 nodes.
- **No clock in the core**: the budget is steps, not time; the viewer yields between batches.

### Performance

- The kernels allocate nothing a hit: over 100 kb of seeded letters, `degenerate` GANTC, `exact` GAATTC and `regex`
  `GG.{2,8}CC` at 0 bytes a step warm (the allocation tier, `search/_test/search.quick.ts`). A catastrophic pattern
  costs what a plain one does in counted steps (the quick lane). The step budget's calibration (the same tier): the
  worst patterns (`.{1,126}.*`, `(.|A)*`, `[ACGT]*A`, `C` and 999 `A`) over 2^20 `A`s end at the default `maxSteps` in
  0.3 to 0.6 s on a laptop with the whole tier running (a step's `RegexStepOverhead` 12: at 4 a loaded run took 4 s),
  under 1.5 s asserted: 2^28 steps are about a second of work at worst. The timing bounds (1 Mb in tens of milliseconds,
  a 10,000-row alignment) are TODO, to measure on the CI runner.

## Context

`@molstar/seq-core/context`: the headless composition. One place lists what a render needs; the viewer composes the same
pieces. Nothing registers on import and there is no global registry.

- `composeSeqContext({ registry?, config?, ports? })`: the registry's runtimes, layer types and layouts as listed, the
  configuration and the ports, and through them `check`, `resolve`, `view` (the resolve passes) and `renderSvg`
  (`exportSvg` with the registry's types and layouts, no navigators). `createSeqContext(spec)`, the default: the core's
  layer types and layouts (`BuiltInRenderRegistry`) listed before the spec's own entries, and the navigators in its
  exports (`NavigatorSvgExport`). `retire()` disposes what the context made or was told to dispose. Why two: what a
  composition does not list is not in its bundle (a viewer composes the base), and the headless default draws
  everything.
- **Data adapters, one a format**: a format two registered runtimes read is an error listing every conflict
  (`runtimesOf`), so which one reads a source never depends on the order they are listed in;
  `withAdapter(registry, adapter)` puts a host's adapter in place of the defaults for its formats (a runtime left with
  other formats keeps them under its name, one narrowing however often it is listed; generic over the entries a host's
  registry holds, so a viewer's registry with its own kinds passes through). Format runtimes are keyed by their formats
  and their identity, not by name: a narrowed runtime and an adapter may share one. The resolver and the overlay bind a
  source to the one runtime of its format (`runtimeFor`); a list given them with two for a format binds none
  (`seq.resolve.source.runtime`). Why: extensibility's "never resolved by order".
- **Registry entries** are data: `{ kind: 'format-runtime', runtime }`, `{ kind: 'layer-type', type }`,
  `{ kind: 'layout', layout }`, `{ kind: 'track-sizing', sizing }` (a `<id>:<name>` sizing a section's `heights` names:
  Render, Track heights), `{ kind: 'navigator-picture', picture }` (a navigator's picture, `SeqContext.pictures`:
  Render, Navigators, Pictures) and `{ kind: 'search-matcher', matcher }` (a search matcher, `SeqContext.matchers`:
  Search, Matchers; the built-ins unnamespaced, `BuiltInSearchRegistry`, lazy entries whose code loads on first use and
  which `createSeqContext` and the default viewer list; an application's `<id>:<name>`, so none shadows a built-in),
  each keyed by its provider's `name` (a format runtime by its formats, above); and the query language's
  `{ kind: 'query-form', … }` and `{ kind: 'query-property', … }` (Queries, Extensions), composed into
  `SeqContext.query` (`queryExtensionsOf`), what a host passes `evaluateQuery` as `extensions` (the viewer's address
  model does not yet: a followup). The same object again is no change; another under one name is an error listing every
  conflict (nothing registered), so a host's own type of a built-in's name goes in `composeSeqContext`. The canvas and
  the SVG export draw the same registry's layer types: a layer of a type not listed is said (`seq.render.layer.type`)
  and not drawn, a section of a layout not listed is said (`seq.render.layout`) and laid out as tracks. Run-time, atomic
  and undoable registration is the viewer's (`SeqViewer.extend`).
- **Extensions** (`SeqExtension`, `@molstar/seq-core/context`; `SeqContextSpec.extensions`): a descriptor (`id`, its
  namespace; `version`; `requires`, the language versions it targets, 0.x: the minor is the major; `registry`; `params`
  by the type that reads them; `config`; `check`; `defined`), made by `defineExtension` (`@molstar/seq-core/extension`),
  which refuses an entry or setting outside its namespace or the id `seq` (`seq.context.extension.namespace`, every
  offender in one error) and a `requires` that does not cover the language (`seq.context.extension.version`), and writes
  `defined.compose` (its layer kinds and version reading, its schemes) and `check` (from `params`). Why there: a
  composition with no extension bundles none of it. A composition takes defined descriptors only, a descriptor given
  twice once, another under one id refused; then its entries' conflicts across them all, one error, nothing registered.
  An extension may ship layer types (with a `shape`, one of the six: Render, Layer types), layouts, sizings, navigator
  pictures (their plain params checked on a navigator naming them, as a layer type's on its layer), schemes
  (`{ kind: 'scheme', scheme }` in its registry: `SeqContext.schemes`, the built-ins and these), format runtimes and
  query entries; no node kinds or data shapes. Its `check`'s issues are `repr.schema.*`, the message naming it; the
  context's `check` adds them. The context's tables are read as they stand (`_extend`, internal, swaps them whole and
  moves `version`): run-time registration is the viewer's (`SeqViewer.extend`). **The contract an extension imports is
  one entry**, `@molstar/seq-core/extension` (the descriptor, `defineExtension`, `LayerType` and what it is given,
  `SectionLayoutType`, `Placement` and the warps, `NavigatorPicture` and what it is given, the window's `floorExtent`,
  `navigatorPart`, `drawNavigatorWindow`, `NavWindowFlags` and `NavigatorWindow`, `FormatRuntime`, `SchemeEntry`,
  `Legend` and `channelLegends` (a layer's legend from its compiled channels), the resolved layer and section; the pairs
  reader's family, `PairsReader`, `PairsRead`, `PairsSource`, `PairsReadOptions`, the bins' types, `pairsLevels`,
  `coarsenBins`; `placesOf`, `BlockPlace` and `PlacePoint`; `jsonText`, a value as text with its long ids' digits;
  `formatValue`, a number as a legend and a card write it (a whole one whole); the builder's types an extension's helper
  writes with); the rest may change in a 0.x minor. Why a descriptor: the namespace check, the version check and the
  undo need the extension as one thing. **Settings** (`settingOf`, the entry's): the composition's `config` pairs under
  a composed extension's namespace (`rondo.stemPx` of `rondo`; its descriptor listing them in `config` or not) are kept
  as `RenderConfig.settings`, by key, so its layer types read them from the render config they are given
  (`settingOf(ctx.config, item)`); an extension registered late (`_extend`) reads them too (the render config composed
  again with the extensions as they stand, a gone one's dropped). Why the render config: it reaches every layout,
  section, picture and export already, and a layer type reads nothing of its context.
- **The tracks layout is the one fixed fallback**: a section whose layout is not listed (or every section, with no
  layouts given) is laid out as tracks, and the viewer's navigation reads tracks likewise; tracks needs no entry. Why:
  the tracks layout is the frame's own (the label column, the rails, the bands), a section must be placed somehow, and
  the issue says it was not the one asked for.
- **No built-in table a renderer falls back to**: `Renderer` and `NavigatorRenderer` take `types` and `layouts`
  (`NavigatorRenderer` its `pictures` too: one it lacks is the axis, the fixed fallback); `layoutView` and `exportSvg`
  given none draw none. `BuiltInLayerTypes`, `BuiltInLayouts` (`@molstar/seq-core/render/built-ins`; the pictures'
  `BuiltInNavigatorPictures` in `render/navigator-picture`), and `BuiltInRender` to spread into a renderer's options)
  are the default compositions' lists, imported by them alone: `createSeqContext`, `renderSvg` and the viewer's default
  spec.
- **Configuration** is `[item, value]` pairs (`SeqConfigItem`, `configItem(key)`); the core's items are `SeqCoreConfig`
  (`theme`, `render`, `resolve`). Items of other keys are another package's (the viewer's `group.item` keys).
- **Ports** are factories with ownership, each called once; unset, the default: no reads (`NoAssets`) and the bundled
  text metrics. A result's `disposeWithViewer` is true unless `false`: a host that passes its own keeps it.
  - **assets**: either the application's `AssetManager` behind `policyAssets` (`ManagedAssetsPort`, with a policy), or a
    reader of its own (`ReaderAssetsPort`: a test adapter that refuses the network, the Node fixtures' adapter). Why
    two: a suite per port needs a second adapter, and an `AssetManager` is not what a test or a CLI has.
  - **text metrics**: `measure(font, text)`; the context wraps it in the per-font cache (`createTextMetrics`); optional
    `capHeight(font)` (CSS px), read once for `letters.capRatio`.
  - **structure**: none in this version (`runtime` unset).
  - **track sizing** (`TrackSizingPort.heights(section, tracks, named)`): the host's last word on each section's tracks'
    heights (Render, Track heights); the context's `trackSizing`, which its renderer and `renderSvg` read. Why a port:
    an application fitting the viewer into its own panel decides heights from what only it knows.
- **The asset policy** is core's (`@molstar/core/util/assets-policy`: `AssetPolicy`, `BrowserAssetPolicy`,
  `HeadlessAssetPolicy`, `headlessAssetPolicy`, `checkLocation`, `AssetRefused`, `policyAssets`, `AssetReader`; core's
  `util/_spec/assets.md` §11). Seq\* imports it and has none of its own. A refusal (`AssetRefused`) a source's opening
  turns into an issue on the source (`seq.source.unreadable`). Why: a spec's `uri` is untrusted input, and one policy
  serves every module that reads a location.
- **Bounds**: `SeqCoreConfig.bounds` (`Partial<SpecBounds>` over `DefaultSpecBounds`, Language, Bounds) is the context's
  `bounds`, which its `check` and its `renderSvg` hold (`RenderSvgOptions.bounds`).
- A port factory that throws leaves nothing made: the ports already made are disposed, last first. There is no structure
  port: syncing with a structure viewer is a library over the viewer's events and commands (Structures).
