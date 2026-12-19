# Mol\* v6: changes from 5.x

Everything that changed from Mol\* 5.x to v6, by area: the v6 changelog draft and every branch entry folded in up to
6.0.0-dev.1. `[Breaking]` marks a break of a public API; its migration note is in [migration.md](migration.md). `[5.x]`
marks a fix that was also released in 5.x. Struct\*, Seq\* and `@molstar/ui` were never released before v6: they are
summarized under [New packages](#new-packages), not listed change by change.

## Workspace and tooling

### Packages, builds and docs

- [Breaking] Mol\* is published as versioned ESM workspace packages (`@molstar/core`, `@molstar/model`,
  `@molstar/engine`, ...) instead of `molstar/lib/...`; there is no CommonJS build (#1951)
- TypeScript 7 builds, Biome lint and formatting (#1958)
- Node 22.13 or later
- The documentation is an Astro Starlight site (`apps/docs`) that keeps the v5 docs (`/docs/v5/`) next to the v6 docs
  (`/docs/v6/`); `/docs/` redirects to the default version and the old page URLs redirect to v5
- `pnpm deploy:local` and `pnpm deploy:remote` are back: they build the workspace and prepare (and, remotely, push) the
  GitHub Pages folder, which now also carries the UI Storybook (`ui-storybook/`); `--<app>-prefix <folder>` moves an app
- App builds: a module worker (`molstar.workers` entry `{ "entry", "type": "module" }`, an ES module app's), an entry of
  the app's split build at its own name, its lazy imports chunks only it fetches; `molstar.copy`, a dependency's file (a
  library's `.wasm`) copied beside the app's entries at a stable name.
- App builds: a production build lists the third-party packages it bundles or copies, with their licence texts, in
  `THIRD-PARTY-LICENSES.txt` beside its entries.
- `pnpm check:workspace` runs after a type build alone (`npx tsc -b`): its checks read an image or style import as its
  URL, the file copied or not.
- App builds: `molstar.workers`, a worker's script built beside the app from the app's own options.
- Build: an ESM app's entry budget (`molstar.budgets`) counts what loads at start (the entry and every chunk it imports
  statically), not the 7 KB entry stub, so a static import of a lazy part fails the build

### Tests

- Test lanes (`AGENTS.md`, Tests): every test is quick (untagged), medium (`{ tags: ['medium'] }`) or heavy
  (`{ tags: ['heavy'] }`). `pnpm test:unit` and `pnpm test` run the quick lane, `pnpm test:medium` and `pnpm test:heavy`
  the others (`vitest run --mode <lane>`; `--mode pr` quick and medium, `--mode all` every lane);
  `pnpm test:native [-- <lane>]` runs a lane with the native GL backend (default `pr`). The native GL suite, the largest
  fixtures and the rest of each sweep are medium, with a quick representative each.
- CI: the quick lane in 4 shards on Node 24 (`Quick tests (n/4)`) beside one medium job (`Medium tests (native GL)`), in
  place of the single `Native tests` job; the heavy lane in its own workflow (`tests-heavy.yml`: nightly, by hand, and
  on a PR labelled `heavy tests`).
- Mol\*'s tests share their worker's module registry (a third less CPU). `vitest.setup.ts` restores spies, globals, env
  and timers after each file; files that mock modules, or need a registry of their own, run isolated. `pnpm lint` fails
  on an `export *` inside an import cycle (`scripts/workspace/export-star-cycles.mjs`): under Vite's module runner its
  names depend on import order. The 21 such re-exports (`model/structure`, `core/state`, the polymer iterators) now name
  their exports. `to_mmCIF` from `@molstar/model/model/structure` was undefined after `formats/structure/mmcif` had been
  imported first.
- `mesh-builder.test.ts` compares any NaN as one bit pattern (Node 24 on x64 writes another).
- The test harness's allocation tier's positive control scales to cases that allocate kilobytes a step, so their leak
  check is no longer below the measurement's noise.
- `@molstar/test-harness/genome/bgzf-writer`: a test-only BGZF and tabix writer.
- Pipeline bench: coarse-only entries run through; a stage that throws fails the run (exit 1, no numbers in its row)

## Core

### Downloads, assets and archives

- `ajaxGet` (and so `PluginContext.fetch` and URL assets) downloads by `fetch` instead of `XMLHttpRequest`, one path for
  browsers and Node.js; `file://` URLs in Node.js are still read through `setFSModule`. Progress comes from the response
  stream against `Content-Length` (bytes only when the length is unknown or the body is compressed); an abort, seen
  between chunks as with XHR, cancels the request
- `AjaxGetParams.signal`: an `AbortSignal` that cancels the download also while it waits for the server or on a stalled
  body; the task then rejects as aborted
- Every download is read as bytes and decoded in JS, as opened files are: a `string` download past the 512 MB string
  limit comes back as a `ChunkedBigString` instead of failing. Text is always UTF-8 (XHR followed a `charset` in
  `Content-Type`); JSON and XML parse from it
- In a browser a network failure rejects with an `Error` carrying the same message, not a bare string (Node.js keeps its
  own error); a `json` body that does not parse gives `null`, now in Node.js too; a `zip` download is unzipped in the
  browser too, as its type says (it gave the raw bytes); malformed XML gives the parser's error document (XHR gave
  `null`)
- A `file:` URL in a browser (a page opened from disk, an Electron host) no longer loads: browsers' `fetch` has no
  `file:` scheme, where XHR read it when the browser allowed file access
- `AssetManager.resolve` reads URL assets through a URL-keyed, ref-counted byte cache: a URL (and its headers) is
  downloaded once whoever asks first, concurrent requests share the download, the bytes are held while any resolved
  asset is held and dropped with the last `dispose`, and a failed download is not cached. Requests with a body and
  `store: false` bypass it
- [Breaking] `AssetManager` (`@molstar/core/util/assets`) is an interface; the implementation is `DefaultAssetManager`
  (`new AssetManager()` becomes `new DefaultAssetManager()`)
- `PluginSpec.assetManager`: a factory for the plugin's `managers.asset`, called once per `PluginContext`; it returns
  `{ manager, disposeWithPlugin? }`, so one manager can be shared by several plugins (`disposeWithPlugin: false`).
  Without it a plugin uses a new `DefaultAssetManager` and disposes it, as before
- `@molstar/core`: `AssetManager.ResolveOptions` and `fetchData` take `credentials`, `redirect` and `maxBytes` (enforced
  while the body streams, failing with the new `SizeLimitExceeded`, also exported from `@molstar/core/util/assets`), and
  `AssetManager.resolve` takes a `signal`. `DefaultAssetManager` honors them; with none given it behaves as before. It
  refuses a held asset to a read with other credentials or a smaller `maxBytes`; `fetchData` honors `maxBytes` and the
  signal for `file://` in Node.js and refuses a `maxBytes` that is not a number of bytes. New
  `@molstar/core/util/assets-conformance` exports `checkAssetManager`, a conformance suite any `AssetManager` passes.
- `openRanges`, `AssetRangeReader`, `AssetRangeError` and an optional `AssetManager.openRange`: byte ranges of a URL or
  a file in 64 KiB pages through a shared, ref-counted cache, failing when the asset changes between pages; a server
  that ignores ranges is read once, under `maxBytes`.
- `@molstar/core` gains `util/assets-policy` (`AssetPolicy`, `BrowserAssetPolicy`, `headlessAssetPolicy`,
  `checkLocation`, `AssetRefused`, `policyAssets`, `AssetReader`) and `data/archive` (`ArchiveLimits`,
  `DefaultArchiveLimits`, `checkArchiveName`, `readArchiveListing`): the location policy and the zip bounds for any
  module that reads assets or archives.
- `@molstar/core`: `checkLocation` returns whether a location was relative, decided on what the parser reads;
  `normalHost`, `isSizeLimit`, `isRefusedRedirect` and `bounded` are exported for policies built on core's.
- `@molstar/core/util/data-source` (re-exported from `util/assets`): a download answered with a failing status, whole or
  by range, rejects with `HttpStatusError`: its `status`, `code` `'http-status'` and `source` URL; the message is
  unchanged (`Download failed with status code 404`).
- `@molstar/core/util/zip`: `ungzip` bounds its output on every path by what the stream's size can hold (deflate's
  ~1032×) and an optional `GzipLimits.maxBytes`: a declared size past the bound is never allocated, and an output the JS
  inflater grows (a size that lies, plain members) stops at it. Before, a stream whose size the platform's decoder
  refused was inflated without a bound.
- [5.x] Fix reading a `file://` URL in Node.js (`setFSModule`, also its range reads): its path is now decoded (a space
  written `%20` was read as is) and a Windows drive's leading slash dropped (`file:///C:/data/a.cif` was read as
  `/C:/data/a.cif`); a query or fragment is no longer read as part of the path.
- `deflate` (`@molstar/core/util/zip/zip`) takes `native: false`: core's own deflate instead of the platform's
  `CompressionStream`, whose bytes are the same on every runtime (the platform's change with its zlib, e.g. between Node
  versions); the default is unchanged (#2080)

### MessagePack, UTF-8, zip and delimited records

- MessagePack (`@molstar/io/common/msgpack/encode`, `decode`): extension types. `encodeMsgPack(value, ext?)` takes a
  `MsgPackExtEncoder`, `decodeMsgPack(buffer, ext?)` a `MsgPackExtDecoder`; without a decoder an extension value reads
  as `{ type, data }`, and `skipMsgPackValue` skips them
- MessagePack encoding follows JSON's rules: a number that is not finite is written as nil (it threw), an integer
  outside the int32 and uint32 ranges as a float 64 (it threw), and the keys of an object whose value is `undefined` are
  left out (they were written as nil). BinaryCIF files no longer carry a nil `mask` key
- MessagePack decoding of untrusted input: a cut buffer throws (it read as data), a length header that claims more items
  than the bytes left throws, arrays grow as items are read rather than at the claimed length, and a `__proto__` key is
  an own key, as `JSON.parse` makes it. On a 340 KB `.bcif` the checks cost about 3% of a decode
- Fix UTF-8 encoding of characters outside the Basic Multilingual Plane (`utf8Write`, `utf8ByteCount` in
  `@molstar/core/util/utf8`): a surrogate pair was written as two 3-byte sequences instead of one 4-byte sequence; ASCII
  and BMP output is unchanged
- Zip hardening (`@molstar/core/util/zip/zip`, a security fix): `unzip` looks for the end record only in the last 64 KB
  (a truncated archive looped for ever), reads the central directory first and takes sizes, name and CRC-32 from it
  (archives written with a data descriptor, as macOS Finder writes them, have zeros in the local header), checks that no
  local entry is listed twice, and that every entry has its declared size and CRC-32; `inflateRaw` and `inflate` with a
  buffer stop at its end and return what they inflated. New optional `UnzipLimits` (`maxEntries`, `maxBytes`) as the
  fourth argument of `unzip`. Invalid or damaged archives that were read before now throw
- MessagePack moved down from `@molstar/io` to `@molstar/core`: `@molstar/core/data/msgpack` (`encodeMsgPack`,
  `decodeMsgPack`, their extension hooks) and `@molstar/core/repr/codecs/msgpack` (`MsgPackCodec`, the tree's codec, and
  `msgPackColumnDecoder`, its column extensions as a decoder hook for a plain value). `@molstar/io` re-exports both at
  their old paths (`common/msgpack/decode`, `common/msgpack/encode`, `repr/msgpack`).
- `@molstar/core/data/text/delimited` (`readDelimited`): RFC 4180 delimited records with plain string cells (a
  one-character delimiter, quote and comment, a BOM skipped, LF/CRLF/CR, errors with their line). io's CSV reader is
  unchanged.

### `@molstar/core/repr`: a tree core for languages described as data

- `@molstar/core/repr`: a codec-independent tree core for languages described as data. Nodes with `custom` data and
  namespaced kinds; typed columns (eight typed-array types and a dictionary-coded category) identified by element type
  and bytes, every NaN one NaN; the Merkle hash; addresses with query segments, canonical printing and a form-resolver
  table; coded issues with severity. `repr/schema` adds `column` and `table` params, validation reporting every issue,
  normalization on read, defaults and docs. `repr/builder` is a typed builder engine whose methods return addresses;
  `repr/codec` a codec interface with a conformance suite; `repr/codecs/json` and `repr/codecs/sexpr` the JSON and
  S-expression codecs (undeclared columns tagged, long columns elided in printing). Written from meso\*'s tree core.
- `@molstar/core/repr/patch`: git's model for repr trees. A patch of six ops (set, unset, insert, remove, move with
  rename, replace) is applied to an immutable root by `applyPatch`, which normalizes and validates what changed, keeps
  refs following a move, and refuses a dangling or silently retargeted ref unless the patch allows it. It returns the
  new root, its net `Changes` and an inverse. `diff` derives a patch between two roots; `patchLanguage(language)`
  describes patches as repr trees. `@molstar/core/repr/patch/conformance` is the law suite (apply, inverse, diff) a
  language can run.
- `@molstar/core/repr/patch`: `merge3(base, ours, theirs, options)`, a three-way merge of revisions by node. It returns
  the merged root with its net `changes` from ours, or the conflicts (`set`, `remove`, `insert`, `replace`, `order`,
  `invalid`; `move` reserved) with a validated `partial`. A node both sides inserted, placed two ways, is an `order`
  conflict. A stale patch is rebased as `merge3(base, current, applyPatch(base, p).root)`.
- `@molstar/core/repr/patch`: applying a patch derives the new revision's ref index from the old one's, lazily, instead
  of rebuilding it, so a chain of edits on a spec with thousands of refs no longer pays a full index build per edit (at
  10,000 refs a move's apply about 10 → 6 ms; a one-key set beside 30 story steps about 3 ms).
- `@molstar/core/repr/patch`: a stored `set` value (a story step's) is a ref when its key is a ref in the language,
  whatever the spec holds, so it follows renames and moves the same way forward and back, and undoing a patch gives the
  spec back, nested steps included. An edit is no longer refused because it makes one of a step's own ops stop applying;
  a step's ref left dangling or rebound is refused as for any ref.
- Repr/tree: address forms take positional values before keyword params and operator symbols as heads (`OperatorKinds`),
  for expression languages; existing addresses read and print as before.
- `@molstar/core/data/cbor`: a CBOR encoder and decoder (RFC 8949) with no dependency: definite lengths written,
  indefinite read, bignums as bigints, strict UTF-8, bounded depth, errors with offsets; RFC 8746 typed arrays as
  columns, zero-copy where aligned (`cborColumnEncoder`, `cborColumnDecoder`).
- `@molstar/core/repr`: four atoms a reader keeps apart from strings with no language: a symbol (`sym`, interned), a
  quantity as written (`quantity(7.1, 'uM')`), an address (`address('/a/b')`) and bytes (`bytes(data)`); hashed apart
  (trees without them keep their hashes), spelled in JSON (`$sym`, `$q`, `$addr`, `$bytes`), MessagePack (`0x1b`–`0x1d`,
  bytes as `bin`) and the S-expression (tagged forms `(:$sym …)`, …); `symbol`, `quantity` and `bytes` param types.
- The S-expression and address readers take a dialect: `strings` (the default, as before) or `typed` (bare words are
  symbols, `7.1uM` a quantity).
- `@molstar/core/util/base64`: strict base-64.
- `@molstar/core/repr`: refs are address atoms. A `ref` slot normalizes an address string to an atom (a `ref` with `in`
  stays an id string); an address atom anywhere (params, custom data, `any`, lists, data forms) is followed by moves and
  judged by link integrity, with or without a language. A printer or JSON encoder given the language writes declared
  refs plain, as before.
- `@molstar/core/repr`: remarks: comments and a tool's data on any node (`Node.remarks`, anchored at its head, tail, a
  key or an argument), kept by every codec and patch, never validated; outside the meaning hash (`hashNode` unchanged)
  and inside a second one (`hashRemarks`); a revision is named by both (`revisionOf`), equal to `hashNode` for a tree
  with none; the `remark` op. The S-expression reads comments as remarks when asked (`ReadOptions.remarks`).
- `@molstar/core/repr/codecs/cbor`: a CBOR codec for repr trees (`cborCodec`): a node is a map under a tag of a block of
  eight (default 45504–45511, IANA's first-come-first-served range; `tagBase` moves it), the atoms and the category
  column under the same block, columns as RFC 8746 typed arrays read in place where aligned, remarks kept; untrusted
  input reported as issues (`repr.codec.cbor.*`). A remark's `data` must be a plain record in every codec: a tag or
  extension there is an issue, not a record.
- `@molstar/core/repr`: `set-rows`, a patch op writing some rows of a typed column (a range or sorted rows, dense or
  sparse, through a path into a table or record), with its inverse; a column is copied once a patch and its hash
  computed once; `Changes` gives the rows written (`ParamChange.rows`); refusals `repr.patch.rows`.
- `@molstar/core/repr/codecs/sexpr`: the stored printing, `sexprCodec({ stored: true })` (`SexprCodecOptions`): every
  column whole and comments and `(@…)` forms read back as remarks, so a stored text round-trips by both hashes;
  `PrintOptions.order: 'held' | 'declared'` (params and declared records in their kind's declared order, undeclared keys
  sorted). Both printings write a float32 value by its shortest text that reads back to the same bits (`0.6`, not
  `0.6000000238418579`).
- `@molstar/core/repr/patch`: `classifyChanges(changes, { language? })` sorts a patch's net changes into seven classes
  (structural, value, relink, rename, reparent, order, remark) for a holder of derived state; `Changes.reordered` and
  `ParamChange.rewritten` and `relinked` record reorders and ref-only rewrites, a removed node's entry is marked
  (`ClassedChange.removed`); `KindSpec.ordered` marks kinds whose children's order is meaning.
- `@molstar/core/util/number`: `float32Text(v)`, a float32 value's shortest decimal text that reads back to the same
  bits (`0.6` for `Math.fround(0.6)`, not `0.6000000238418579`).
- `@molstar/core/repr`: relative addresses (`.`, `./a`, `../c`), resolved against the node that holds them and followed
  by moves and renames, kept relative (`AddressPattern.up`, `resolveRelative`, `printPattern`); `parseAddress` reads
  relative text only when asked (`relative`), so a reader of absolute patterns never sees one; relative address atoms in
  every codec, under `typed` and in `ref` slots; a stored patch's `at` and `parent` stay absolute. Under `typed`, the
  words `.` and `..` read as address atoms (a `string` slot still takes them as strings).
- `@molstar/core/repr/schema`: definitions in a language (`Language.definitions`, `DefinitionsSpec`): a def holding one
  body root with typed parameters, a use naming it by address with arguments by name and overrides (`set`), holes
  `(<param> <name>)` inside a body; validation reads a use as its def root's kind, checks arguments, holes, cycles, the
  nesting and placed-value bounds (nodes, list items, record fields), and an override's reach (the instance root's
  params and children, and the names its def `exposes`); defs outside the tree through a resolver
  (`ValidateOptions.resolve`); `exposedResolver` for the `(<exposed> <name>)` address step.
- `@molstar/core/repr/patch`: definitions in patches: `patchLanguage(language, { override: true })` (a use's overrides
  as a patch language, its addresses relative to the instance); link integrity through uses (removing a def in use, an
  exposed name an override or a ref reaches, or a body node one names is refused as dangling; renaming or moving one
  rewrites every use's `def`, override and ref through a use in the same patch); an edit of a def re-validates its uses,
  transitively.
- `@molstar/core/repr/def`: the derived tree of a tree with definitions: `expand(language, root, options?)` replaces
  every use by its instance (holes filled, overrides applied inner to outer, a use's own params and custom data over the
  root's), shares equal instances, bounds nesting (`maxNesting`, 32) and placed values (`maxNodes`, 10^7) and maps refs
  through exposed steps (`Expansion.exposed`); `expandCache()` keeps instances across calls, so an edit rebuilds only
  what it changed; `usesOf` lists the uses a def's edit reaches. Encoders write a declared ref plain at its place only.
  `@molstar/core/repr/schema`: `declaredColumnPlaces` and `ColumnPlaces` removed.
- `@molstar/core/repr/schema`: a relative ref with no holder (in the params or args of a node in a slot, a node with no
  id and what is under it, a data form, a node an override writes) is `repr.tree.address.relative`, so a patch writing
  one with a language is refused even with `allowDangling`; every def is bounded by `maxNodes`, used or not. Validation
  and expansion read a value shared at many places once an object.
- `@molstar/core/repr`: the S-expression printer's cost is linear in its output (a subtree's one-line width measured
  once, never re-flattened at each level), and `float32Text` finds a float32's shortest text without string round trips;
  the text is byte for byte the same (every float32 bit pattern checked). A column of 10^6 float32 triples: 7.2 s → 0.74
  s; 10^5 nodes of seven float32s: 23 → 4.5 µs a node; `float32Text` 2.1 µs → 0.17 µs a value.
- `@molstar/core/repr`: a unit may open with `/` then a letter, a rate (`0.01/h`, `5/s`): under the `typed` dialect the
  word reads as a quantity of unit `/h`, where it read as a symbol (`1/2` and `94/` stay symbols); the printer writes it
  back bare. The JSON, MessagePack and CBOR codecs accept such a unit in a tagged quantity.
- `@molstar/core/repr/schema`: `KindSpec.idIsHead`, a section's id implied by its head: the S-expression printer writes
  `(cell …)` for a node of kind `cell` whose id is `cell` (on the tree's own nodes, the root and its children down; any
  other id prints, and a node held as a value writes its id), and a reader told the kinds (`ReadOptions.idIsHead`, from
  `idIsHeadOf`; `sexprCodec({ language })` tells its own) gives such a node its head as its id when none is written.
  `checkLanguage` takes it on a kind that is an id, with `ids: 'required'`, and no data form. Additive: a language that
  declares none prints and reads as before.
- `@molstar/core/repr/tree`: `isUnder(a, prefix)`, whether an address is at or below another, exported.
- `@molstar/core/repr`: a kind's namespace may be dotted (`a.b:c`), compared whole; a language id outside the grammar
  writes its kinds bare.
- `@molstar/core/repr`: twelve operator kinds (`OperatorKinds`, `isOperatorKind`) are kinds of data forms, wherever a
  data form may sit (a child or the root); a form's head token is its kind (`(/ a b)`), and a language declares them as
  `data` kinds with no ids.
- `@molstar/core/repr`: record kinds (`DefinitionsSpec.recordKind`): a definition's `parameters`, `with` and `exposes`
  read from a headed node as from a record, in validation, expansion, link integrity and the cache key.
- `@molstar/core/repr`: patches insert, remove and move children without ids by index (`{ index }` places, `child` on
  `remove`/`move`) with exact inverses; `diff` writes those ops for such lists (a bounded longest common subsequence)
  instead of replacing the parent; `Changes.madeChildren`/`removedChildren`, `ClassedChange.child`; `merge3` reads such
  a list as one key; a patch leaves no empty `children` or `remarks` list.
- `@molstar/core/repr`: the S-expression reader is 30 to 46 % faster (10^5 nodes: `readForms` 53/94 MB/s typed and
  strings, `parseSexpr` 39/62), what it reads unchanged (a recorded differential fixture); a heavy guard holds its rate.
- CBOR: typed columns (and a category's codes) are written aligned to their element size, padded by nested self-describe
  tags, so a document read from an aligned buffer decodes every column as a view; the reader drops nested self-describe
  tags without a depth level. Decoding 10^6 rows: int32 −95 %, a category −86 % (MessagePack −83 %); decode then hash of
  floats −15 to −50 %; a 10^5-node tree with columns at every node −39 %.
- `@molstar/core/util/assets`: `AssetRangeReader.validators` gives the `ETag` and `Last-Modified` of the revision a
  range reader reads (a file's modification time as an HTTP date), for a consumer to compare across opens.
- `@molstar/core/repr`: `KindSpec.extensionParam` and `KindSpec.fallbackParam` keep an extension's params and a newer
  type's params given a fallback.

### Reactive streams and states

- `@molstar/core/reactive`: a small rxjs-shaped stream library (`Observable`, `Subject`, `BehaviorSubject`,
  `Subscription`, `of`, `merge`, `combineLatest`, `timer`, `map`, `filter`, `distinctUntilChanged`, `skip`, `take`,
  `startWith`, `tap`, `switchMap`, `share`, `debounceTime`, `auditTime`, `throttleTime`, `firstValueFrom`,
  `lastValueFrom`) and states (`State`, `derive`, `batch`, `toState`) on one listener base. It interoperates with rxjs
  both ways (rxjs's `from`, `combineLatest`, `switchMap` take ours; ours take rxjs streams). One object per
  subscription; `derive` is glitch-free (a diamond computes and tells once) and lazy. Nothing uses it yet.
- `@molstar/core/reactive` also has `RecordState`, `derive` over named sources, `KeyedState` and `KeyedSelector` (a
  change visits only the keys it concerns), `Scope` and `ReactiveModel` (mount, unmount, retire; owned subscriptions,
  listeners and resources at one object each).
- `@molstar/core/util/object`: `isPlainRecord`, `sameShallow`, `sameData`, `shallowEqualObjects`, `shallowEqualArrays`,
  `deepEqual`; `shallowEqual` compares values by `Object.is` and makes no key arrays. The equality helpers of
  `@molstar/core/util` (`shallowEqual`, `shallowEqualObjects`, `shallowEqualArrays`, `deepEqual`) are the same
  implementations, with `Object.is` (`NaN` equals `NaN`, `-0` differs from `0`); its `arrayEqual` is `util/array`'s
  (`undefined` equals an empty array).

### State

- Fix: a node below a Null object that is evaluated again because a dependency changed no longer fails the update
  (`Cannot set properties of undefined`) when it has children added in the same update; they get cells
- Fix: a dependency with no cell (below a Null object, or deleted while a dependency derived from params kept its
  dependent) no longer fails the update or leaves the dependent with an object made from a disposed one: the dependent
  is evaluated again and is in error (`Unresolved dependency.`) until a cell of that ref exists, then it is linked and
  evaluated again, in the same update
- Fix: a dependency that has no object after this pass (below a new Null object or an error, or evaluated below a Null
  object) no longer stalls its dependent and fails the whole update (`Unresolved dependency: … (waiting on: …)`); the
  dependent alone is in error
- Fix: a state builder that removes a node no longer writes into the state's tree before it commits. A node added under,
  updated or depended on by a node whose ref hashes like the removed one's (common for generated refs) appeared in
  `state.tree`, and the next update could fail with "Cannot read properties of undefined (reading 'ref')". Nodes added
  to the root after the root was cleared in the same builder are kept
- Fix a builder's `updateState` evaluating its node, and a rebased builder losing its tag, `dependsOn` and flag edits
- Fix `setDependsOn` not updating the tree's dependencies: deleting the dependency left the dependent in error
- Fix `OrderedSet.forEachSegment` emitting an interval's last segment twice, `IntervalIterator` for intervals not at 0,
  `Segmentation.projectValue` inside a segment, `ChunkedArray.is`, Column `toArray` from the last row, `deepClone` of
  typed arrays, Map and Set, `LRUCache.set` of an existing key, the UTF-8 fallback decoder (2- and 4-byte sequences),
  `Sphere3D.copy`/`expandBySphere` keeping stale extrema, a reused `MinimizeRmsd` state writing into a caller's centre,
  and Tensor `getCoords` of rank 4+ spaces writing a stray key
- Performance: builder `updateState` no longer scans the builder's actions. 10k nodes: 257 → 4.6 ms
- Performance: a builder commit carries the flags written after its `build()` without visiting every flagged node. 10k
  flagged nodes: 1.1 → 0.01 ms per commit
- Performance: a state update walks the evaluated subtrees once for their status and the scheduled set; queued updates
  wake only the next one (1000 queued: 5.6 → 0.5 ms)
- Performance: `OrderedSet.subtract` of a sorted array from an interval walks both once (200k − 100k: 4.9 → 0.3 ms);
  `SortedRanges` finds a unit's first polymer range by binary search (2500 units × 2500 ranges: 24 → 0.7 ms)
- Performance: `PD.isParamEqual` compares array values by index (100k: 3.3 → 0.04 ms); `distinctColors` keeps the lists
  of its last 16 calls ('generate' palettes rebuilt per theme: 3.3 → 0.01 ms for 20 colors)
- Performance: `floodfill3` of a plain space walks by strides from the faces (220×227×233: 451 → 200 ms)
- `StateBuilder.To.untag(tags)` removes tags from a node, replayed on a rebase.
- `StateTransform.State.hiddenParts`: a flag without a version, saved as an array (a session's `cell:hidden-parts` key).
- [Breaking] A cell whose parent became a Null object ends with status `ok` and no object (it stayed `pending`, and a
  whole subtree with it); `StateObjectSelector.isOk` is false for such a cell, and `checkValid()` throws for it.
- State actions and transformers take `display.triggerLabel`, the label of the button that runs them ("Download",
  "Open"); a UI falls back to a generic one without it

### Math, data structures and utilities

- `Clip.classifySphere` and `Clip.classifySphereObject`: how a sphere lies against clip objects (no point clipped, some,
  every point), from distance bounds valid for every shape; `Clip.getSignedDistance`, the shaders' signed distance on
  the CPU. `Clip.canIntersectSphere` on them: exact for planes, cubes, cylinders and round spheres, bounded (no longer
  always true) for ellipsoids and infinite cones
- `HalfOpenRanges`: sorted, merged, half-open int32 range sets in an `Int32Array`, with normalize, union, intersect,
  subtract, size, overlap (zero-length ranges and the system end included) and compare.
- `@molstar/core/data/immutable`: persistent `HashMap`, `HashSet` (CHAMP, flat below a threshold), `OrderedHashMap`,
  `OrderedHashSet` and `Vector`, with transients (`asMutable`/`asImmutable`, a dead handle after `asImmutable`), a hash
  and equality per collection (SameValueZero keys and `defaultHash` by default) and structural `equals`/`hashCode`.
  `memoHash` is an opt-in bounded string-hash memo. The entry is 28.2 kB minified (7.9 kB gzip). Mol\*'s state tree
  still uses immutable.js.
- `PCG` (`@molstar/core`'s `data/util/hash-functions`) is now a real PCG32 (64-bit state, XSH RR, the reference
  `pcg32_srandom(seed, 54)` sequence). The old one kept 32 bits of state and was biased (floats' eighths from 8.6% to
  21.1%). Seeded sequences change: the gray shades of distinct group colors around a gray base, SSAO's sample noise, the
  volume dot representation's and the streamlines' seeded placements.
- Add `keyedUniform` (`data/util/hash-functions`) and `Quat.fromKeyedUniform`: uniform random draws by a seed and a key,
  with no state.
- Add `SphereGrid` (`math/geometry/lookup3d/sphere-grid`): a grid of spheres that takes inserts, with overlap queries.
- Add `polylineLength`, `simplifyPolyline` and `resamplePolyline` (`math/geometry/polyline`), in 2D and 3D.
- Add `intersectMesh` and `MeshRayLookup` (`math/geometry/mesh-ray`): the nearest triangle a ray hits.
- Add `intersectDistanceField` (`math/geometry/distance-field-ray`): where a ray first crosses a sampled distance grid.
- `BoundaryHelper` gains a `'ritter'` mode: a fast bounding sphere between the centroid sphere and the many-direction
  ones (100k positions in under a millisecond).
- Fix `ReadonlyUint8Array.is` (and text CIF parsing) for a `Uint8Array` from another realm (an iframe, a `vm` context).
- The input observer's wheel input gains `pixelSpinX`/`pixelSpinY`, a pixel delta's spin at its size; the pinch input
  gains `centerX`/`centerY`, its centre in element pixels.
- The wheel input gains an optional `isPinch`: a trackpad's pinch (a wheel with `ctrlKey` but no Control key held), its
  modifiers left the held keys.
- `GridLookup3D` queries are faster with the same hits in the same order and the same squared distances, and no extra
  memory: lookup indices are resolved without the per-candidate `OrderedSet.getAt` dispatch, and a contiguous
  `SortedArray` (the elements of a typical unit) is treated as a range. `find` 1.25–1.35× (one find per atom, 186k
  atoms: r 4 Å 108 → 82 ms, r 6.4 Å 199 → 153 ms; 7qpd r 4 Å 8.4 → 6.5 ms), `approxNearest` ~1.2×, `nearest` ~6 %
  (#1992)
- `formatGenomic(n, step)` in `@molstar/core`'s `util/number`: a genomic position in bases, kb or Mb, chosen by a
  ruler's tick step.
- `formatCount` (counts in words: exact, short, "N of M", an estimate, by locale).
- `@molstar/core/util/sequence-constants`: the standard component of each letter by alphabet and its inverse
  (`standardComponent`, `standardLetter`), with the amino-acid names table moved there.
- `@molstar/core/util/map` gains `mapsEqual`.
- `formatValue` parses each format spec string once, which cuts the allocations of `formatGenomic` (a genomic ruler's
  labels while panning).
- `@molstar/core/util/markdown`: a small Markdown tokenizer (`parseMarkdown`, `parseMarkdownInline`, a typed tree, HTML
  dropped; `isSafeMarkdownHref` for renderers that follow links).
- `@molstar/core/util/markdown`: parsing is linear in its input, including hostile input (headings, lists, inline
  marks); strong, emphasis and links nest at most 8 deep. `isSafeMarkdownHref` reads the scheme as a browser does
  (`\x01javascript:` and `java\tscript:` are rejected). Link destinations keep balanced parentheses and decode entities
  and escapes; `&constructor;` and other names an object inherits stay text.
- `PD.Group` can name the boolean that switches it on and off (`switchedBy`); graphics' illumination params use it.
- Fix `PD.ObjectList` ignoring its `ctor` option: a list's "Add" now creates the item it gives, not the element's
  defaults.
- The canvas's click slop is a setting (`InputObserverProps.clickSlop`, `InputObserver.clickSlop`, defaults 4 / 4 / 20
  px); `isClickMove` is the one click rule.
- [5.x] The input observer reports a key let go wherever it is let go (a key pressed on the page and released in a field
  that took the focus), and lets every held key go when the window loses focus: trackball key moves no longer run on

### Colors and palettes

- Oklab conversions and interpolation (`Color.interpolateOklab`), color-vision-deficiency simulation (Machado 2009) and
  a separation check, residue color schemes as data (`util/color/residue-schemes`).
- The hydrophobicity scale moves to `util/color/residue-schemes`; `@molstar/model` re-exports it under its name.
- Value palettes gain an optional `scale` (`linear`, `log`, `sqrt`) with `mid` and `non_positive`; categorical palettes
  gain `unlisted: 'hash'` (FNV-1a over UTF-8); `ValuePaletteLists` is lazy. Defaults are unchanged.
- MolViewSpec's palettes (categorical, discrete, continuous; their params, split colors and named lists) are one
  implementation in `@molstar/core/util/color/value-palette` and `value-palette-params`, which MVS's runtime uses. It
  takes the values to color rather than an MVS annotation, so any per-residue values can be colored through a palette;
  its continuous and discrete functions allocate nothing per call (`palette.at`). MVS and SVS colors are unchanged.
- `@molstar/mvs/components/annotation-color-theme`'s `makeContinuousPaletteCheckpoints` is removed (see
  [migration.md](migration.md)).
- Fixes: a categorical palette's value named like an `Object.prototype` member (`constructor`) no longer breaks MVS's
  color lookup; color names are only the table's own.
- Core: `util/color/value-palette-eval`, the value-palette evaluation without Mol*'s colour lists; `value-palette`
  re-exports it with `ValuePaletteLists` (`ValuePalettePropsOptions.lists` is new). Each colour list is a named export
  of `util/color/lists` (`ColorListViridis`, …); `ColorLists` is unchanged and tree-shakable, so importing one list
  ships only that list.
- Color lists `okabe-ito` (Okabe–Ito, distinguishable with color-vision deficiencies) and `many-distinct-prism`
  (Many-Distinct redrawn in OKLCH, Mol*'s green and orange first).

## IO

### Parsing from bytes

- Text CIF is tokenized over its UTF-8 bytes: `CIF.parseText` (and `parseCifText`) also takes a `Uint8Array`; a string
  is encoded first. 124 MB, 1.12M atoms: parse 650 → 302 ms (median of 5), retained 320 → 265 MB; model 424 → 425 ms
  with 245 → 174 MB allocated. Field values are unchanged; a UTF-8 byte order mark is skipped; input of 4 GiB or more is
  refused instead of wrapping around.
- `CIF.parse(Uint8Array)` reads text CIF too, told apart from BinaryCIF by the first byte (BinaryCIF was the only
  option; `CIF.parseBinary` stays strict); the plugin's Parse CIF accepts a Binary data cell holding text CIF.
  `cif2bcif` reads text without a string.
- BinaryCIF: a field decodes on its first access, sorted and windowed `atom_site` columns are made on first read, the
  common encoding chains decode in one pass, and coordinates decode straight to Float32. 1.12M atoms: model retained 342
  → 244 MB, allocated 377 → 318 MB (time 391 → 419 ms, within noise); all `atom_site` columns decode in 67.5 ms instead
  of 84.5.
- Behaviour: the coordinates (atomic and IHM coarse) of a BinaryCIF model with quantized coordinates (FixedPoint, the
  usual encoding) are Float32, as a text CIF model's (they were Float64); raw Float64 coordinates stay Float64.
- Core: `parseIntBytes`, `parseFloatBytes` (number-parser), `utf8Encode`; `utf8Read` is faster for short ASCII.
- BinaryCIF string columns stay dictionaries (an index per row into their distinct strings; views and windows gather the
  indices): 1.12M atoms, model 419 → ~334 ms, retained 244 → 124 MB, allocated 318 → 124 MB.
- [Breaking] `Column.__array` and `CifField.__array` are the method `storage()`: `{ kind: 'array', array }` or
  `{ kind: 'dictionary', indices, values }`. `Column.ofDictionary` is new.
- Fix: `toArray({ start })` of a `Column.window` or `Column.view` of a computed column read from the window's first row.
- The line-based text formats read their UTF-8 bytes, not a decoded string: `TextByteTokenizer`
  (`reader/common/text/text-byte-tokenizer.ts`, the `Tokenizer` functions over a `Uint8Array`), `TextByteTokenColumn`,
  `TextByteFixedColumn`, `CifField.ofTextByteTokens`. XYZ, GRO, MOL, SDF, MOL2, PSF, TOP, PRMTOP, LAMMPS data and dump,
  cube, DX, OBJ, PLY, Dynamo tbl and CSV parsers take `StringLike | Uint8Array` (a string is encoded once); the plugin
  hands them a response's bytes (`SO.Data.readBytes`), held once and never decoded whole. Parse and read every column,
  synthetic files (`node scripts/pipeline-bench.mjs parsers`): XYZ 20×100k atoms 370 → 208 ms, GRO 20×100k 392 → 293 ms,
  LAMMPS dump 20×100k 392 → 273 ms, LAMMPS data 1M atoms 253 → 170 ms, cube 160³ 226 → 148 ms, OBJ 500k vertices 379 →
  228 ms, PLY 175 → 126 ms; SDF unchanged. Short string values go through a per-column cache shared with text CIF
  (`ByteStringCache`), which turns off for a column whose values do not repeat.
- The byte parsers and readers take `ReadonlyUint8Array` (core `type-helpers`, a `Uint8Array` without its writing
  members, checked by the types only): a parser cannot write into the shared bytes it is given. Core `utf8Read`,
  `utf8ReadValue`, `utf8ReadLong`, `asciiIndexOf`, `asciiStartsWith`, `parseIntBytes` and `parseFloatBytes` accept it.
- [Breaking] CSV follows RFC 4180 (`parseCsv`): fields keep their spaces, doubled quotes read as one, empty fields keep
  the columns aligned, `.` and `?` are values, comments are off by default; see [migration.md](migration.md).
- `parseDx(data, name, { binary })`: bytes are binary DX unless `binary: false`; a file without an `object 3` record
  fails instead of hanging.
- Fixes: a Dynamo tbl row with too few columns before the first full row misaligned the columns; a PLY format line with
  extra spaces or another version number is read; an ASCII PLY whose last list row has no line break no longer hangs; a
  GRO without decimal coordinates is an error, not zeros.
- `@molstar/io`: a MessagePack codec for the repr tree (`MsgPackCodec`, `@molstar/io/repr/msgpack`). Typed columns are
  written as extension types 0x11-0x18 and decoded in place where aligned; it also covers category columns, NaN, the
  infinities, -0 and bigints, and round-trips with the JSON codec by hash. Duplicate and non-string keys are reported,
  and a lone surrogate is refused at encode.
- MessagePack strings and keys now keep a leading U+FEFF (BinaryCIF included).
- `@molstar/io/common/bgzf` and `common/tabix`: BGZF read whole or by virtual offset over core's range reads; TBI and
  CSI indexes, a region's lines as bytes with extents by htslib's rule; every bound refused before it allocates.
- Fix: core's `ungzip` reads every member of a multi-member stream (BGZF, concatenated `.gz`), skipping trailing zero
  padding; a member cut short throws.

### Maps, annotations and downloads

- CCP4/MRC maps: read mode 6 (unsigned 16-bit); fix the values of big-endian maps of modes 1 and 2; wait for the values
  of a map read through a file handle.
- Volume server: pack and serve unsigned 16-bit maps; its API schema lists every value type.
- CryoET Data Portal NDJSON: read instance points; warn about the lines of other types, which are not read.
- `@molstar/model`: add `getDensityServerGrid` (a density server block as samples in a cell, with no `Volume` made), and
  `VolumeServerHeader` with the volume server's header, cell and box URLs (`formats/volume/volume-server`).
- [Breaking] Add `NetworkError` (`code: 'network'`): a download no server answered, or cut off before its end, whole or
  by range. A range read's message in a browser is the generic one, as a whole download's.
- [5.x] `SimpleBuffer.fromUint8Array` and `FileHandle.fromBuffer` read a `Uint8Array` that starts inside its buffer (a
  file held in a zip archive, a `subarray`) at its own offsets: they read from the start of the whole `ArrayBuffer`, so
  a CCP4 map held in a session failed with 'missing "MAP " string'

## Model

### Bond providers

- Pluggable bonds: a `BondProvider` (`@molstar/model/.../unit/bonds/provider`) supplies a structure's intra-unit bonds,
  inter-unit bonds or both, starting from the built-in computation (`ctx.builtIn()`) or replacing it. Its instance is a
  constructor argument of a unit and a prop of a structure (`Structure.Props.bondProvider`), fixed for their life and
  passed on to children, symmetry copies, assemblies, merged units and remapped frames; the intra-unit bond cache is one
  per provider. Without one, the bonds are exactly the built-in ones, as before (#2016)
- `PluginContext.bondProviders`: the plugin's providers, registered by a spec (`registry.structure.bondProviders`) or
  added and removed at run time. `StructureFromModel` (in every structure type) and `StructureFromTrajectory` take an
  optional `bonds` param (`{ name, params }`); a name the plugin lacks, or a provider not applicable to the model, falls
  back to the built-in bonds, with a warning when a snapshot names it (#2016)
- `DefaultRegistry` gets a `DefaultBonds` entry: `'none'` (only the bonds the file states: bond tables, CONECT,
  struct_conn, the component dictionary; none from distances) and `'per-unit'` (other providers chosen per unit by
  entity type, chain or entity). `BondComputationProps.noDistance` is the flag behind `'none'` (#2016)
- For providers that perceive bond orders: `ctx.modelStructure()` in `intra` (the unit's model as a structure with the
  built-in bonds, once per model, for a unit's links to other units), `BondType.Flag.OrderUnknown` on covalent
  struct_conn bonds whose order the file does not state, and `computeRings(unit, bonds)` /
  `UnitRings.create(unit, bonds)` over a graph being built. Bond hashes pinned in tests change with the new flag (#2016)
- `@molstar/bond-orders-extension`: bond-order perception from 3D coordinates (Sayle 2001, Labute 2005, Zhang 2012) as a
  bond provider, `'bond-order-perception'` with modes `auto` (orders the file does not state, outside canonical
  residues) and `forceCompute` (every bond); `BondOrders` is its registry entry. `examples/bond-providers` offers it
  beside the other providers
- `@molstar/model`: `computeResidueRings(unit, start, end, bonds?)`, the rings of one residue as `computeRings` gives
  them, for a bond provider that needs a few residues' rings, not the whole unit's
- `@molstar/bond-orders-extension`: improve bond-order perception. On the CCD benchmark (connectivity from the CCD, H
  stripped), passes went from 47,726 to 49,192 of 50,810 on ideal coordinates.
  - linear (sp) atoms: fix context where sp is bonded to sp2 (e.g. cumulenes).
  - aromatic rings: kekulization follows Huckel atoms typings; better handling of fused candidate rings; fix distorted
    angle for S or Se in aromatic rings was considered as sp3.
  - functional groups: added patterns for the S=O of a sulfur with three substituents (sulfoxides, sulfinic acids); skip
    assigning double bonds for guanidinium on a candidate aromatic ring (leave optimization with the kekulization pass)
  - benchmark: remove "known" categories for better aggregates measures

### Periodic trajectories

- Frames of a simulation in a periodic box show every molecule whole: a molecule the engine wrapped across a face is no
  longer drawn with bonds and backbone stretched across the box. On by default for frames with a simulation box
  (coordinates with a cell: XTC, TRR, DCD, NetCDF; GRO); `ModelFromTrajectory`'s new `periodic: 'off'` shows the frames
  as written. Crystal and NMR models are never changed.
- `periodic: 'box'` also moves each molecule into the drawn box, and `periodicCenter` centers the box on a selection
  (polymers by default): the protein in the middle, the solvent around it, in every frame.
- `periodic: 'nojump'` keeps each molecule from jumping a box length between frames (molecules leave the box as they
  diffuse): seeks walk from a checkpoint every 64 frames, playing steps one frame.
- MolViewSpec: `custom.molstar_periodic` on a structure node (`'whole' | 'box' | 'nojump' | 'off'`, or
  `{ mode, center }` with center `'box'`, `'polymers'` or a selection expression), a Mol\*-specific key.
- The ensemble structure of all frames (`StructureFromTrajectory`) takes the same `periodic` params: whole by default.
- LAMMPS: triclinic boxes (tilt factors, the dump's bounding-box bounds corrected), the box's corner as its origin (the
  unit cell is drawn there), scaled coordinates through the tilt; frames get a box only when periodic in x, y, z.
- LAMMPS image flags (`ix iy iz`) are read: frames keep the file's wrapped coordinates, and whole and no jump use the
  unwrapped ones, exact (`Frame.unwrapped`, `Model.UnwrappedConformation`). The dump-only topology's scaled coordinates
  go through the box tilt too.
- Without topology bonds (GRO, PDB), molecules the residue order leaves apart (a ligand split into residues) are joined
  by distance across the box, never to water, ions or metals. A 1M-atom frame is made whole in about 15 ms.
- Periodic images: a simulation box's neighbouring boxes through the symmetry structure (`structure.symmetry`, cells;
  "periodic images" in the command menu, a switch in the trajectory bar's box menu), following an NPT box.
- NAMD extended system files (`.xsc`, `.xst`): a DCD's frames get their boxes with origins, by step (`load.trajectory`'s
  `boxes`, the plugin's `CoordinatesWithBoxes`, `Frame.step`); a dropped `.xsc`/`.xst` file gives them to the last
  trajectory loaded; MolViewSpec: `custom.molstar_boxes` (`{ url }`) on a coordinates node.
- GRO reads triclinic boxes (all nine box values: the rhombic dodecahedron, the truncated octahedron); it read a
  rectangular box before. `GroHeader.boxVectors` holds them.
- Library: `PeriodicBox` (`@molstar/core/math/geometry/periodic-box`), `Model.PeriodicBox`,
  `Model.withAtomicConformation`, `Frame.box`, `ModelPeriodicity` (`makeWhole`, `apply`, `applyNoJump`)
  (`@molstar/model/model/structure/model/periodic`).
- Fix: a structure built from a MolViewSpec trajectory (model, trajectory with coordinates, model) has the model it is
  built from in the structure hierarchy, so the trajectory bar and `trajectory.*` see its frames (they read the
  topology's single model before).

### Particles

- [Breaking] Particles are opt-in: `ParticlesRegistry` (`@molstar/engine/particles-registry`) holds the particle
  formats, transformers, representations, themes and animation, and `DefaultRegistry` none of them; the classic viewer
  composes it and reads particle files as before.
- Small real particle files for tests and stories in `data/examples/particles/` (CryoET Data Portal, RELION, Dynamo,
  Artiatomi, Simularium), with their sources and licenses.
- Particles without radii are drawn at half the typical distance between neighbors (the `particle-size` theme's
  `defaultSize` is 0, "from the spacing", instead of 1 Å; `getParticleSpacingRadius`), so cryo-ET picks show at about
  their size.
- A particle reads "Particle 165 · tomo 1 · class 2 · cc 0.4213" in bold, its list's name beneath (was "list | #165 |
  tomo 1 | …"); several are "N particles".
- A particle pack (`.mspk`, `formats/particles/pack.ts`): a particle list and its targets' sites as raw arrays read as
  views of the file, the targets as ranges. The yeast cell (31.5 M particles) in Node: the list in 0.1 s instead of 10.3
  s, 1.96 GB instead of 6.99 GB.
- Loaded in the Viewer (`particle_pack`, `.mspk`): the yeast cell's list in 0.17 s instead of 9.5 s, its heap 3.77 GB
  instead of 7.29 GB, the first frames 7.7 s sooner.
- `particle-pack` (`cli/particle-pack`): mmCIF particle assemblies (cellPACK, PetWorld; `.cif`, `.bcif`) to packs, and
  packs back to mmCIF.
- [Breaking] `ParticleList.targets`, `entities`, `compartments` and `radii` are arrays or runs (`ParticleValues`),
  `keys` optional: a pack's list holds a target's values once (the yeast cell's heap in the Viewer 3.77 → 3.17 GB).
- Particle packs version 2: a target's sites quantized (8 bytes a site, within 0.01 Å; `ParticleSites.quantized`, read a
  site at a time by `ParticleSites.getPosition` and `getRadius`): the yeast cell's pack 1.25 → 1.09 GB.
- A particle pack's sites drawn as they are (`Spheres.fromSites`: quantized centers, 8 bytes a site on the GPU, no float
  copy; WebGL2 and WebGPU): the yeast cell's scene 1.80 -> 1.50 GB of JS heap, its GPU data 531 -> 376 MB, its
  representations 6.6 -> 5.9 s (WebGPU).
- A pack's sites sized by their types (`siteType` sizes: a table of the radii by type, not a size a site) where a size
  theme sizes them by their radii: the yeast cell's GPU data 453 -> 376 MB and its CPU layers 228 -> 150 MB (WebGPU).
- Particle packs version 6: tile-ordered packs (`particle-pack --tiles 16`, `writeParticlePack(list, { tiles })`; a pack
  written again with `particle-pack in.mspk out.mspk`): the particles by tile in Morton order and a tile directory, a
  tile set of that size or coarser made without a pass over the particles (the yeast cell at 16³ in Chrome: 3.8 s -> 0.4
  s); a target's reach and volume stored, a tile set's catalog without a pass over the sites; the tiles' opacities
  stored, a view by the camera leaving out the tiles hidden without computing them (the yeast's fill at 16³ 9.1 -> 4.0
  s). A view's `opticalDepth`: the occlusion's threshold, lower leaving out more (faster, at times a gap).
- A tile-ordered particle pack drawn whole (not as tiles) is drawn by its tiles on WebGPU: the yeast cell in 3.7 s
  instead of 5.3 s (a pack written by target 2.2 s), so one file serves both.
- `Particle.withPoses(list, coordinates, rotations?)`: a copy of a particle list with other poses, recorded as one line
  of the same particles (`ParticleList.posesFrom`, `Particle.isSamePoses`); a trajectory's frame or a drag made so
  updates the particle targets' transforms alone (colors, sizes, the instances' order and the GPU culling's layout
  kept): PetWorld culled on the GPU, a frame 52-57 → 24 ms
- A target's atoms colored by element near the camera, blended in from its particle's color by their size on screen (the
  target representation's `structure.siteColor`: on by default, carbons keeping the particle's color, a radius of 4 to
  12 px; WebGL and WebGPU, the sphere raster too). For targets of known elements: a structure target, an mmCIF
  assembly's sites, or a particle pack's of version 5. A pack's by site type, no data a site: the yeast cell's 7 types;
  a structure target's a color an atom.
- Particle packs version 5: a target's sites keep their elements (`siteElements`, a type a distinct radius and element;
  `ParticleSites.elements`, `getElement`, `hasElements`). Versions 2 to 4 still read, without elements: packed again to
  have them.
- Particle tiles (`model/particles/particle-tiles.ts`): a particle list or trajectory subdivided on a regular grid, a
  light catalog of its targets up front, a tile's particles and the targets' data served on demand (sync or a task); a
  loader (`particle-tile-loader.ts`: the tiles wanted by priority, a few at once, a load no longer wanted cancelled, a
  target loaded once for all tiles); views of some tiles as one particle list (`particle-tile-view.ts`: keys kept across
  views, per target the tiles it is made of, a frame step the same particles posed otherwise).
- The tiles a camera would see something of (`particle-tile-visibility.ts`): in view, not sub-pixel, not hidden behind
  the tiles in front by their content's optical depth gathered along the camera's rays (`particle-tile-opaque.ts`: a
  tile's opacity per block of its cell from its molecules' volumes). The yeast cell in 16³ tiles, zoomed: 77 of 437
  tiles in view kept (1.1 M of 5.5 M particles).
- State transforms with the particles (examples to test them with): `particle-tile-set-from-list` (a list or trajectory
  in tiles, an optional delay as a fetch would have, the opacities) and `particle-tiles-view` (all, by id, in a box or
  seen by the camera, at a frame: a particle list the representations draw as any).
- A view of other tiles keeps the instances of the targets whose tiles are the same (their transforms, colors, sizes):
  the yeast cell's 30 tiles in view, a tile added or let go 450 -> 290-390 ms (headless WebGPU). The `particle-index`
  color theme colors a view's particle by its index in the whole, so it keeps its color in views of other tiles.
- A tiles view as a slot list (`particle-tiles-view`'s `slots`): a tile's particles at slots of its own, so the target
  representation on WebGPU adds and lets go of a tile's instances in one object kept across views (`target/paged.ts`: a
  tile's particles uploaded as stored, culled and composed on the GPU), not the targets' instances built again.
- A tiles view by the camera follows it (`particle-tiles-view`'s `follow`, on unless a camera is given): the
  `particle-tiles-follow-camera` behavior (in the Viewer) picks its tiles again as the camera moves and adds them as
  they load, in steps of the view's `budget` of particles with frames drawn between (not all at once).
- A tile set's and its views' defaults for working with tiles: 8 cells an axis, a view of the tiles seen by the camera
  (following it), as a slot list. A following view's `stepMs`: its updates by time (off by default).
- A following particle tiles view adds up to 1M particles a step by default (was 150k): the yeast cell filled in 2.5 s
  instead of 4.2 s, moving smoother. The hierarchy color theme colors a pack's targets by member (no per-particle
  colors).
- A particle tiles view by the camera adds the least occluded tiles first (what is seen fills before what shows through
  gaps), and loads the tiles the camera picks whenever the pick changes.
- WebGPU: tiled particle views and tile-ordered packs drawn whole prime the occlusion depth pyramid from their tiles'
  densities, so what lies behind dense content is culled through the gaps between molecules: the yeast cell's frames
  orbiting 80 -> 46 ms of GPU.
- Particle packs ordered by target store a density grid (`densityBlocks`, 64 by default; about 1 MB), and the target
  representation primes WebGPU's occlusion from it when drawing the list whole: the yeast cell's frames orbiting 99 ->
  41 ms of GPU. Lists without one compute it with the new `occluder` param's "computed where none" (opt-in).
- WebGPU: the occlusion's priming threshold is a canvas setting (`hiZ.occluderOpticalDepth`, 7 by default; lower is
  faster with occasional gaps), and a computed density grid is made in chunks without freezing the page.
- A tile-ordered particle pack opens read by range by default (dropped, opened or loaded from a URL whose server answers
  range requests): its tiles and targets read as a view following the camera wants them, never whole. The yeast cell's
  first tiles drawn after 1.3 s, 22 MB read up front of its 731 MB (a local server); other packs, or a server ignoring
  ranges, read whole as before. New: the `particle-tile-set-from-pack` transform.
- Particle Tiles: the grid's `cells` is "Auto" by default: a tile-ordered pack's written grid (its tiles read as they
  are, where another grid orders every particle again), else about 8k particles a tile; or a power of two (1-64). The
  tile set's description names the grid.
- Particle Tiles View: `maxParticles` caps the particles a camera view shows (0, the default: no cap), the tiles past it
  by priority left out: what bounds a view's memory on a phone. A capped view lets go of the tiles it passed.
- Particle packs: coarse levels (`writeParticlePack`'s `levels`, the particle-pack CLI's `--levels`): a tile-ordered
  pack written with an octree of samples of its tiles' particles (about a seventh larger), so a view by the camera draws
  far regions as a few particles drawn larger, read as one range each: the yeast cell whole as 7.7 k particles at the
  coarsest. A view's `detailPixels` (4) chooses where; within `maxParticles` it draws coarser before leaving tiles out.
  The pack's tile set's `levels` (on) uses them where written.
- Particle Pack Tiles: `siteStride` keeps every 10th or 100th of a target's sites (drawn larger, as a coarser level of
  detail): a tenth of the memory a view's targets take.
- Nested particle lists: a target of kind `particles` (a template) places a whole particle list at each of its
  particles, two levels (`model/particles/particle-nesting.ts`); a repeated part stored once, its placements a copy each
  (the yeast cell on a 2x2 grid: a pack of 714 MB, not 2.8 GB written flat). Every expanded instance a particle of its
  own: picked, labelled, highlighted, selected and layered alone, in one copy or in every copy (loci by path:
  `Loci.partial`, `ParticleNesting.ofCopy`, `ofInstance`, `ofTemplateParticles`).
- Particle packs with templates: a template a document of its own in the same file, written and read once;
  `scripts/particle-grid-pack.mjs` writes a cell's grid nested. A template tile-ordered (tiles about a store page's
  particles, by target within), with its coarse levels and boundary stored (read, not sampled: the yeast nested 2x2's
  representations 1.33 -> 0.82 s); a template an older writer wrote is read with a warning (write it again).
- The target representation draws a list with templates by its copies, not flattened: on WebGPU culled and composed on
  the GPU (the page store's cull: copies near first, groups culled whole, a copy the occlusion pyramid hides left out),
  on WebGL2 expanded in the vertex stage, on WebGL1 flattened. Far copies drawn at their template's coarse levels; a
  copy whose leaves are not loaded drawn at its coarse level meanwhile. The isg cell on a 16x16x16 grid, near and
  turning (Chrome): 45 -> 23 ms a frame.
- A template's leaf pages loaded where the GPU's cull wants them (a copy at full detail, its page in view), let go when
  no longer wanted; their GPU memory within the device's storage buffer limit (the yeast nested 2x2 whole: 1,728 -> 773
  MB of GPU storage).
- A nested pack opened from a file or URL by range where the GPU's cull draws it: its templates' particles read by page
  as the view wants them, kept in a 256 MB cache of the pack's (`ParticlePageCache`: one copy for every representation
  drawing it) (the yeast nested 2x2 opened: 304 of 784 MB read, 371 MB held instead of 855, 173 ms instead of 275). What
  needs all of a template's particles (flattening, spacefill, orientation, fibers, writing a pack, WebGL's copies)
  refuses such a template; switched to a backend without the GPU's cull (WebGL), the pack is read whole and drawn, by
  range again on WebGPU. A loci of part of a copy is bounded by its particles' positions where in memory (their page
  read, or in a stored coarse level: a click on a coarse copy), by its tiles' boxes where not (the yeast's particle
  44-76 Å, not about 2,360).
- A particle budget for a list with templates on WebGPU (`maxParticles` of the particle representation, 0 by default:
  none): the copies drawn a level coarser while a frame needs more, finer again where it fits; begun coarse, so no leaf
  page is read before the view's need is known.
- `Canvas3D.representationFailed`: a representation the canvas updated itself for a new graphics context (a backend
  switch, a restore) that failed; the plugin logs it with the cell's name, so the user sees it, not only the console.
- The particle target representation takes the representation's layers (overpaint, transparency, emissive, substance,
  clipping, wiggle) by particle; a list with templates by path, also where it is drawn by its copies (WebGL2) or by a
  page store (WebGPU, a slot list's too): a copy whole or in part apart from the others
- A slot list's next version reports a page given other targets alone (`Particle.withTargets`) in
  `ParticlePagesChange.retargeted`, no longer as removed and added; the particle page store keeps such a page's block
  instead of writing it again.

### Faster structures and components on large assemblies

Measured on 1tup expanded to 2×2×2 cell blocks (186k atoms): as 288 units in 9 symmetry groups, or as one model of

416 units.

- Inter-unit bonds take the atoms of a unit near its partner from the unit's grid instead of transforming every atom for
  every unit pair; edges and their order are unchanged. 288 units: 84 → 44 ms, 91 → 12 MB allocated; 416 units: 60 → 47
  ms, 51 → 8 MB
- `Bundle.toStructure` and `Loci.toStructure` keep symmetry sharing: copies of a child unit share one set of props
  (lookups, bonds, boundary), as the subset builder's children do. Every second atom of the 288 units: 195 → 9 distinct
  props, child boundary 44 → 4 ms, intra-unit bonds of all child units 115 → 4 ms
- Child structures (components, selections, focus) restrict the parent's inter-unit bonds when those exist instead of
  computing them: polymer component 79 → 0.7 ms (288 units), 65 → 0.1 ms (416 units). The edges are a recompute's on
  every pinned fixture, in the order of the parent's. A child shows what its parent shows: where a recompute could
  differ (a struct_conn partner outside the child, water and ion pairing decided by a unit's first element) and for
  bonds a trajectory frame carried over from an earlier one (`remapModel`)
- Structure and loci boundary spheres pick their EPOS directions by size: 98 up to 10k points (the unit spheres'
  extrema, or the selected elements), 14 above; before, structures used 14 above 500 units and loci always 98. Unit
  spheres keep 98. 416 units: structure sphere 14 → 2.6 ms, loci sphere of every second atom 32 → 11 ms. Radii move by a
  few % either way (−4 % to +1 % on the fixtures) and enclose the atoms as before; a sphere merged from several
  14-direction ones (the camera focusing several large loci) can miss atoms by up to ~2 Å (0.6 Å before)
- `Mat4.isRigid`: whether a matrix keeps distances (orthonormal linear part, affine)
- `Box3D.fromPositionArray` (interleaved xyz), `Box3D.intersect`, `Box3D.isEmpty`
- [Breaking] `Cage.vertices` and the fan and strip vertices of `MeshBuilder` are `Float32Array`, see the
  [migration notes](migration.md)
- `Vec3.fromFloat32Array` and `Vec3.toFloat32Array`: `fromArray` / `toArray` restricted to Float32Array, for hot loops
  (the generic ones are megamorphic app-wide: 2x slower per element); mesh fans, strips and cages use them
- Child units (components, selections, focus) restrict their root unit's intra-unit bonds when those exist instead of
  computing them; the edges equal a recompute's, in the order of the root's, and bonds the root carried over from
  another frame (`remapModel`) carry over to the child. 1tup 2×2×2 (186k atoms): every second atom of the 416 units 78 →
  1.8 ms; of the 288 units in 9 symmetry groups 2.7 → 0.1 ms; as one unit, 2000 one-residue children 62 → 5.5 ms, every
  second atom 86 → 1.7 ms, the first half 111 → 2.6 ms
- [Breaking] `unit.props` is read-only; `unit.parent` is the root unit a child was made from. `remapModel` drops a
  unit's rings and resonance together with its bonds, so they are recomputed from the new bonds

### Large unshared structures

Measured on 1tup copied into one model (`tests/src/pipeline`, PR #1997): 1.1M atoms and 2,496 units (`flat-192`),

5M atoms and 11,232 units (`flat-864`).

- Intra-unit bonds are about 1.4× faster: distance bonds query 3.1 Å (above every bond threshold) instead of 4 Å, and
  dictionary bonds come from the residue's atoms. 5M atoms 5.2 → 3.7 s, 1M atoms 1.1 → 0.76 s; the bonds are the same,
  their edge order may change (#2007)
- Models derived from `entity_poly_seq` without `pdbx_unobs_or_zero_occ_residues` key missing residues per residue, not
  per atom: model creation at 5M atoms allocates 2.7 → 2.1 GB, 2.7 → 2.4 s (#2007)
- Geometry builders trim buffers their size estimate overshot (`ChunkedArray.compactTrimmed`), and meshes reserve 2
  triangles per vertex instead of 3. At 1M atoms the gaussian surface retains 325 → 203 MB, cartoon 381 → 351 MB (#2007)
- `CylindersBuilder.create` and `LinesBuilder.create` read `initialCount` and `chunkSize` as cylinders and lines (they
  counted vertices, 6 and 4 per item, while callers passed items): ball-and-stick bonds allocate their buffers once
  instead of twice (#2007)

### Faster model building, queries and properties

- Structure unions (a Sequence selection to one structure: components from expressions, loci of selections, the targets
  of `within`, `intersectBy`, `exceptBy` and `isConnectedTo`; all-singleton results of `pick`, `within` and the
  PyMOL/VMD `around`) merge each unit once instead of once per input: linear in a unit's size, not quadratic. Same
  structures (units, element sets, symmetry groups). big-bcif (1tup 2×2×2 as one model: 186k atoms, 416 units): residues
  37 → 4–6 ms, every atom as a singleton ~300 → 15–19 ms, `within(all, all, 1 Å)` 700–835 → 240–280 ms; singletons in
  one 186k-atom unit (MD and PDB files without chain ids): 10k 103 → 0.8 ms, 100k 8.5 s → 9–14 ms; 100 overlapping
  halves of that unit 16 → 9 ms (#2018)
- Carbohydrate links within a chain come from one bond search per sugar ring instead of one per pair of rings: same
  links in the same order. Hexoses in one chain: 1330 sugars 312 → 6.5 ms, 5320 sugars 5.0 s → 41 ms (#2018)
- The inter-unit contacts loop takes the features of a unit near its partner from the unit's feature grid instead of
  transforming every feature for every unit pair; contacts and their order are unchanged. 1tup 2×2×2 cell blocks (186k
  atoms, 288 units): loop 333 → 316 ms; as one model of 416 units: 330 → 318 ms
- Shrake-Rupley accessible surface area no longer allocates per atom (typed neighbour buffers, no sort, last occluder
  first); the areas are unchanged. 186k atoms: 2.9 s → 1.7 s, 5.6 GB → 11 MB allocated; 7qpd (11.5k atoms): 2× faster
  (#1986)
- One Needleman–Wunsch: `@molstar/core/algorithms/sequence/needleman-wunsch` (`globalAlign`, affine gaps over integer
  codes, two rows of scores and a byte of traceback a cell). `@molstar/model`'s `align` (PDB SEQRES mapping, sequence
  superposition) runs on it with the same alignments, ties and scores as before; leading end gaps and gap ties are
  options of the DP. 3000 residues: `align` 210 ms / 1 GB peak → 48 ms / 32 MB; 10000 residues: `align` 3.1 s / 3 GB →
  0.5 s / 97 MB. PDB SEQRES: chains with the same SEQRES and observed residues align once (#2017)
- Streamlines compute volume gradients on demand: nothing is cached on the `Grid` (12 bytes a voxel before;
  `Grid.getGradients` no longer caches either). 256³: 201 MB → 0 retained, 532 → 139 ms at the default seed density (+15
  % at the maximum density) (#2017)
- `Grid.getIsosurfaceBoundingSphere` (CPU isosurface, wireframe and dots) scans in memory order and caches the last iso
  value: 256³ 33–122 → 1–9 ms (#2017)
- Multi-model mmCIF/BCIF: an in-order model reads its typed `atom_site` columns in place instead of copying them.
  multi50.bcif (7qpd × 50): 131 → 120 ms, 35 MB less allocated, 66 → 29 MB retained (#2017)
- `guessElementSymbolString` (GRO, PSF, TOP, MOL2, CIF-core) without a regex: 2M atoms 83 → 31 ms (#2017)
- `IndexPairBonds` edge props in typed arrays: −28 MB per 1M bonds (#2017)
- Struct_conn partners are looked up in their asym's entity only: 10k rows over 100 entities 38 → 5 ms (#2017)
- IHM: model group names from one pass (5000 models 66 → 0.7 ms); the residue source index skips its sort when residues
  are in order (#2017)
- CIF: a database with aliases (CIF core, RELION STAR) flattens its frame once instead of once per table (12 tables for
  CIF core)
- Chain-id, entity-id and operator-hkl color themes cache their serial maps on the structure: the themes of every
  representation of a structure share them, and operator-hkl's params getter no longer recomputes the map
- `StructureElement.Stats` and `StructureElement.Loci.extendToRadius` reuse their maps between calls
- `VdwRadiusOfNumber`: the vdW radius by atomic number (`AtomicHierarchy.derived.atom.atomicNumber`), a table lookup;
  the physical size theme, `Model.getAtomicRadii` and units' radii use it instead of a lookup of the element symbol per
  atom (PetWorld's targets, 3.7 M atoms: the size lookup 157 → about 65 ms).
- `VdwRadius` gives the default radius for the elements without one in its table (110 to 118, Ds to Og), not
  `undefined`.
- Loading a mesoscale particle file in the Viewer (WebGPU; parse, build, first full frame): PetWorld (`postsynstubby_2`,
  517k particles over 3.7 M target atoms) 3.0–3.7 s → about 2.0 s, MG_1184 cellpack (2.1 M particles, 2.9 M target
  atoms) 5.1–5.7 s → about 3.1 s.
- BinaryCIF models of millions of atoms 1.6–1.75× faster to build: the element symbols kept a dictionary (not a string
  per atom), the atomic numbers once per element, a residue's trace and direction atoms found by their name's dictionary
  index.
- MmCIF particle lists 1.4–2.1× faster: the operators read as whole columns, operator expressions parsed to operator
  indices (a range is not a string per id), a chain's lookups once per chain, the atom rows read once.
- The bounding sphere of 1000 or more instances is the sphere around their box (center and largest distance), for every
  renderable: as tight or tighter than before (a crystal lattice of 3PQR 8% smaller, the 1M4X capsid 1%), many times
  cheaper (MG_1184: 616 → about 60 ms).
- Instance transforms of millions of instances 2.3× faster to set up (the reflection test and the instance grid without
  calls per instance, no copies before the grid; `createTransform` takes `adopt` to keep a new array).
- GPU culling's sync at the commit about 2× faster (934 → 455 ms on MG_1184): the instance copy reads the instances from
  the identity region it writes, not from a packed copy of them (80 bytes an instance less to upload and hold).
- Structure targets' spheres: the serial index of an element without a search, the sizes written unit by unit, the level
  of detail order in one pass.

### Fixes

- Highlighting and selecting cross-link restraints works: `CrossLinkRestraint.isLoci` tested the tag of interactions
- `Bond.areLocationsEqual` compares structures, not their labels, and `Bond.remapLoci` places the remapped bonds on the
  new structure (they kept the old one)
- `Model.getInvertedAtomSourceIndex` reports `isIdentity` for file-ordered models (it was always `false`)
- `findBonds` clears the covalent flag of metal bonds from the component dictionary instead of toggling it (the same
  result for dictionary bonds, which are always covalent); `StructureSequence.fromAtomicHierarchy` loses a loop that
  never ran (an entity's sequence stays its first chain's)
- The empty module `@molstar/model/model/sequence/alignment` is removed; alignment is `model/sequence/alignment/*`
- [5.x] Fix a CIF core file's space group `P-1` without its number read as `P 1` (the inversion lost) (thanks @Addey34)
- Fix: a visibility (or other state) flag set while a state builder is outstanding (made but not yet committed, or a
  commit waiting in the queue) is no longer lost from the state tree: saved sessions, undo and `setSnapshot` keep it. A
  builder can also be edited again after `getTree()` (it threw `Could not find node`) (#1989)
- Fix: models 2..N of a multi-model mmCIF or PDB file have their assemblies, spacegroup and symmetry mates again, and
  explicit bonds from `_molstar_bond_site` (the dynamic format properties of every model after the first one asked were
  `undefined`); each model reads only its own rows of `_molstar_bond_site` (#1989)
- Fix: attaching a dynamic custom model property (e.g. the RCSB validation report) to one model of a multi-model file no
  longer disposes the assets of the same property on the other models (#1989)
- Fix: accessible surface area values (the color theme, `is-buried` and `is-accessible`) are right on assemblies,
  symmetry mates and multi-model structures; many atoms read another atom's value (#1989)
- Fix the symmetry mates of a structure whose units carry an operator (a moved structure, an assembly): the centre was
  tested in the wrong frame
- Fix `Loci.toExpression` merging the elements of different models of a trajectory structure (shared operator names)
- Fix a hang of the loci stats on units with the `Partitioned` trait
- Fix `StructureSubsetBuilder.getStructureDeduplicate` giving every unit the last unit's elements
- Fix MolScript dropping the first object-form argument of `ring-fingerprint`
- Fix the DSSP backbone H-bond graph storing its energies in input order instead of edge-slot order
- Performance: volume readers (CCP4, DX, Cube, DSN6) compute min, max, mean and rms in one pass. 256³: 47 → 20 ms
- Performance: segmentation volumes bound their sets in memory order (160³: 61 → 30 ms); the CCP4 writer reads rows by
  strides (256³: 41 → 27 ms, x slowest 381 → 174 ms)
- Performance: the PDB unobserved-residue scan keys residues, not atoms (100k atoms: 8.1 → 4.1 ms); kinemage points
  share their master tag arrays (232 → 124 B per point)
- Performance: inter-unit distance bonds are searched at the largest pairing threshold (2.95 Å), not 4 Å. 1.1M atoms:
  136 → 107 ms
- Performance: the per-model cache of intra-unit bonds by element set keeps the 64 sets used last (2000 sets: 98 → 3 MB
  retained)
- Performance: H-bond geometry checks allocate nothing per candidate (186k atoms: 354 → 286 MB collected during the
  computation)

### Fixes and performance from the perf audits (structures, volumes, interactions; some graphics and plugin)

- Model: a polymer residue without a backbone atom (a 5' nucleotide without P, as in 1tup) no longer reads coordinates
  at index −1 while its ranges are built. That read made V8's `Vec3` arrays generic for the rest of the session. 1tup
  ×32 (186k atoms): molecular surface 1.52–1.57 → 0.21–0.25 GB allocated per build, unit boundaries 50–56 → 16–33 MB
  (#2025)
- Graphics: interactions impostors size their buffers once, by cylinders. The count was multiplied by six twice, so the
  first chunk was six times too large and was then copied. `repr:interactions` allocation: 1tup ×32 148–163 → 76–89 MB,
  asm-192 275–292 → 72–81 MB; asm-192 build 429–505 → 268–290 ms (#2025)
- Model: contacts are tested only for the feature type pairs a tester accepts (`ContactTester.acceptsTypes`, optional),
  and each feature is queried only as far as its type's partners need. Contacts are the same, in the same order.
  Interactions: 1tup ×32 0.71–0.73 → 0.41–0.54 s, asm-192 2.3–2.7 → 1.1–1.5 s (#2025)
- Model: a moved structure (`Structure.transform`: superposition, a structure move) and its components restrict the
  root's inter-unit bonds instead of computing their own at every move (the test is the new
  `SymmetryOperator.rigidMotionTest`). If the root has none yet, it computes them once. asm-192: 320–730 → 0.6–1.8 ms
  for the moved structure, 310–540 → 17–38 ms for its polymer component (#2025)
- State: a builder commit that removes several nodes (or one with dependents) is diffed from its edits, not from both
  whole trees. Re-applying a representation preset to 500 structures: 4.1–15.1 → 0.5–0.7 s, 3.1 → 0.4 GB allocated
  (#2025)
- Fix molecular surfaces of large structures at coarse resolution computing for seconds without a progress update or an
  abort check (res 8: 1 chunk per pass → 1 per 903 atoms)
- Fix `PeriodicBox.minimumImage` giving a farther image in skewed boxes (rhombic dodecahedron, L = 10, d = (0, 0, 4.5):
  7.52 → 4.5 Å), which put a chain of a centred complex at a wrong image
- Performance: MessagePack `bin` values are copied natively (`decodeMsgPack` of a 32 MB BinaryCIF: 14 → 2 ms)
- Performance: builders keep their optimized code across major GCs (`anchorMap` in `core/util/map-anchor`; 7qpd cartoon
  alloc 72 → 35 MB, gaussian surface 84 → 73 MB)
- Performance: a recolor or alpha change of a merged representation skips the merge check (7qpd: 7/7 → 0 members)
- Performance: the `.cif` variant sniff reads a plain mmCIF 3 times instead of 5 (124 MB: 237 → 143 ms)
- Performance: a normalized value palette finds its range without strings (1.1M values: 360 → 8 ms, 310 → 60 MB)
- Performance: `getAtomicPolymerElements` drops an always-true test per residue (flat-32: ~1.5 → ~0.8 ms)
- Periodic frames made whole are cached per topology and let go with it (100k atoms: 82 → 9 MB kept after the trajectory
  is dropped)
- Fix: gzip files with an extra field (`FLG.FEXTRA`: single BGZF blocks, some archivers) open; the field's 2-byte length
  was not skipped
- Fix: the interactions extension no longer throws with weak hydrogen bonds on (the weak-H-bond refiner read the
  intra-unit contacts it skips)
- Fix: accessible surface area, its color theme and `is-buried`/`is-accessible` work on structures with coarse units
  (IHM, 8zzh): coarse elements have no value; ASA is offered only for structures with atomic units
- Fix: the label representation works on coarse units: coarse chains are labelled by their asym id, residue and atom
  labels skip coarse units
- Fix: the static components of a moved or superposed structure stay where the structure is during trajectory playback
  (a whole unit took the untransformed root's unit on every frame)
- Fix: visuals made after a representation was moved (a new group, or a GPU/CPU or backend switch) get its transform;
  they stayed at the identity
- Fix: volume-value and other trilinear reads of a periodic map (MTZ, structure factors, a whole-cell CCP4) read the
  periodic image for positions outside the cell, not the wrong voxel or NaN
- Fix: volume-value with `isRelative` colors by the value relative to mean and sigma over the whole palette; a custom
  domain is in sigma units too; direct volume rendering places the domain right
- Fix: frames of a coordinate trajectory (XTC, DCD, ... over an SDF, MOL, MOL2, CIF core or LAMMPS model) keep the
  model's explicit bonds and bond orders
- Fix: the entity-source color theme works when a non-polymer entity comes before a polymer one, or a source row names a
  ligand
- Performance: the interactions size slider updates a uniform instead of rebuilding the impostor geometry, and the first
  update after building interactions no longer rebuilds them. 1tup ×32: size step 44–46 → 2–3.5 ms, first update 51–52 →
  5 ms
- Performance: structure boundaries no longer copy the extrema of every moved unit. asm-192 5.5–5.7 → 4.2 ms and 33 →
  1.5 MB allocated; asm-864 29 → 19 ms and 144 → 0.3 MB
- Performance: `Column.view` (sorted `atom_site`) gathers each column kind in its own loop (`arrayPickIndices`). Model
  stage 1.1M atoms: 411–417 → 382–387 ms, 437 → 373 MB allocated
- Fix: volume and particle representations keep their state (visibility, alpha, overpaint, transparency, clipping,
  transform) on a new render object: each streamed volume box, new data that is not equivalent, a recreated visual
- Fix: segmentation surfaces touching a face of the grid close at the face; reads past it wrapped into the next row and
  added geometry outside the grid
- Fix: ellipsoids (anisotropic ADPs) for every atom: the last atom and atom ids that do not start near 0 had none, and
  model 2 onwards showed model 1's (where atom ids are unique over the models)
- Fix: a palette set with offsets (volume-value) has a color everywhere; integer offsets and the part after the last
  stop were black
- Fix: the external-structure color theme colors from the nearest atom, and blob surfaces assign atoms to the nearest
  centroid (`approxNearest` gave the nearest last while callers read the first)
- Fix: ionic interactions no longer take a ligand's nitrogens (an amide N) for negative charges
- Fix: PDB `CONECT` bonds listed on the higher-serial atom only are read; a triple bond is written as `trip` and reads
  back as a triple bond
- Fix: resolving an asset that fails to read (an HTML error page as JSON, a corrupt file) no longer keeps it held
- Fix: `applyOrUpdateTagged` with new params and extra tags sets the tags too
- Fix: the picking granularity select lists residue, chain, entity, model and operator as plain options, not under 'With
  Symmetry'
- Fix: mirrored aromatic bonds as dashed mesh cylinders keep their top caps with an odd dash count and no stub
- Performance: impostor cylinders (ball-and-stick, backbone, interactions) are written into the buffers directly.
  Ball-and-stick of 1.12M atoms: 2.32–2.45 → 2.14–2.25 s, 2.0 → 1.2 GB allocated
- Performance: the molecular surface's torus pass runs on scalars (the same field). 186k atoms: 6.42 → 6.10 s
- Fix: state selections `subtree()` and `children()` skip nodes without a cell (below a Null or failed node); chained
  filters threw
- Fix: `StateSelection.findTagInSubtree` returns the first match in pre-order and stops there; it returned the last
  match after walking the whole tree
- Fix: `Bundle.toStructure` maps each copy of a unit through its own elements: a bundle on a child structure whose
  copies hold different atoms took one copy whole
- Fix: MolScript `include-surroundings` with `atom-radius` finds small units (ions, waters, ligands) within the radii's
  reach
- Fix: the out-of-plane H-bond check also runs when the only heavy neighbour is the first atom of its unit
- Fix: water bridges stay within a model; an ensemble shown as all models bridged one model's atoms through another's
  water
- Fix: impostor double, triple and aromatic bonds follow a size theme change; their offsets kept the old size
- Fix: CPU color smoothing (no graphics context, headless capture) colors vertices on grid planes; they were black
- Fix: molecular surfaces and CPU gaussian densities yield and can be aborted for small radii (a size factor below ~0.55
  ran the whole structure in one chunk)
- Fix: a nested MolScript `pick` keeps the outer query's current structure
- Performance: particle-hierarchy and particle-entity colors index the particles once per list. 10M particles, a theme
  update: 0.97–1.12 s → 11 ms and 0.23–0.35 s → 0.1 ms
- Performance: the focus representation updates its selections without a mutative walk of the new params and its console
  warning per update
- Performance: the unit molecular surface uses arrays of the unit's size; they were sized to the model per unit. 1.12M
  atoms in 2,496 units: position prep 122 → 38 ms, 8.1 GB → 31 MB allocated per build
- Fix: `Structure.entityIndices` of coarse units reads their own chains: a coarse-only structure (IHM) had no entities,
  and its mmCIF export wrote empty `_entity` / `_entity_poly`
- Fix: coarse sequences made from sphere ranges (no `_entity_poly_seq`) start at the first seq id and keep the chain's
  last element; they were off by one
- Fix: MOL2 bonds name their atoms by id, so files whose atom ids are not 1..N in file order bond the right atoms; a
  bond to an id no atom has is dropped
- Fix: a segmentation volume with a voxel label in no set loads; it threw
- Fix: accessible surface area reaches the neighbours of atoms with radii above the standard ones (Se, metal ions);
  areas next to them were overestimated
- Fix: custom shapes with group ids at or above their item count map their groups (focus and loci bounds)
- Fix: isosurface wireframes of more than 16.7M vertices join the right vertices
- Fix: views, windows and array copies of a masked BinaryCIF number column read missing rows as 0 (an encoder that does
  not zero masked slots gave garbage `label_seq_id` or formal charges in sorted models)
- Fix: segment highlight and selection over a whole segmentation (slice, direct volume) mark the instance the loci names
  and each element's own segments
- Fix: the plugin log keeps its last 1000 entries; it grew by every transform's timing line for the whole session
- Performance: interaction features are reused when only contact params change (a distance slider). 186k atoms: a
  recompute 284–299 → 236–244 ms, and no ~4 MB kept per change
- Performance: gzip files decode with the platform's gzip decoder, without a CRC-32 pass in JS. 100 MB of mmCIF: 334–346
  → 129–135 ms
- Performance: the volume-segment color theme looks segments up in a map. 50k segments, a recolor: 470 → 5 ms
- Fix: long parses (text CIF, CSV, Cube, DX, MOL2, PSF) yield and report progress at about the update rate; the gaps
  between yields reached ~2× the rate, and several times it when the parse rate changed
- Fix: a kinemage that re-opens a `@group` gives that group's lists its own masters, not the previous group's
- Fix: on a device without `fragDepth` (WebGL1 without EXT_frag_depth) the mesh fallback of spheres, bonds, backbone,
  nucleotide, interactions, particle and volume-dot visuals is kept; it was destroyed and rebuilt at every update (a
  recolor of 186k-atom interactions: 0.4–1 s)
- Fix: water bridges with `includeParent` follow the child by `parentDisplay`, as the other interactions do; every
  bridge of the whole structure was drawn
- Fix: overlapping attaches of a structure property with the same params compute once (a selection query during an
  ASA-colored build computed ASA twice: 0.9 s at 186k atoms)
- Performance: interaction feature grids get an exact box without the 98-direction boundary, and a tester's subset is
  made once per type set. 186k atoms: interactions 389–401 → 351–357 ms; the grids of a computation 89–92 → 21 ms
- Performance: water and ion units read their struct_conn partners once for the inter-unit bonds. 1.1M atoms:
  bonds-inter 173–180 → 151–158 ms
- Performance: polymer and other chain-level component queries take whole units without copying their elements. 1.1M
  atoms: 4.8 → 1.7 ms, 31 → 2 MB allocated
- Performance: a component of whole units shares the parent's inter-unit bond lists. 7776 units, 95k edges: 25 → 14 ms,
  76 → 43 MB allocated
- Performance: model building buckets atoms reading each key once (sortAtomSite). 1.1M atoms: 45–49 → 32–33 ms
- Performance: clipping and wiggle layers skip the visuals a change does not reach (a cut). 1344 visuals: one texture
  update per reached visual instead of 1344 per change

## Graphics

### WebGPU and the graphics backends

- WebGPU backend next to WebGL1/2: all representations, transparency modes, postprocessing, picking and illumination;
  Gaussian surfaces, isosurfaces, color smoothing and other GPU paths as compute shaders (indirect draws, no readback of
  the vertex count); context loss restored in place on both backends
- Graphics backend switching at runtime, keeping the scene (render objects, markers, camera, props):
  `Canvas3DContext.setBackend` (a new canvas element takes the place of the old one), `Canvas3D.contextChanged`,
  `Representation.setGraphics`; in the plugin `PluginContext.setGraphicsBackends` and a Graphics Backend setting in the
  viewport settings (advanced) where it was created with more than one backend
- [Breaking] `Canvas3D.identify` returns `'pending'` while pick data is still being read (WebGPU reads it
  asynchronously), instead of the `undefined` of "nothing found"; `canvas3d.asyncIdentify(target)?.wait()` resolves with
  the pick data on every backend, see the [migration notes](migration.md)
- [Breaking] Rendering code uses a backend-neutral `GraphicsContext` (`canvas3d.graphics`); `Canvas3D.webgl` and
  `Canvas3DContext.webgl` are removed, see the [migration notes](migration.md) for the other changes
- [Breaking] Fewer shader programs: the color and size types read by index share one program each, the grid color types
  another, and the instance granularity selects the marker and layer data's index at runtime (the object uniform
  `uInstanceGranularity`), so changing it compiles nothing; custom renderables and shaders follow, see the
  [migration notes](migration.md)
- Gaussian surfaces on WebGPU choose the GPU or the CPU by their size instead of the resolution: large structures are
  computed on the GPU at coarse resolutions too (on an integrated GPU 30k atoms at 2 Å in 11 ms instead of 30 ms), small
  ones on the CPU, where they are faster; WebGL keeps the resolution cutoff
- Fix images and direct volumes with instance granularity: markers were read per group instance, and direct volumes
  ignored overpaint
- The plugin default (`PluginConfig.General.GraphicsBackends` unset) follows the Viewer: WebGPU where the adapter has
  the features WebGL2 has, else WebGL2, then WebGL1 (`@molstar/graphics/gl/backends/default` is the `all` set; replaces
  "The plugin and library default stays WebGL"). Builds with one backend alias the default to
  `@molstar/graphics/gl/backends/webgl` or `@molstar/graphics/gl/backends/webgpu`
- [Breaking] WebGL1 preferences are removed: `PluginConfig.General.PreferWebGl1` (replaces "still selects WebGL1 when
  set"; list only its backend, `PluginConfig.General.GraphicsBackends: [WebGLBackend]`), `Canvas3DContext.Attribs`'
  `preferWebGl1`
- [Breaking] `PluginFeatureDetection.preferWebGl1` is removed: iOS and Safari 15.1–15.3 no longer default to WebGL1
  (WebGL2 works there in current versions)
- WebGPU: GPU surfaces are drawn directly once their vertex count is read back, indirectly only until then. Indirect
  draws cost far more GPU time in Chrome: 3j3q (1356 Gaussian surfaces) renders and hovers at 25 ms a frame instead of
  105–540 ms, as fast as on WebGL
- WebGPU: passes are replayed from render bundles by default (`RendererProps.drawLists`), objects changing every frame
  (a hover, a recolor, a rotation) drawn directly. 1000 separate units: 2.4 → 0.6 ms a frame still, hover and rotation
  33-66% faster; merged objects, small scenes and PetWorld unchanged
- [Breaking] `Representation.State.alphaFactor`, `Visual.setAlphaFactor` and `RenderableState.alphaFactor` are removed;
  `uAlpha` is the representation's alpha, set with it (not per draw).

### The frame: effects, passes, tiled images and outside targets

- [Breaking] The passes take where the finished image goes from `RenderContext.output` (the drawing buffer, a target, or
  none) instead of a `toDrawingBuffer` argument; `GraphicsContext` implementations add `wrapTarget`.
- `GraphicsContext.wrapTarget` makes a render target over a target from outside: a `GPUTexture` of the device, or on
  WebGL a texture or framebuffer of the context (its size given). `readRenderTarget` reads it.
- `Canvas3D.setOutput` draws frames into such a target instead of the drawing buffer, marking and its hover redraws
  included; the same bytes as the drawing buffer gets.
- `Canvas3D.products`: what the last frame drew (the image before marking, the opaque and transparent depths, SSAO) with
  encodings, frame and storage generation; `Canvas3D.productsChanged` when they are other textures or storage than
  before (resized, released, other props). `DrawPass.plan`/`render` and `IlluminationPass.plan`/`render` return them.
- [Breaking] The output chain's effects are modules: `ScreenEffect` descriptors run in stage order by an `EffectChain`
  (`canvas3d/effects/`); DOF, antialiasing (FXAA, SMAA) and sharpening (CAS) are the first, `AntialiasingPass` is gone
  (`DrawPass.chain`); SSAO, outline, shadow and bloom are drawn by compose producers (`PostprocessingPass.producers`).
  Props unchanged.
- `Canvas3DContext.fromGraphicsWithoutCanvas`: a context without a canvas or input, as the headless renderer's, for a
  host that draws Mol\*'s frames into its own targets.
- Images and video frames are divided by alpha and flipped on the GPU, and read without a copy: the division only where
  the background is transparent, the CPU's `divideByAlpha` skips opaque pixels. The video export encodes a `VideoFrame`
  made from the bytes read, without Mediabunny's two copies. A 1080p frame at the default settings: 51.3 → 18.1 ms on
  WebGL2, 45.3 → 20.0 ms on WebGPU (RTX 4070 Ti). Transparent images round instead of truncating (at most 2 levels apart
  in semi-transparent pixels).
- [5.x] Side-by-side stereo: FXAA, SMAA, CAS, bloom, DOF and the outline pass read only their eye's half, no bleed along
  the seam between the eyes; the compose's widening of thick outlines too, and spherical DOF focuses each eye by its own
  coordinates.
- Under multi-sampling (images, video, the live view's temporal samples), sharpening (CAS) and depth of field run once
  on the averaged image instead of on every sample: crisper edges, one pass a frame. DOF stays per sample while
  something is drawn over the image after it, which would otherwise lose its antialiasing: the corner axes (on by
  default, so DOF is per sample in the default viewer), the scale line, the helpers' overlay (gizmos) or a host's
  `'afterScene'` layer. `ScreenEffect.phase` (`'output'`) marks such effects; `RenderContext.phase` tells the draw pass
  it draws a sample.
- `GraphicsContext.beginFrame`/`endFrame`: a frame scope; on WebGPU a host's `GPUCommandEncoder` the frame records into,
  submitted by the host (reads started in the frame map after it, awaited reads throw inside it).
- `Canvas3D.frameStarted`/`frameDrawn`: an event per frame drawn, marking's redraws included, with its views' cameras
  (per eye, without jitter, the clip planes as fitted) and products. `wantsFrames` and `accumulation` tell a host
  driving the loop whether to keep ticking; `isIdle` holds under `manualDraw` too; `renderView` draws a frame now.
  `queryIds`/`queryDepth`: the ids and view depths at many points from one pick read, to hide labels behind the
  molecule. `Camera.setFixedClip` fixes the near and far planes.
- Composition with a host's own WebGL or WebGPU code, platform types only (`createCanvas3DComposition`): its draws at
  points of the frame (after the opaque pass, after the image stage, before marking, after the frame), depth-tested
  against Mol\*'s and seen through its transparency, on the shared context or device with documented state; frames into
  the host's textures; the products as raw textures; `transfer()` of the frame as an `ImageBitmap`. `Canvas3D.layers`
  holds the callbacks.
- [Breaking] `GraphicsContext` implementations add `hostDraw`, `invalidateState`, `rawTexture`, `getCanvas`,
  `depthRangeConversion`, `beginFrame` and `endFrame` (and optionally `createCanvasOutput`).
- Video export: an "Antialiasing samples" setting (the multi-sample level of each frame) and `encodeVideoAnimation`'s
  `sampleLevel`; by default level 2 (4 samples a frame, `DefaultVideoSampleLevel`), below a screenshot's 16: smooth
  edges on a frame seen for a moment, the render about half the cost. An "Encoding mode" setting (quality, as before, or
  realtime). Hardware acceleration "Automatic" (the default) now uses a hardware encoder where the device has one for
  the codec, else lets the encoder choose: about 3 ms a 1080p frame faster where measured, the same file; the former
  automatic is "No preference". While a video exports, the progress says about how long is left. The export takes a
  codec: automatic (the format's first the browser can encode, as before) or H.264, VP8, VP9, H.265 or AV1, refused when
  the format cannot hold it or the browser cannot encode it at the size and frame rate.
- Video export on WebGPU without a readback: each frame drawn into a canvas on the GPU device and handed to the encoder
  as a `VideoFrame` (`ImagePass.getVideoFrame`, `GraphicsContext.createCanvasOutput`, the backend session's
  `addVideoFrame`); opaque frames (a transparent background is read back as before), a part of the frame rendered by the
  camera at its size. A 1080p frame 21.1 → 18.0 ms at the default settings (RTX 4070 Ti); WebGL reads back as before.
- Docs: driving the canvas from a host (its loop, the frame events, HTML over the canvas, depth queries) and composition
  with a host renderer (the layer points, the hand-over state, depth, outputs, products), with `examples/canvas-host`:
  labels kept over the canvas, and a plane drawn into the frame by a host's own WebGL or WebGPU code.
- Post-processing effects and compose producers (outlines, shadows, bloom, DOF, sharpening, FXAA or SMAA) and the
  optional passes (illumination, WBOIT, DPOIT, the volume pass, the clip ghost, multi-sample's compose) are made when
  first drawn, not with the canvas: on WebGL 18 programs linked at creation with the default settings instead of 34,
  Canvas3D creation about 840 ms instead of 1,170-1,500 (Chrome, a cold shader cache).
- Several canvases on one context (`Canvas3D.create` on a shared `Canvas3DContext`) accumulate apart: temporal
  multi-sampling, illumination, hover redraws and picks of one no longer read or overwrite another's.
- [Breaking] Each canvas has its own list of post-processing effects (`Canvas3D.effects`, given to `Canvas3D.create` as
  `options.effects`): effects are added, removed or replaced at runtime, and an effect not listed is not drawn, its
  settings kept and applied once it is listed. Canvases sharing a context share the effects' instances and programs.
- [Breaking] A plugin's effects come from its registry entries (`canvas3d.effects`; `DefaultEffects` in the default
  registry): a spec lists the effects its canvas draws, a behavior registers more at runtime, and the settings panels
  show only those listed. Specs composing their own registry add `DefaultEffects` to keep the built-in ones.
- [Breaking] The optional passes (WBOIT, DPOIT, the volume pass, the clip ghost, illumination, multi-sampling) are
  composed by the app: a context's set (`Canvas3DContext.Attribs.passes`), a plugin's from its registry entries
  (`canvas3d.passes`; `DefaultPasses` in the default registry). Each absent one falls back as an unsupported one does
  (blended transparency, volumes at full resolution, no clip ghost, illumination and multi-sampling not drawn, their
  settings kept); one registered later is drawn from then on.
- [Breaking] A viewer composing no effect and no optional pass bundles none of their code or shaders (the slim plugin
  3,948 → 3,646 KB); a build of one backend has the effects' and passes' shaders of that backend only. A canvas or
  context made directly draws the effects and passes it is given: `DefaultCanvasEffects` and `DefaultPasses` for the
  built-in ones.
- A host composes a view's frame of the draw pass's parts (`planFrame`, `planScene`, `planHelpers`, `planOutput`,
  `planAfterChain`, `presentMarking`) with `Canvas3D.renderView({ plan })`; the default frame is written on them. Docs:
  several views drawn into textures in one frame scope, and a frame composed of the parts.
- Screen effects written outside Mol\*: `@molstar/screen-effects-extension` with chromatic aberration (a canvas lists
  `ChromaticAberrationEffect`, a plugin the entry `ChromaticAberration` or `ScreenEffects`); `gl/extend` gives the
  chunks of a full-screen pass for both backends; `effectProps` and `getEffectValue` set and read the value of an effect
  not built in. Docs: writing a screen effect.
- Camera motion blur in the screen-effects extension (`MotionBlurEffect`, entry `MotionBlur`): the image blurred along
  the camera's motion since the last frame, reprojected from depth. Effects read their view's frames (`EffectIO.view`:
  the last frame's view-projection and time, `requestFrame`) and, through `gl/extend/webgl`, the scene depth.
- Colour grading in the screen-effects extension (`ColorGradingEffect`, entry `ColorGrading`, in `ScreenEffects`):
  exposure, contrast, saturation and gamma of the image, in the colour group after a tone mapping; not drawn at its
  defaults. A vignette (`VignetteEffect`, entry `Vignette`): the edges toward a colour, round in each view's rectangle
  (a stereo eye its own), a transparent background's alpha kept. A colour vision simulation (`ColorVisionEffect`, entry
  `ColorVision`): protan, deutan and tritan by severity, from the anomalous trichromacies to the dichromacies (Machado
  et al. 2009's matrices, linear between their tabulated severities), and achromatopsia, last of all, for checking a
  figure's colours; presets by prevalence (deuteranomaly first, and the default). Smooth gradients without banding: the
  output step dithers where it writes 8 bits (about a level, none at black or white, fixed in screen space), and the
  gradient backgrounds share its dither where drawn in 8 bits. Pixelate (`PixelateEffect`, entry `Pixelate`): the image
  in square blocks (`blockSize` in heights of the image, each the average across it, laid from the view's center, a
  stereo eye its own), optionally few colour levels per channel.
- Bloom reaches as far as the image asks: a dual-filter chain (down by halves to a level of about 4 texels high, at most
  7 levels, the first Karis-weighted against flicker; up by a tent, each level added) instead of five Gaussian levels at
  fixed sizes; `reach` (how far the glow reaches in heights of the image, default 0.035; before `radius`, whose saved
  values are dropped) sets the levels used and the tent's spread, up to about a quarter of the image; the luminosity
  threshold has a soft knee (`knee`), `strength` goes to 5. Its targets are half-float where the context renders into
  and filters them, so a wide, faint halo does not band.
- Glow light (`glowLight` in the post-processing settings, off by default): emissive objects light the geometry near
  them, falling off with the distance in the scene (`radius`, in Å: the reach; `intensity` the brightness next to an
  atom-sized emitter) and tinted by their colour, e.g. a ligand's glow on its pocket; screen space from the emissive
  render, not shadowed, not under illumination (whose tracing lights the scene from emissive surfaces itself). Gathered
  at half the resolution and upsampled by depth (`halfResolution`, on by default), about half of SSAO's cost; bloom and
  the glow light share one emissive render of the scene. Transparent objects cast the light and receive it on their
  front surface (`transparency`, on by default), in every transparency mode.
- SMAA in Node: its lookup textures decoded in code, not by an image element, so headless rendering (screenshots, tests)
  draws SMAA where it drew no antialiasing; the browser's images unchanged.
- The antialiasing modes apart: `createAntialiasingEffect([FxaaMode])` (or `SmaaMode`) lists one, so a bundle of one
  leaves the other's code out; a value naming a mode not listed draws the listed one. `AntialiasingEffect` lists both.
- The Viewer lists the screen-effects extension's effects (chromatic aberration, camera motion blur) in its canvas
  settings, off until turned on.
- The effects' order: groups (optics, color, look, antialias, final) and classes (`after`, `before`) on the effect
  descriptors; the user's priority (`postprocessing.priority`, the settings' "Effect Order") orders what they leave
  open.
- Video export under illumination: the path-tracing iterations per frame an option of the export ("Illumination
  iterations", by default the screenshot's), for quick previews and converged final videos.
- The canvas settings show what the canvas draws: illumination, multi-sampling and the volumes' resolution not shown
  where the viewer does not compose their passes; what the device can't draw shown disabled, with the reason.
- `@molstar/graphics`: images larger than the device's render target are rendered as tiles (sub-frusta with an overlap
  for each screen-space effect's reach) by the image pass (`ImagePass.getPixels`); screenshots and headless images use
  it. Tiled backgrounds span the frame; an effect that reaches past what a tile can overlap is turned off for that
  image, with a warning.
- A tiled image (larger than the render target) draws as the whole frame does: attenuated point and line sizes, the
  shadows' fade at the frame's edges, the gradient background's dither, the LOD fade, occlusion's kernel rotation and
  the direct volumes' ray jitter follow the frame, not the tile.
- Tiles keep the frame's grids of the passes at a reduced resolution (occlusion, direct volumes, the clip ghost, bloom):
  their edges inside the frame fall on those grids.
- The reduced resolutions round down to a power of two: occlusion's `resolutionScale` (also at pixel ratio 1.5: 0.5, was
  2/3), `volumeResolutionScale` and the clip ghost's `resolution` (0.75 → 0.5), so tiling never changes the look.
- Occlusion below the full resolution samples the depth at a pixel's center, no longer between pixels.
- Bloom and depth of field render in tiled images (no longer turned off or refused); bloom's levels and reach are the
  frame's. Only an effect reaching past what a tile can overlap (and reading no context) is turned off.
- Each effect states how far it reads past a pixel (`reach` on `ScreenEffect` and `ComposeProducer`, `chainReach`): the
  tiles' overlap is the compose effects' largest reach plus the output chain's, screen effects of extensions included.
- The output step's dither (tone mapping) is the frame's in a tiled image, no longer the tile's.
- Occlusion reaching past what a tile can overlap renders in tiled images (no longer turned off): the whole frame is
  rendered once at a power-of-two fraction (`FrameContext`), and a sample past its tile reads that render's depths. An
  effect states what of its reach stays in the tile (`contextReach` on `ComposeProducer`).
- Occlusion reads a depth pyramid for its far samples: past 32 texels a sample's level by its distance (multi-scale: its
  half and quarter levels continued to coarser ones; single-scale: was the full depth at any distance), in a tiled image
  the far levels from the frame's context.
- Bloom at a large reach renders tiled images without seams: past what a tile overlaps, a first pass over the tiles
  gathers the frame's coarser levels, the tiles then render again reading them.
- Shadows reaching past what a tile can overlap render tiled images without seams: a ray past its tile reads the frame's
  context's depth.
- Images (whole or tiled) can render past the frame's edges (`ImageParams.guardBand`, off by default), so that
  occlusion, shadows, outlines, bloom, depth of field and antialiasing shade the edges by what lies just outside the
  view: `auto` as far as the effects reach, at most an eighth of the frame's longer side; occlusion and shadows reaching
  farther read the frame's context's depth there.
- Illumination renders in tiled images (no longer turned off or refused): its noise is the frame's, its rays past a tile
  read the frame's context (its depth, colour, normals and thickness), and an image traces at the quality its iteration
  sets, never adapted to the frame time (`targetFps`; the screenshot's `targetIterationTimeMs` is removed), so that
  every tile traces the same samples.
- Tiled images take fewer tiles: an effect that reads the frame's context (occlusion, shadows, illumination's rays)
  reads it past an eighth of the render target (`ImageTiles.overlapBudget`, was three eighths), so the tiles overlap
  less (e.g. occlusion close in at 16384² on targets of 4096: 25 tiles, was 144); what reads none keeps its reach up to
  three eighths, and bloom gathers its levels only past that, keeping an eighth's in the tile.
- Larger images in the viewers, so that tiled rendering is reachable: the classic viewer's custom screenshot size goes
  up to 16384 px a side (was half the device's render target). Past the device's largest render target the image renders
  in tiles; the size fields say so.
- The outlines' width, depth of field's blur and occlusion's blur are sizes in heights of the image, like bloom's reach:
  an image of any size (a preview, the canvas, a tiled export) draws the same look, where they were pixels. Outlines
  `scale` is `width` and `threshold` is `depthGap` (the least depth step outlined, so that a larger image outlines no
  smaller gaps), depth of field's `blurSize` and `blurSpread` are `blurReach`, occlusion's `blurKernelSize` is
  `blurReach`; saved values of the old params are dropped and the defaults (the old look at 1080 pixels) taken. On the
  canvas an outline gets thinner as the window gets shorter, at least a pixel wide; resizing recompiles no shader.
- The edges of what is highlighted or selected have a width in heights of the image too (marking `edgeScale` is
  `edgeWidth`, default the old 2 pixels at 1080): a larger image draws them as wide a share of it.
- Lines and points sized in pixels (without size attenuation) take the share of an image they take on the canvas: an
  export twice the canvas's height draws them twice as many pixels wide (was as many: half as thick in the image), as
  the axes and the scale line; the levels of detail by size on screen follow.
- [Breaking] Lines and points take a size unit: `lineSizeAttenuation` and `pointSizeAttenuation` are `lineSizeUnit` and
  `pointSizeUnit`, pixels (the default) or Å. A size in Å is a length in the scene, projected as everything else (the
  same share of the image on any display, in orthographic projection too), where the attenuated size was neither Å nor
  pixels. Saved attenuation flags are dropped; the measurements' line widths and particle fibers' size have defaults
  that keep their look.
- Occlusion's radius is a length in Å (`radius`, an exponent of 2, is `distance`, default 32 Å; multi-scale `baseRadius`
  is `baseDistance`, default 4 Å), on a logarithmic slider; saved sessions' and MVS files' values are converted on load.
  Depth of field's `PPM` is named `focusRange` (the depth of the sharp region, in Å; old values kept). A number param
  can ask for a logarithmic slider (`PD.Numeric`'s `scale: 'log'`), which the classic UI's sliders follow.
- While bloom or the glow light draws, or tone mapping is on, the canvas's colour images are half-float, so light
  brighter than white (an emitter's colour plus its emission, bloom, the glow light, the light traced under
  illumination) is kept until the output step; 8-bit otherwise, as before. A transparent emitter keeps its hue (an
  orange one no longer clipped to yellow) and the glow light takes the emitters' full light.
- Tone mapping is built into the canvas as its output step (`postprocessing.toneMapping`, off by default), no longer an
  effect of the screen-effects extension (`ToneMappingEffect` moved to
  `@molstar/graphics/canvas3d/effects/tone-mapping`, its params to `@molstar/graphics/canvas3d/effects/params`; the
  extension's `ToneMapping` entry removed). It maps the light kept above white (AgX, ACES, neutral), with a `white`
  setting for the light shown as white; off, it clamps at white. Depth of field and motion blur run before it, the
  colour looks, antialiasing, sharpening and grain after it on display values; per sample under multi-sampling.
- `RenderTarget.setType` and `Texture.setType`: a render target's colour switched between 8-bit and half-float in place.
- A linear colour space (`renderer.colorSpace: 'linear'`, `display` by default, switched at runtime: the programs
  compiled again once): colours decoded from sRGB where the shaders read them (themes, overpaint, palettes, images, the
  background, the renderer's and the passes' colours), lighting, fog, occlusion and blending in linear light, and
  encoded to sRGB again by the output step; half-float colour targets while on, display where the context has none. The
  light intensities are converted in linear so that the shading's contrast stays as in display (only how light mixes
  changes). Bloom is blurred in display values and added as light, so its halo is as in display on a dark background (a
  paler haze on a light one). In the classic canvas settings under Advanced; docs: Colour and light.
  `Color.toVec3Linear` (core): a colour decoded to linear light, unquantized. The helpers look the same in both spaces;
  a frame's colour product in linear light says so (`premultiplied-linear-rgba16f`, `premultiplied-linear-rgba32f`).
- An extended display range (`Canvas3DContext` prop `displayRange: 'extended'`, `standard` by default, switched at
  runtime): on an HDR screen the canvas shows light above white (emitters, bloom, the glow light) brighter than white,
  where WebGPU and the browser support it (`Canvas3DContext.displayRange` tells the range in effect; the viewer logs it
  when not available); exported images and videos stay standard. `GraphicsContext.setDisplayRange`, and the WebGPU
  context's `readDrawingBufferData` (the drawing buffer's values above 1 kept). In the classic viewer's canvas settings
  under Advanced.
- HDR images: the image export's format JPEG HDR (gain map), in the classic viewer: a JPEG of the standard image any
  viewer shows, with a gain map that shows the light above white on an HDR screen (iPhone and Android Photos, Chrome);
  its HDR headroom setting is the most light above white kept (4x by default). The export's format in the HDR light mode
  until another is picked (`lightModeImageFormat`). `ImagePass.getHdrImagePixels` (the image in the extended range, as
  floats), `@molstar/io/writer/gain-map-jpeg` (`computeGainMap`, `writeGainMapJpeg`).
- Tone mapping's operator is neutral by default (AgX before: it shifts saturated blues and yellows), and a new one,
  extended Reinhard (on luminance) for data colours: with its white at 1 the colours exactly as given, above it the
  light compressed with its hue.
- A light mode in the canvas settings (first under Lighting, in the classic viewer): Classic (as before, the default),
  Natural (linear light, neutral tone mapping) and HDR (as natural, the display range automatic); Custom where the
  colour space, tone mapping or display range are set otherwise; its description says whether HDR is on. The canvas
  context's display range takes `auto`: extended where the screen shows HDR and the browser supports it, following the
  screen. `PluginContext.setLightMode` and `lightMode`, `@molstar/graphics/canvas3d/light-mode` (`getLightMode`,
  `lightModeProps`), `Canvas3DContext.hdrScreen`.
- A background drawn by a shader: the `@molstar/shader-backgrounds-extension` (`ShaderBackground`, in the Viewer's
  canvas settings, Background section; off until turned on), a choice of presets: `sky` and `stars`, turning with the
  view; `clouds` and `waves`, animated; `spotlight`, following the pointer; and three of biology, in layers around the
  scene that move against each other as the camera orbits: inside a cell (membranes, mitochondria, drifting vesicles), a
  tissue of cells, and a blood stream (red cells, platelets and white cells after electron micrographs, tumbling, lit by
  the scene's lights). `follow` off keeps a background as seen from a fixed view whatever the camera does. An animated
  background moves on in exported videos. It is live only where its code reads the time, and draws once its program
  compiled, never holding a frame. `resolution` draws it at a fraction of the view for costly shaders. An app adds
  presets of its own (`createShaderBackgroundEffect`): a `background` function of a `BackgroundInput` (the position in
  the view, the ray through the pixel, the time, the pointer, the camera) in GLSL for WebGL and WGSL for WebGPU, its
  compile errors shown in its lines.
- Screen effects get the scene's lights (`EffectIO.light`: all key lights and the ambient, in display values) and an
  image's own time (`EffectIO.time`, `ImagePass.time`: a video's frame), and `BackgroundInput` the camera's target and
  distance and the lights (`cameraTarget`, `cameraDistance`, `lightCount`, `lightDirection`, `lightColor`,
  `ambientColor`).
- Each preset has params of its own in the settings (the sky's colours, the stars' density and twinkle, the clouds'
  scale and coverage, ...): uniforms of the same program, changed without a compile; a session keeps the preset's id and
  its values. An app's preset declares its params (numbers, colours, switches) and reads them as `i.params.<name>`.
- Presets from registry entries: `ShaderBackgroundPresets(presets)` adds an app's presets to the default ones (or
  others' entries), counted and undone with the entry, a different preset of a listed id a conflict.
- Extension kinds (`definePluginExtensionKind`, `@molstar/engine/extension-kinds`): an extension's own kind of provider
  in registry entries (`PluginRegistryEntry.kinds`), counted per plugin (`PluginContext.extensionProviders`), checked
  for conflicts with the rest of a registration and undone with it; a kind may derive an entry of its providers (e.g. an
  effect of presets), registered in the same transaction.
- A live background no longer draws the scene again: once multi-sampling or illumination converged, its frames draw the
  output effects alone over the kept image (4V6X ball-and-stick, 1280×800: 1.99 → 0.31 ms a frame), and the accumulation
  goes on instead of restarting.
- Screen effects can draw beneath the scene (`ScreenEffect.underlay`), read the pointer (`EffectView.pointer`,
  `ScreenEffect.readsPointer`), ask for frames of the output effects only (`EffectView.requestOutputFrame`, `'output'`
  frames in `Canvas3D.frameDrawn`), and tell their status and luminance for the settings (`ScreenEffect.status`,
  `luminance`).
- Programs written at runtime: `acquireRuntimeProgram` (`@molstar/graphics/gl/runtime-program`) takes a full-screen
  fragment stage per language, named by its sources' hash, shared, removed with its last use.
- [Breaking] `GraphicsContext` implementations add `getProgramStatus` (unused, compiling, ready, or the compile errors;
  a runtime program's in the lines of its source). A WebGL program that fails to link no longer draws.
- [Breaking] Multi-scale SSAO's levels are a lattice of radii, `baseDistance · 2^(k · spacing)` Å for any whole k,
  instead of a list (`levels` with a radius and a bias each): a pixel runs the radii whose size on screen lies between
  16 CSS pixels (at least 8 SSAO texels: smaller levels measure noise) and `reach` viewport heights (default 3,
  replacing `nearThreshold` and `farThreshold`), faded in and out over an octave at both ends. The occlusion no longer
  disappears when the camera is further away than the largest level allowed, and no longer jumps (in time while zooming,
  as a seam across receding surfaces) where a level started or stopped. The defaults (`baseDistance` 4 Å, `spacing` 3)
  hold the old default radii; a saved `levels` list and saved thresholds are dropped. The levels no longer depend on
  `resolutionScale` or the pixel ratio (down to 0.5 SSAO texels per CSS pixel, the default at a pixel ratio of 1), and
  reach as far relative to any viewport. An image counts the canvas's CSS pixels (by its height over the canvas's, as
  the axes and scale line do), so an export looks as the canvas whatever its size and the exporting device's pixel
  ratio.
- Multi-scale SSAO's blur follows the levels' size on screen: its taps reach 10 CSS pixels (not 0.8 Å), its depth bias
  grows on sloped surfaces, so far away the occlusion is smooth rather than grainy; its samples pick the half and
  quarter depth copies by their offset in SSAO texels (32, 64), not by a fraction of the screen (no rings where the copy
  changes; closer to full-depth sampling on SSAO targets up to about 640 texels, a little coarser on larger ones). On a
  60-copy spacefill assembly at 2560x1440 (RTX 4070 Ti) the multi-scale SSAO pass costs as before (WebGPU 0.16 ms,
  WebGL2 0.18-0.19 ms), its blur about 0.02 ms more
- [5.x] Fix an image (`ImagePass`) with multi-sampling in mode `temporal` (the default) drawing none of its samples: a
  blank or stale image; an image renders `temporal` as `on`
- Fix multi-sampling with `reuseOcclusion` (the default) reading the SSAO of the first sample shifted the wrong way
  vertically in the others, also for the shading of the marking fill

### Culling, levels of detail and memory

- Two-phase occlusion culling of objects culled on the GPU, the sphere raster included (`hiZ.twoPhase`, on by default):
  what the previous frame's pyramid left out is tested against the frame's depth so far and drawn in the same frame, so
  nothing is missing while the camera moves
- A Canvas3D frame extending past the canvas is cropped by Canvas3D, the camera projecting the part drawn; WebGPU
  viewports outside the target are clipped where the device rejects them
- Representations compile what they draw while they build; frames after an update wait for the programs they need
- Several Canvas3D instances sharing a context on WebGPU: a frame of one keeps the image of the others
- WebGPU: small opaque spheres can be drawn by compute kernels instead of impostor quads (renderer props `sphereRaster`,
  `auto` by default, and `sphereRasterRadius`, the largest radius on screen in CSS pixels, 24 by default): a visibility
  buffer of 64-bit atomics (`atomic-vec2u-min-max`) resolved in the opaque pass, for perspective views; other spheres,
  passes and devices draw impostors as before. `auto` draws the spheres of objects culled on the GPU (merged, many
  instances), where the raster was measured faster (up to 7× zoomed into large particle scenes); `on` also those of
  other objects. Objects clipped by instance or by pixel are drawn too (the caps of solid interiors as the impostors
  draw them, a clipping layer's flags per sphere), not those clipped by instance with a clipping layer
- `gpuCulling: 'auto'` also turns on from 100,000 spheres where the device has the sphere raster, which takes merged
  objects culled on the GPU only, so large structures get it by default (3J3Q as spacefill: 1.48 -> 0.61 ms; on an
  integrated GPU, with GPU culling and the raster on by hand, 61.9 -> 11.5 ms)
- Sphere impostors reaching behind the camera no longer draw a quad over the whole view: the quad of a sphere through
  the near plane is the bounds of its part beyond it (zoomed into 300k atoms as spacefill at 2560×1440: 68.6 → 45.6 ms
  on WebGPU; PetWorld zoomed 3.23 → 2.12 ms)
- A geometry of a single sphere is bounded by its size: its bounding radius could be exactly 0, by where it lies,
  culling it as a point
- Renderer prop `sphereRasterObjects` (8 by default): with `sphereRaster` `auto`, how many of the objects culled on the
  GPU for the raster only (many spheres, few instances) are culled there and drawn by the raster, the largest visible
  ones; the others are culled on the CPU and drawn as impostors (PetWorld, 150 objects, rotating: 26 -> 4.2 ms)
- `gpuCulling: 'auto'` turns on from 50,000 instances, not 20,000 (re-measured against the CPU's culling with draw lists
  replayed while the view moves)
- The sphere raster draws several chunks of spheres a workgroup (4, or 16 where they hold few spheres): the yeast cell
  whole 5.9 -> 3.5 ms, PetWorld whole 0.4 -> 0.2 ms, MG_1184 zoomed 1.71 -> 1.50 ms; and shares the pixels of its
  spheres over the workgroup's threads (MG_1184 zoomed at 2560×1440: the frame 7.3 -> 6.7 ms)
- Spheres far from the camera (mesoscale structures zoomed out) shaded as from near: the ray-sphere test no longer loses
  the radius to rounding, which drew rings of dark (with occlusion) or white pixels around the view's center with the
  sphere raster and dropped pixels of the impostors
- Levels of detail of spheres and points by their size on screen (`lodPixelSize`, the smallest sphere drawn in CSS
  pixels, 0 for none): the same look at any resolution, zoom and field of view, from a chain of strides 1, 10,
  100, 1000. The graphics modes (`Spheres.LodPixelPresets`: `performance` 6, `balanced` 4, `quality` 3, `ultra` 1.5) set
  it in the mesoscale preset and the Mesoscale Explorer; particles default to 3. PetWorld zoomed at 720p (WebGPU, opaque
  pass): 20.5 → 7.2 ms.
- [Breaking] The levels by distance are removed: the `lodLevels` param of spheres, points, spacefill, volume dots and
  particles, `Spheres.LodLevelsPresets` and `getLodLevelsParam`; `Spheres.LodPixelPresets` are pixel sizes.
- Points have levels of detail by size on screen (`lodPixelSize`, as spheres): a level draws every n-th point, larger,
  where the finer level's points get smaller than the pixel size, also merged; e.g. the point representation of large
  structures and volume dots
- [Breaking] `PolymerTraceParams` and `PolymerTraceVisual` are exported by
  `@molstar/graphics/repr/structure/visual/polymer-trace` (were `.../visual/polymer-trace-mesh`'s): the visual is the
  mesh (`PolymerTraceMeshVisual`) or, with `tryUseGpu` on WebGPU, the tube drawn from the trace's control points.
- Cartoon: `lodTolerance` (pixels; 0, the default: off) draws a polymer trace at coarser levels of detail, each from the
  distance where it is off by at most that many pixels. 3j3q at the default segments, the whole of it turning (WebGPU):
  5.5 ms → 0.7 ms a frame; a third more geometry memory.
- Cartoon: `lodOnDemand` (off by default; with `lodTolerance`) builds a polymer trace's coarsest level alone at first
  and the finer ones as a view wants them, a few milliseconds between frames. 3j3q at the default segments (WebGPU): the
  representation in 0.4 s instead of 4 s, 62 MB instead of 2.5 GB of geometry on the GPU at first.
- Cartoon: `lodMemory` (MiB, 128 by default; 0: all kept; with `lodOnDemand`) is the geometry kept for finer levels than
  the coarsest: over it, the levels no view drew for a while are let go, the longest unused first, and made again where
  wanted. 3j3q looked around from inside (WebGPU), about 160 MiB of finer levels kept: 6.8 M vertices held instead of
  16.3 M.
- Cartoon: `tryUseGpu` (off by default, experimental; WebGPU, else the built mesh) draws a polymer's trace from a
  control point a residue, its surface made in the vertex stage: the helices', sheets' and nucleic strands' profiles,
  caps (round ones of tubular helices with `roundCap`), sheet arrows and tubular helices as the built trace's, wiggled
  as it is, with no mesh to build or hold. Its detail is its quality's, finer than the built trace's (`tubeLevel`, 0 to
  4, with a custom quality), and with `lodTolerance` each chain, a long chain's pieces each, is at a level from it on by
  its distance, without a build. 3j3q (WebGPU): the frame as the built trace's at the same segments, 20 MB instead of
  1.8 GB of geometry on the GPU, made in 0.1 s instead of 4 s. A geometry export builds its surface (at a grid by the
  export's quality).
- Gaussian surface: `lodTolerance` (pixels; 0, the default: off) draws a unit's surface at coarser grids (from the
  quality's grid to 8 Å, four at most) from the distances where each is off by at most that many pixels (WebGPU). With
  the automatic quality the finest grid is 0.5 Å (where the structure's own is at least twice as coarse) and the
  coarsest the structure's own: a large structure is as fine close up as a small one. The coarsest grid is made of every
  unit, the finer ones of the units a view is near as it draws them, a coarser one in their place meanwhile; `lodMemory`
  (MiB, 256 by default; 0: all kept) is what is kept of them. 3j3q at 1 Å: the whole of it 0.47 ms instead of 4.4 ms a
  frame, from inside 1.4 ms instead of 2.0 ms, about 0.4 GB instead of 2 GB of GPU buffers after looking half around
  from inside.
- Molecular surface: `lodTolerance` and `lodMemory`, as the Gaussian surface's (WebGPU). 3j3q at 1 Å: the whole of it
  0.42 ms instead of 3.6 ms a frame, about 0.4 GB instead of 1.9 GB of GPU buffers after looking half around from
  inside.
- Blob surface: `lodTolerance` and `lodMemory`, as the Gaussian surface's (WebGPU), its grids coarsened to the blobs'
  size. 3j3q at the defaults: the chains a view is near at a grid of 5.2 Å instead of 20 Å (round blobs where they were
  faceted), the frame as before, about 160 MB instead of 30 MB of GPU buffers.
- Particle targets drawn as blob surfaces: `lodTolerance` (in the targets' structure params, 4 by default; 0: off), a
  copy drawn at a coarser grid of its target's surface by its distance.
- Particle targets can be drawn as Gaussian surfaces (`type: 'gaussian-surface'` of the targets' structure params), with
  levels of detail by a copy's distance (`lodTolerance`) as the blob surface's.
- Particle targets as Gaussian surfaces: `tryUseGpu` (on by default, experimental) makes a target's surface on the GPU
  (WebGPU). With `lodTolerance` its levels of detail are surfaces of their own: a coarse grid (8 Å) for every target and
  finer ones (to 2 Å with the quality by size, else to the quality's grid, 1 Å at the finest) for the targets a view has
  a copy near, made as it draws them and let go over `lodMemory` (MiB of the finer levels kept, 256 by default).
- Particle targets with a structure can be drawn as cartoons (`type: 'cartoon'` of the targets' structure params;
  WebGPU, else spacefill): a target's polymer traces drawn from control points, a copy at a coarser grid by its distance
  with `lodTolerance`. Sites targets are drawn by the trace kept with their sites (`ParticleSites.trace`, a particle
  pack's `site.trace` block), spacefill without one. A cartoon target is drawn without the solid interior's caps. Meant
  as a near entry (the representation's `lod` range, another representation beyond it): far copies are not cheap enough
  for a model of hundreds of thousands of copies.
- Particle pack CLI: `--traces` writes the targets' polymer traces from mmCIF (the secondary structure the file's or
  computed); the mmCIF particle reader's `traces` option makes them.
- Canvas: `stats` (off by default; for development) shows frame times and the memory in use on screen. The Viewer's page
  turns it on with `stats=1` (`ViewerOptions.stats`).
- Particle targets can be drawn as molecular surfaces (`type: 'molecular-surface'` of the targets' structure params,
  with `probeRadius`): a target's surface made on the GPU with `tryUseGpu` (WebGPU, the default; else a mesh on the
  CPU), with levels of detail by a copy's distance (`lodTolerance`), the finer ones made as a view comes near a copy as
  the Gaussian surface's.
- Cartoon traces drawn from control points (WebGPU): with `lodTolerance` a far level after the grids, a chain drawn as
  strips across the view from every fourth residue to the next such, a pixel wide at least (`tubeLevel` 5 draws it
  alone).
- A particle target representation's levels of detail can be held by a host (`setLevelsHeld`): while held none is made,
  made again about a view or let go, and what is made draws on.
- A pick on a particle target drawn as a cartoon names the residue's trace atom (a point's group), as its spheres and
  surfaces name an atom.
- Particle targets drawn as a cartoon where the backend draws no tubes (WebGL2): the trace's mesh with levels of detail
  by a copy's distance, in place of spacefill.
- A view of particle tiles (pages that come and go) draws targets asked for as surfaces: as meshes made on the CPU with
  their levels of detail (`lodTolerance`), where they were not drawn; shape targets' meshes too, with the levels a host
  gave them.
- A view of particle tiles draws targets asked for as cartoons on WebGPU: their traces as tubes at the level of detail
  of a copy's distance, a target's chains of any length. `cartoonLodMemory` (MiB, 32 by default; 0: no limit) limits a
  cartoon target's shared indices: a target of more points is drawn from a coarser grid on. A particle target's surfaces
  keep their finer levels by `gaussianLodMemory` and `molecularLodMemory` (256 each), a type its own.
- A view of particle tiles draws targets of several kinds together (spheres, meshes, a cartoon's tubes), and cartoons of
  several qualities each at its own grid (`cartoonLodMemory` applies): an object a kind and grid over the same pages, as
  a list read whole draws them.
- A view of particle tiles draws targets asked for as Gaussian or molecular surfaces made on the GPU (`tryUseGpu`, on
  WebGPU): with levels of detail (`lodTolerance`) the coarsest level for every target and finer ones made for the
  targets with copies near a view.
- What clip objects (without a clipping layer) remove whole is culled: objects, and the cells and instances of instanced
  objects on the CPU and the GPU (PetWorld zoomed and cut through its center by a plane: 5.12 → 1.76 ms culled on the
  GPU, 8.24 → 4.47 on the CPU)
- Sphere and cylinder impostors, points and lines clipped by pixel: those clip objects remove whole are dropped in the
  vertex stage, and those they do not cut skip the per-fragment clip tests (300k atoms as spacefill at 2560×1440 by
  three clip objects cutting nothing: 25.4 → 15.6 ms on WebGPU, 21.4 → 12.5 on WebGL2)
- Illumination's tracing input is culled on the GPU with occlusion in two phases, as the opaque pass (WebGPU, objects
  culled on the GPU; WebGL unchanged; the back depth of the auto thickness not by occlusion): a moving frame on
  mesoscale models 1.4-1.5× faster (MG_1184 zoomed, 2560×1440: 72.7 → 51.0 ms; PetWorld zoomed, 1280×720: 8.8 → 5.7 ms).
- Fix Hi-Z occlusion culling in a viewport framed in the canvas (`static-frame`, `relative-frame`: a panel docked beside
  the view): the depth pyramid spanned the drawing buffer while the tests read it as the viewport's, so objects were
  tested against the depth of another part of the screen and hidden where they were in view (bands of a cellPACK
  membrane missing).
- Instance ids and data indices as integers on WebGL2 and WebGPU (`integer-ids.md`): marking, colors and other data of
  instances and groups past 2^24 (16.7 M; the yeast cell's 31.5 M instances) read their own, not a neighbour's.
- Picking instances past 2^24: the instance id in 32 bits (the pick target's alpha its top byte).
- Fix per-vertex colors and sizes of instanced geometry (e.g. a volume color theme on an assembly's surface), and the
  instance colors and sizes of geometry exports (glTF, OBJ, STL, USDZ), being placed by another instance's transform
  where the instance grid reorders the instances: the position iterators and the exports read an instance's transform at
  its row (`getInstanceRows`, `getInstanceMatricesById`)
- [Breaking] Spheres and points keep center and group in one array, `positionGroup` (read by the shaders as
  `tPositionGroup`), not also in `centerBuffer` and `groupBuffer`: half their CPU bytes (16 instead of 32 per sphere;
  3J3Q as spacefill, 2.44 M spheres: 39 MB less)
- [Breaking] Cylinders keep their data once per cylinder, `cylinderData` (read by the shaders as `tCylinder`, 48 bytes),
  not per vertex with an index buffer of their own (about 360 bytes): 4V6X ball-and-stick bonds (650 k cylinders), CPU
  235.7 → 31.4 MB, GPU vertex attributes 204 → 0 MB (31 MB of data instead); the opaque pass up to 2× faster on WebGPU
  (integrated GPU 29.5 → 14.4 ms), building the representation 40% faster
- [Breaking] Lines keep their data once per line, `lineData` (read by the shaders as `tLine`, 32 bytes), not per vertex
  with an index buffer of their own (about 170 bytes; strips too): 4V6X as lines, CPU 110 → 21 MB, GPU vertex attributes
  94 → 0 MB (21 MB of data instead); merged lines 2× faster on WebGPU on an integrated GPU (31.2 → 15.3 ms)
- [Breaking] Text keeps its data once per glyph, background and tether, `textData` (read by the shaders as `tText`, 64
  bytes), not per vertex with an index buffer of its own (about 170 bytes)
- [Breaking] `Sphere3D.extremaRadius`: a set of at most 98 points with radii keeps its points as bounding-sphere extrema
  with their largest radius, a sphere keeps no duplicate extrema, and `Sphere3D.expand` grows that radius instead of
  moving the extrema; readers of `extrema` add it (`Sphere3D.getExtremaRadius`)
- 100k small units as merged spacefill with the per-unit visual: built in 6.7 s with 2.1 GB of heap (did not fit
  before); 10k units: 1.54 → 0.45 s, 43.8 → 23.0 KB a unit; a 94k-unit NPC capsid: 17.5 → 9.1 s, 4.6 → 2.8 GB
- Many small units: layers without a grid share their placeholder texture and grid values, a single instance gets a
  one-cell grid without the grid lookups, merge keys are shared by equal members; 100k units 6.7 → 3.8 s
- A merged units visual (`UnitsMergedVisual`): a group a segment of one merged object, its cells written through one
  view over shared values, no visual, values or render object a group: 100k units 5.4 -> 3.6 s, 22.6 -> 14.3 KB a unit;
  a hover at 100k units 0.9 ms. Merged objects built from records and shared values (`MergeRecord`): 24 -> 2.1 KB a
  member, the yeast cell's JS heap 225.8 -> 172 MiB.
- Every merged object culled on the GPU culls a view of its own there (the thickness pass, a ray's pick, a stereo or XR
  eye), not on the CPU: PetWorld zoomed with illumination 27 -> 6.5 ms a frame, MG_1184's CPU submit 2.7 -> 0.9 ms (its
  46 MB of CPU grids not built).
- In timing mode the graphics timer's passes show on a browser profile's tracks: where they ran on the GPU and when the
  CPU encoded them.
- [Breaking] The geometry param `renderMerged` is removed: units representations always merge their groups (one group
  too), at small counts measured no worse than unmerged (2 to 30 units, WebGL2 and WebGPU) and cheaper to update at 30;
  the particle targets merge two or more objects of a type, or one culled on the GPU.
- Overpaint, transparency, emissive and substance layers on merged surfaces are color-smoothed where they reach (they
  were left unsmoothed on merged ones): the reached units drawn as a merged object of their own, smoothed per vertex on
  the CPU. 60 copies of 7qpd (420 units), a layer set on one unit 18.8 ms against 12.9 ms for per-unit grids, on all
  2.75 s against 2.04 s (WebGPU), the same memory (35 MB). Smoothing colors per vertex is faster: 3.67 to 2.75 s of
  that.
- On WebGPU the smoothed layers of merged surfaces are sampled per vertex by a compute kernel into the storage they are
  drawn from, as the per-unit grids sample them, with no CPU copy: 60 copies of 7qpd, a layer set on all 420 units 2.75
  to 2.13 s (per-unit grids 2.04), on one unit 18.8 to 11.3 ms. The geometry export reads them back as drawn.
- [5.x] Smoothed colors and layers (overpaint, transparency, emissive, substance) of surfaces are sampled at their
  grid's cell corners, where the smoothing puts the values: they were drawn half a cell off in x and y (WebGL and
  WebGPU).
- The kernel sampling the smoothed layers of merged surfaces is compiled in the background once a surface smooths, and
  by `Canvas3D.precompile` for lists with merged meshes, not at the first layer.
- [5.x] `Structure.instances` (the structure-instances transform) numbers every copy: with the identity among its
  transforms it gave units of one id (that copy kept its unit's, the other copies' numbering repeating it).
- On WebGPU the smoothed colors and layers of CPU meshes (Gaussian and molecular surfaces built on the CPU) are splatted
  into their grid by compute kernels, over the cells of the instances they reach: 60 copies of 7qpd, a layer set on all
  420 units 1.9 s to 20 ms a frame per unit and to 33 ms merged, on one unit 13 ms to 2–3 ms.
- On WebGPU merged surfaces smooth their colors on the GPU too (splatted and sampled per vertex, as their layers): 60
  copies of 7qpd colored by element-index, the surfaces built in 2.7 s to 0.24 s (as without smoothing); WebGL as
  before.
- Fix a leak of GPU buffers when a particle page store resets (a document opened after another, a target given another
  geometry): the object it drops is now disposed, so the sphere raster releases its buffers (four storage buffers an
  object were kept for the canvas's life).
- In debug mode the sphere raster reports an object it holds buffers for that no view draws and that was never disposed.
- A hover or selection on a particle page store no longer scans every slot: the marked count is kept (2.1M slots: 1.0 ms
  → 0.013 ms a mark).
- A particle page store's first update or reset yields between the pages and members it writes (2M particles, 50
  targets: the longest span 84 ms → 6.8 ms).
- A slot list drawn by the particle page store follows its representation's transform: drawn, culled, bounded and picked
  where it is placed.
- Fix sphere radii ignoring an object's transform scale (WebGL and WebGPU impostors, the sphere raster): a scale preview
  drew them unscaled.
- A particle page store replaces a known target given another `ParticleTarget` of the same geometry kind in place (its
  member's geometry; pages written again only where its center moved) instead of making everything again (2M particles,
  50 targets: 3.7 ms against a 49–55 ms reset of 245 pages).

### Surfaces and volumes

- [Breaking] The molecular surface (SES) field is exact: the circle pass finds each circle's exposed arcs and the
  exposed SAS intersection points from the angular intervals its neighbours cover (Quan & Stamm, JCP 2016), instead of
  testing `probePositions` samples a circle. Concave regions no longer bulge (with 36 samples: up to 0.3 Å, 0.3–0.6 % of
  the voxels near the surface off by more than 0.1 Å) and short exposed arcs no longer lose their probe positions
  (crevices filled). `probePositions` is removed from `MolecularSurfaceCalculationParams`, the molecular surface
  representation's params and `QualityProps`; stored values are ignored. About as fast on the CPU as the sampled field
  at 36 samples (7qpd, resolution 0.5: 1.2 s, the sampled field about 1.4 s, estimated): the circles found first, the
  faces of buried atoms skipped, the voxels written only where an arc or a point can be a voxel's nearest
- The molecular surface is computed with compute kernels on WebGPU: the exact field (`computeMolecularSurfaceField`) and
  its isosurface by the compute marching cubes, the same triangles as on the CPU. `tryUseGpu` (default on) in the
  molecular surface params; WebGL, `includeParent`, `floodfill`, and small units stay on the CPU; any probe radius
  computes on the GPU. 7qpd, resolution 0.5: 1.2 s → 21 ms; resolution 1: 746 → 17 ms; 1cbs: 123 → 10 ms (the exact
  field on the CPU against WebGPU; Chrome on an RTX 4070 Ti, field and marching cubes). Playing a trajectory recomputes
  it per frame: a 10 k atom globule at resolution 0.5 in 18 ms a frame (nothing read back before the surface is drawn).
  The field is kept only in bricks of 8³ cells along the surface, where the marching cubes read: 7qpd at resolution 0.25
  in about 400 MiB of GPU memory instead of 2.5 GB, a quarter of the memory at 0.5
- The CPU molecular surface (WebGL, small units, and what the GPU can't compute) keeps its field only in bricks of 8³
  cells along the surface (`calcMolecularSurface`'s `bricks` option, `FieldBricks`), its marching cubes visiting only
  those (`MarchingCubesParams` `bricks`): 7qpd at resolution 0.25 in 178 MiB instead of 836 MiB, the marching cubes 1.06
  → 0.65 s; the same mesh. A floodfilled surface keeps the whole field
- The molecular surface, Gaussian surface and volume isosurface wireframes are computed on WebGPU as their surfaces are:
  the field, density or volume values on the GPU, the lines by the compute marching cubes (the same lines as on the
  CPU), drawn from the GPU's memory. `tryUseGpu` (default on) in the wireframe params; they fall back to the CPU where
  their surfaces do, and with WebGL. 7qpd's molecular surface wireframe at resolution 0.5: 1.3 s → 12 ms; a trajectory
  frame of a 10 k atom globule: 903 → 11 ms (Chrome on an RTX 4070 Ti)
- [5.x] Fix the CPU and WebGL marching cubes giving a vertex the id of its edge's lower end instead of the nearer one,
  as the compute marching cubes do: the groups of the surfaces and wireframes now change halfway between grid points,
  the same on every backend
- [5.x] Fix auto quality's resolution of sparse structures: the resolution clamped by the structure's volume (its cell,
  or its boundary) now takes at most the volume its elements fill densely, so a simulation box of molecules with its
  solvent removed is no longer drawn at the coarsest resolution (an NPC of 525 k beads in a box of 2022 Å: 20 Å → 3 Å,
  its `lower` quality's); the cell or boundary volume is looked up only where that bound could clamp.
- Molecular surfaces compute their field 1.6–2× faster with the same output: the occlusion tests scan compact neighbour
  lists, pruned per torus, and run only for voxels that would change (7qpd at 0.5 Å: 1.24 s → 0.78 s; 186k atoms at 1.3
  Å: 12.3–13.0 s → 6.2–6.6 s) (#1988)
- [5.x] Fix: blob surfaces' `clustering` assigns each atom to its nearest cluster centre. It took the nearest centre in
  the first non-empty grid cell within `blobSize / 3`, and none beyond, so most atoms stayed in their grid bin: 2
  iterations were 34–49% above the best clustering (mean squared atom-to-centre distance), 1 now is 18–29%
- The `clustering` default is 1 iteration (was 2), and the nearest centre is found by a grid scan of its own (same
  clusters, 1.4–2.2× faster blob surfaces with `clustering` or `emeans`), started from the atom's previous centre, with
  the atoms read without `OrderedSet.getAt` (a further 1.16–1.44× at 1M atoms). 1M atoms, blobSize 30, whole blob
  surface at the default: 1.26–1.38 → 0.73–0.76 s, then 0.60 → 0.47 s in a second run
- `PrincipalAxes.calculateMomentsAxes` accumulates the covariance directly instead of through `Matrix` copies (the same
  axes, to the bit): 1.7× on 6 points (ring normals), 2.5× on 50, 6× on 100k (loci principal axes, camera orientation);
  `PrincipalAxes.momentsAxesOfCovariance` takes a covariance accumulated by the caller. The blob ellipsoid fit uses it,
  reading each group through its indices: `grid` blob surfaces 1.8–2.4× faster, `clustering` (default) 1.2–1.6×,
  `emeans` 1.2–1.3×; 1M atoms at the default: 0.47 → 0.30–0.32 s
- Spherical-harmonics blob surfaces 2.1–3.5× faster, same field: the radius table is built separably (O(L) an entry, was
  O(L²)), and the density fill visits only voxels within the cutoff times the table's largest radius (about a sixth of
  the padded box; ~3% of it was inside). 1M atoms, `grid`, degree 2: 1.82 → 0.63 s; `emeans`, degree 6: 7.3 → 3.2 s
- The spherical-harmonics fit builds its normal matrix as dot products over the samples, four entries a load (same
  coefficients): degree 4–6 blob surfaces a further 1.2–1.3×; 1M atoms, `emeans`, degree 6: 3.4 → 2.6 s
- The ellipsoid density fill scans each row only between the roots of its ellipsoid quadratic (same field): `grid` blob
  surfaces 1.2–1.3× faster
- `emeans` blob method (`epochs`, default 2): mini-batch e-means (arXiv 2611.09501), within 1–3% of the best clustering
  in 2 passes, where k-means takes 5 iterations to be 5–7% above it; an epoch costs about 1.3× an iteration (1M atoms,
  whole blob surface: 1.12–1.23 s)
- [5.x] Fix generated distinct color palettes (`distinctColors`, "Generate Distinct") repeating colors from about 30
  colors on: the clustering is plain k-means over the samples (`kMeans3DSync`); palettes of 2–8, 11 and 12 colors change
  little, larger ones change (also in the root `CHANGELOG.md`, a 5.x fix)
- Core: `kMeans3D`, `kMeans3DSync` and `eMeans3D` (`math/geometry/kmeans`), the blob surface's clustering on any points
  from given seed centres; `NearestGrid3D` (`math/geometry/lookup3d/nearest-grid`), exact nearest-point queries over a
  small set of points that moves often, with an optional starting guess; `clusterMeans`, seed centres from a binning;
  `bucketsByLabel` (`data/util/buckets`), a counting sort of indices by dense integer label
- Blob surfaces' `clustering` no longer reseeds clusters that a pass leaves empty (they keep their centre and make no
  blob), as the GPU's passes compute them: under 0.1% more mean squared atom-to-centre distance from `blobSize` 8, where
  clusters seldom empty (none at the default 30), 0.7–1.6% at 4 (3j3q, 4v6x, 1m4x)
- Ellipsoid blobs of collinear or coplanar atoms (two atoms, a flat group) are no longer sheared: an axis of no extent
  completes the frame orthonormally instead of taking a fixed world axis
- Blob surfaces' `emeans` takes 8 batches an epoch (was 32) and no longer revives empty clusters, as the GPU computes
  it: two epochs about as good as 8 Lloyd passes at `blobSize` 30 (32 batches: 18), 10 at 8 (32 batches: 3), three at 8
  better than Lloyd run to convergence
- `eMeans3D` draws its batches by a hash of each point's place, the epoch and the seed (`eMeansBatch`, also on the GPU),
  and no longer clamps `batches` to the point count; `pcgHash` added to `hash-functions`
- `kMeans3D` and `kMeans3DSync` take `reseedEmpty` (default `true`, the color palettes' clustering)
- Blob surfaces' grid has its points on the world lattice of the resolution (`getBlobGridLayout`), so a structure that
  moves or grows keeps its grid's points (its mesh shifts by less than a cell against before)
- Blob surfaces (ellipsoids, and spherical harmonics up to degree 6) on the GPU with WebGPU: the grouping, fits, field
  and marching cubes in compute kernels, nothing read back before the surface is drawn; a unit each batched with the
  others of a window, or the structure's as one surface. Chosen where supported (`tryUseGpu`, on by default) for
  surfaces of 5 k atoms or more, or units at the batched scale (32 to 10 k symmetry groups); spherical harmonics past
  degree 6 or unregularized, `includeParent` and grids past the device's storage stay on the CPU. 3j3q a unit each: 631
  → 283 ms; as one surface: 851 → 230 ms, a change of `blobSize` 697 → 136 ms; spherical harmonics of degree 6, 3j3q a
  unit each: 2.92 → 0.37 s
- Spherical-harmonics blob surfaces on the CPU faster: each blob's radius table sized by its reach in cells, a fit of
  fewer atoms than terms solved in the atoms' space (the same coefficients). Degree 6: the NPC 21.8 → 10.1 s, 3j3q a
  unit each 4.15 → 2.92 s
- Spherical-harmonics blob surfaces on WebGPU past degree 6 where the device's workgroup memory holds the fit's normal
  equations (`getBlobShMaxDegree`: degree 8 in 32 KiB, 10 in 48 KiB; 6 in the 16 KiB every device has), with kernels
  compiled for the degree; a higher degree stays on the CPU, its fallback reason naming the device's largest
- The surfaces of a whole structure (Gaussian surface and density, molecular surface, blob surface) no longer take one
  position past the structure's elements (an undefined point in their density and the blobs' clustering).
- The loci of a pick of a whole unit (elements, polymers, intra-unit bonds) no longer hold one index past the unit's
  elements.
- Marching cubes (molecular, Gaussian and blob surfaces, isosurfaces) reads the field at its strides (`Tensor.strides`,
  new) and each cell reads 4 corners instead of 8, with the same mesh: 220³ field, z fastest 151 → 73 ms, x fastest 130
  → 61 ms; plain fields of different layouts meshed in one session no longer slow each other down (519 → 61 ms);
  floodfilled fields (still read through `get`) 1.5–2× faster (#1987)
- Volume gradients (`Grid.getGradients`, streamlines) read at the strides too: 160³ grid 39 → 27 ms, and 143 → 18 ms
  when a second layout was seen in the session; same gradients and streamlines (#1987)
- Fix the vertex groups of volume isosurfaces with floodfill `inside`: cell ids below the iso value inside the surface
  became twice the iso value (#1987)
- Faster mesh color smoothing, which reruns on every color, overpaint, transparency, emissive and substance change of a
  surface, with identical output: 7qpd gaussian surface 277 → 85 ms, molecular surface 211 → 69 ms, 1tup-2x2x2 (186k
  atoms, 416 surface meshes) 807 → 308 ms (#1991)
- The smoothing grid spans the vertices instead of the bounding sphere: 16% fewer texels on these surfaces (−19 MB of
  grid textures on 1tup-2x2x2) with the colors at the vertices unchanged, except where the grid is coarsened to fit the
  maximum texture size, where its resolution can now stay finer (#1991)
- Overpaint, transparency, emissive and substance on an instanced mesh surface (assemblies, symmetry mates) smooth only
  the instances the layer reaches and their neighbours, with identical output. One chain on 1tup ×864 (5M atoms, `low`
  quality): gaussian surface overpaint 794 → 42 ms, transparency 604 → 54 ms, molecular surface 926 → 50 ms; the
  smoothing's accumulators 2.2 GB → 1.4 MB (peak RSS 1.8 → 0.34 GB). ×192: 168 → 16 ms; ×32 (186k atoms): 45 → 12 ms.
  The smoothing grid still spans every instance.
- GPU gaussian surfaces (`tryUseGpu`, WebGL2 and WebGPU) on instanced structures smooth overpaint, transparency,
  emissive and substance only over the instances the layer reaches and their neighbours, as the mesh path does, with the
  same grid (identical in the channels the shaders read). One chain, headless Chrome on an Apple M4 (median of three
  runs): 1tup ×32 on WebGL2 (resolution 1) draws 13 of 32 instances, overpaint 180 → 95 ms, transparency 188 → 95 ms;
  1tup ×192 on WebGPU (`low`) draws 18 of 192, overpaint 102 → 59 ms, transparency 63 → 45 ms. At ×864 (18 of 864 drawn)
  the full-size grid dominates and the gain is within the noise.
- [Breaking] The volume direct-volume representation no longer has `jumpLength`: volumes skip transparent bricks
  instead; the Gaussian volume keeps it
- Direct volume rendering marches only through the volume's box (from its entry to its exit or the nearest opaque
  surface), skips the work of fully transparent samples and skips bricks of 8³ cells the transfer function makes
  transparent: sparse maps and tomograms 7-9x faster (256³ map at 2560x1440: 8.5 → 1.0 ms on WebGL2, 8.5 → 1.1 ms on
  WebGPU, float data 15.9 → 1.6 ms; 512x512x96 slab: 8.9 → 1.2 ms)
- Direct volumes offset each pixel's samples by a fraction of a step (varied per multi-sample sample), and take 2
  samples per cell by default (was 3): the same look, a quarter faster
- `volumeResolutionScale` Canvas3D and image param: direct volumes at that resolution relative to the drawing buffer,
  composited with depth-aware upsampling; 0.5 by default (frames with a volume filling the view 2.5x faster)
- Lit direct volumes render up to a quarter faster on WebGL (the normal matrix computed per instance, not per pixel)
- Direct volumes are created faster: their 3d texture is built 2-3x faster (256³ map: 0.9 → 0.4 s)
- Direct volumes look the same at any `stepsPerCell` also for dense transfer functions: the opacity per step is
  corrected exactly, not linearly
- Highlighted or selected direct volumes (with the marking pass off) no longer fill their whole box with a faint haze;
  only the visible density is highlighted
- Highlighted or selected direct volumes show the marking pass's edges and fill (the default; were not marked at all),
  drawn where the volume looks solid
- `surfaceOpacity` param of direct volumes (0.3 by default): the opacity along a ray at which a volume counts as solid,
  where marking draws its edges and picking finds it
- Direct volumes can be picked (were not): hovering or clicking where a volume looks solid gives its cell there
- Fix: in the `dpoit` transparency mode, draws before the first depth-peeling pass of a canvas no longer read stale
  texture units (a WebGL error now and then, e.g. after a direct volume was drawn)
- Direct volumes are drawn under transparent objects (were over them, also over those in front): transparent surfaces in
  front of a volume cover it, as do those behind it (volumes are not split at transparent surfaces)
- Fix: direct volumes in the `wboit` transparency mode (the default) no longer show holes (white speckles) where their
  rays turn fully opaque, e.g. a transfer function reaching 1
- Fix: direct volumes of grids with non-cubic cells (e.g. 1x1x4 Å) are no longer cut off at their far side
- Fix: direct volumes colored per cell no longer show black pixels on grid-aligned samples
- Direct volumes store their values only (were values and gradients): a quarter of the GPU memory (512³ map: 537 → 134
  MB); normals by central differences of the filtered values, with the grid's transform: lit alike from every side, also
  mirrored grids
- Direct volumes follow a backend switch with the kind of grid the new context has (2D on WebGL1, 3D elsewhere)
- `preIntegration` param of direct volumes (on by default): opacity integrated between consecutive samples, so narrow
  transfer peaks and steep ramps no longer show slabs, rings or noise (also at one step per cell); no measurable cost
- [5.x] Direct volume `renderMode`: `composite` (as before) blends the samples of a ray front to back by the transfer
  function; `maximum` keeps the brightest sample along the ray, unlit (a maximum intensity projection), as bright as the
  transfer function makes its value. A sample below the value the transfer function first rises above zero at adds
  nothing (its bricks are skipped). On WebGL and WebGPU (#2066)
- [5.x] Direct volume `renderMode` `attenuated` (the sample brightest by the transfer function once each is dimmed by
  the density in front of it: depth for the projection) and `additive` (the samples summed), with `attenuation` (the
  dimming, or the gain); the projection presets of the control points (linear, bright, solid) (#2066)
- [5.x] Fix the direct-volume transfer function going nearly transparent right past a control point of opacity 1 (the
  spline's overshoot wrapped around in its bytes) (#2066)
- Volume slices: drawn from the volume's grid texture on the GPU (`tryUseGpu`, on by default; a periodic volume and a
  theme without a direct color take the image of texels), so moving the plane, the level or the slab rewrites no image
  (256³: 0.04–0.06 ms where the image took 6–48 ms). A grid's texture is one for every visual that draws it.
- Volume slices: `slab`, values aggregated about the plane (`mean`, `max`, `min`; `SlabAggregation`), by slices or by Å.
- Volume slices: each cell drawn whole and centred on its grid point in every mode; `nearest` draws, cuts and picks the
  nearest cell; overpaint and its kin by cell up to `MaxLayerEntries` cell-instances, by instance past it.
- Volume textures as half floats: converted a layer at a time (`toHalfFloatArray` in
  `@molstar/core/util/number-conversion`), 256³ in 132–174 ms where it took 825–905.
- Core: `computeIsosurface`, an isosurface from a plain array, and `isosurface-worker` (`serveIsosurface` in a worker,
  `IsosurfaceClient` on the page, computing here when no worker serves); `transformPositionArray` and
  `transformDirectionArray` in `@molstar/core/math/linear-algebra/transform-array`; `Tensor.createWrapped`.
- `ColorTheme.Palette` (the volume-value theme): a color list with offsets interpolates between its stops (as
  `ColorScale` does) instead of switching halfway between them, and offsets with many decimals no longer make a huge
  palette.
- Gaussian splats (3D Gaussian splatting) as a geometry kind on WebGL2 and WebGPU: anisotropic Gaussians projected per
  splat (EWA), blended back to front (sorted when the view turns: on the GPU on WebGPU, 1 M splats 0.4 ms; on the CPU on
  WebGL2, 8-10 ms) in a pass of their own after the other transparency, in every transparency mode and with
  illumination; params `sizeFactor`, `kernelSize`, `alphaCutoff`. Not on WebGL1.
- PLY files of Gaussian splats load as splats: the standard layout of 3DGS training and the compressed layout of
  PlayCanvas and SuperSplat, turned upright by default (`upright`); view-dependent color (spherical harmonics, degree 1
  to 3) with `shDegree` (0 by default).
- `.splat` (antimatter15), `.spz` (Niantic, versions 1 to 3) and `.sog` (PlayCanvas, versions 2 and 3; its WebP images
  decoded by the browser, not in Node) files load as gaussian splats.
- Binary PLY tables of one property type read as one typed view, not value by value.
- `countingSortIndices` in `@molstar/core` (`data/util/sort`): a stable counting sort of small integer keys.

### Geometry building

- [Breaking] `Primitive` arrays are `Float32Array` / `Uint32Array` (all built-in producers already made them), see the
  [migration notes](migration.md)
- Mesh primitives (dashed interaction cylinders, mesh spheres, carbohydrate symbols, `MeshBuilder.addMesh`), the
  geometry transforms (`Mesh.transform`, lines, cylinders, points) and `Mesh.computeNormals` read their arrays inline
  instead of through `Vec3.fromArray` and the `Vec3` transforms, which go megamorphic app-wide; output is bit-identical.
  Node, 300k capped cylinders (30M vertices): `addPrimitive` 469 → 305 ms, 966 → 312 ms once `Vec3` has seen several
  array kinds (as in the app); transforming 15M positions and normals 83 → 46 ms (2.6 s → 47 ms polymorphic); vertex
  normals for 6M vertices 47 → 29 ms (149 → 29 ms polymorphic) (#1990)
- The cylinder primitive has no UV duplicates: no seam column in a full turn, one center vertex per cap (16 capped
  segments: 66 vertices instead of 100), same triangles. Interactions at 186k atoms: 998 → 373 ms, 623 → 452 MB of
  buffers (#1990)
- Cartoon, tube and direction-wedge geometry build faster with identical output: the curve interpolation and the tube
  and sheet builders compute on scalars instead of `Vec3` calls (186k atoms `repr:cartoon`: 174 → 133 ms, allocation 337
  → 208 MB; `createPolymerTraceMesh` 90 → 52 ms) (#1993)
- The interactions representation draws its intra-unit, inter-unit and bridge visuals as cylinder impostors, one per
  dash, like bonds; the dashed mesh stays as the fallback (`tryUseImpostor: false`, no `fragDepth`). Same groups,
  picking and marking as the mesh; geometry export now meshes the impostors as it does for bonds. Buffers: 186k atoms
  306 → 83 MB; 1M-atom assembly 0.44–0.98 GB → 0.27 GB; 5M-atom assembly (864 copies) 2.0–4.4 GB → 1.2 GB, build 4.2 s
  (`auto`, quiet machine) / 20 s (`low`, loaded machine) → 3.0 s
- `physical` and `uncertainty` size themes: interaction locations get the smaller size of their two ends, as the mesh
  baked it (was the default size); a bridge gets the smallest of its four feature atoms for all its legs
- Interactions `sizeAspectRatio` (from the cylinder params) scales the mesh radius too; `colorMode: 'interpolate'` draws
  as 'default' with impostors (the mesh path ignored it)
- Fixes (perf audit 09/B1, 09/B4 and two found on the way):
  - a salt bridge hides the H-bonds between the same atoms, not itself (as documented, NGL and PLIP; ionic is off by
    default)
  - the overlap refiners also filter inter-unit contacts (the inter-unit check never matched): H-bonds within a salt
    bridge, ionic contacts within a metal coordination, hydrophobic and cation-pi contacts within pi-stacking
  - H-bond geometry follows a donor hydrogen bonded across units (per-atom symmetry in small-molecule crystals):
    `closestHydrogen` returns its unit, `closestHydrogenIndex` stays within the donor's unit (it returned the other
    unit's index, read as an atom of the donor's unit); an H-bond whose donor has explicit hydrogens but none toward the
    acceptor is rejected, not measured from the heavy atom; the intra-unit dash starts at such a hydrogen
  - `includeParent`: intra-unit contacts are shown or hidden by their own atoms
  - the bridge visual no longer rebuilds its geometry when an update brings a new but equal size theme
  - H-bond dashes read the donor flag per feature (it was read by member offset; latent, H-bond features come first)

### Marking, picking and clipping

- Hover, select and the overpaint, transparency, emissive and substance layers of structure representations cost what
  the loci reaches, not the number of units. 1tup 2×2×2 as one model (186k atoms, 416 units): one-chain overpaint of a
  gaussian surface 227 → 0.07 ms (merged), 212 → 1.4 ms (unmerged); marking all carbons in ball-and-stick 22 → 6.8 ms,
  every other residue in cartoon 8.5 → 0.7 ms; a residue hover 0.08 → 0.01 ms, no longer growing with the unit count.
  Marker and layer arrays are unchanged (#1995)
- Layers are color-smoothed only on the surfaces they reach, and not on members of a merged surface (`renderMerged`, by
  default above 100 units): smoothing gave members a layer type the merged object cannot show per member (#1995)
- Marking draws only the spheres a pass needs: unmarked ones dropped in the vertex stage of the mask, marked ones in
  that of the depth (PetWorld zoomed in, one particle highlighted: the mask 1.76 → 0.92 ms on WebGPU, 4.14 → 2.05 ms on
  WebGL2)
- Marking reads what hides marked objects from the scene's depth instead of drawing the scene again: its opaque depth
  and, where unmarked transparent objects are less transparent than the new `marking.transparentThreshold` (0.4, as
  SSAO's), its front transparent layer; more transparent objects no longer hide marked ones. The depth pass stays for
  direct volumes, path tracing and without depth textures (PetWorld zoomed in, a hover redrawn: 3.6 → 1.3 ms on WebGPU,
  9.9 → 8.1 ms on WebGL2; rotating with a hover 4.7 → 2.7 ms on WebGPU, 16.5 → 10.3 ms on WebGL2)
- Marking draws the marked instances alone where they are few, at the levels of detail they are seen at: the markers
  keep a count of marked entries per instance (`MarkerData.markerInstanceCounts`). A hover's cost follows what it marks,
  not the object it is merged into (PetWorld zoomed in, a hover redrawn: 1.4 → 0.6 ms on WebGPU, 7.1 → 0.5 ms on WebGL2,
  where the redraw no longer culls the scene again)
- `Canvas3DParams.marking.markInvisible` (on by default, v5's behaviour): a marked part of opacity 0 keeps its outline.
  Off, a part hidden by transparency shows no mark (its fill was already none).
- `Renderer.renderMarkingMask` takes it as an optional fourth argument; the global uniform `uMarkInvisible`.
- Marking edges, on by default (each can be turned off): `occluderEdges`, an edge where an unmarked object in front
  crosses a highlighted or selected part; `closeGaps`, no edge across gaps narrower than about one edge between marked
  parts (no lattice between them).
- A mark's two tones as marker bits of their own, 8 primary and 4 secondary (`MarkerAction.MarkPrimary` /
  `UnmarkPrimary`, `MarkSecondary` / `UnmarkSecondary`, cleared by `Clear`), drawn in the renderer's new
  `markPrimaryColor` and `markSecondaryColor` under the highlight and the select (WebGL and WebGPU, the marking pass's
  fill and edges too; a seam between a hovered and a selected part no longer reads as a tone there);
  `LociHighlightManager.markTone` / `clearMarkTones`; `MarkerActions.isAdding` / `isRemoving`.
- `Canvas3DParams.clipGhost` (off by default; also `ImageParams.clipGhost`): what clip objects remove is drawn as a
  faint ghost, a tint and its edges, where it is nearer than the scene (behind a transparent surface where that is
  fainter than `marking.transparentThreshold`). Its color, opacity, edge opacity and resolution (half by default) are
  set there. Drawn as depth at that resolution with the clip test inverted: meshes by fragment, spheres, cylinders,
  points and lines whole by their centers. Over the illuminated image too.
- `clipGhost` geometry param (on by default): an object opted out has no ghost (a membrane whose ghost would cover the
  view, solvent).
- `Clip` objects have an optional `tag` (not used to clip): a clip manager's cut is the objects sharing its tag
  (`RepresentationClip.sameCut`).
- `ClipVolumesShape3D` draws a representation's clip objects as a shape (translucent walls, solid edges);
  `ShapeProvider.transparency` gives a shape per-group transparency (applied by `ShapeRepresentation3D`).
- `VisualSet` (`@molstar/graphics/util/visual-set`) holds representations drawn outside the state tree (gizmos, guides,
  shadow molecules); `InteractivityManager.clickOwners` lets a tool own its representations' clicks.
- The component manager's clip objects (its options) are replaced in place, the representations' own kept; fewer of them
  leave a `none` object holding a place, so a representation's own objects keep their indices.
- A representation moved by its transform keeps its bounds (the camera's near and far planes, culling, picking).
- Trackball: `zoomAbout: 'pointer'` zooms the wheel and the pinch about the point under the pointer (`'target'`, the
  default, as before).
- Canvas interaction: `picking: 'off'` skips the hover and click picks, the events still sent; the hover and click
  events carry the `pickingId` their loci was made from.
- `Canvas3D.update` made in a frame's `frameStarted` (with `keepBoundingSphere`) is drawn by that frame and no longer
  forces another.

### Overlay, gizmos, helpers, labels and the camera

- [Breaking] The handle helper is removed (`HandleHelper`, `isHandleLoci`, `HandleGroup`, `Canvas3DParams.handle`): its
  handle was never positioned; gizmos are overlay representations made with the gizmo library.
- [Breaking] A cylinder clip object is elliptic: its radii are the scale's x and z halves (the height y), as the
  sphere's three axes; z was ignored, so a cylinder given as (diameter, height, 1) is now flat. GLSL, WGSL and
  `Clip.getSignedDistance`.
- [Breaking] `CameraHelper` is `CameraAxes`, the corner axes in the screen layer, without a camera or scene of its own;
  `Helper.camera` is `Helper.axes` and `Helper.screen`. Its params, loci and axis ids are unchanged.
- `Representation.State.layer` (`'scene'` by default, `'overlay'`): an overlay representation is drawn and picked above
  the scene, with a depth and near and far planes of its own (not cut by the scene's), after post-processing and
  illumination's composite and before antialiasing, without fog. It is out of the scene's bounds (camera reset and
  focus, the scene's near and far planes) and wins the pick wherever it is drawn. A `VisualSet` passes it with the state
  of `add`, `create` and `addShape`; a `setState` that changes it moves the representation.
- Per object, how the scene's depth applies to the overlay: `occludedAlpha` (`Representation.State`, applied by the
  canvas as `layer`; 1 on top, 0 depth tested, between x-ray) multiplies the alpha of the parts behind the scene. Parts
  too transparent to click leave the pick to the scene. GLSL and WGSL, every primitive geometry.
- `screenSize` (mesh param, hidden): CSS pixels per unit of the mesh, the same size on screen at any zoom, in every pass
  (the pick at its scale, stereo, images); such objects are not culled by their bounds.
- `ImageProps.overlay` draws the overlay into images; off by default (screenshots without gizmos).
- A screen layer (`Representation.State.layer` `'screen'`): drawn and picked above the scene and the overlay, anchored
  to the viewport by `State.screen` (the center or a corner, an offset, turning with the camera or upright), its unit a
  CSS pixel; off in XR. The corner axes are drawn in it, at their opacity, and at full opacity while the pointer is over
  them.
- The axes and the scale line take an edge's middle as their place (`top-middle`, `bottom-middle`, `middle-left`,
  `middle-right`) beside the corners; the scale line is centered there.
- A scale line (`camera.helper.scale`, on by default): a line at the bottom middle of the screen layer as long as the
  largest of 1, 2, 5 × 10ⁿ Å that fits its width at the camera target, labeled (Å, nm, µm; outlined, readable over what
  has its color); in screenshots as on the canvas. `ImageProps.cameraHelper` takes `scale` beside `axes`.
- Transform handles (`transformHandles`) as Blender's move and rotate gizmo combined: the center a small circle facing
  the camera (move in the screen's plane, or a slide: `centerAxis`), picked over every other part; arrow heads past the
  rings (their shafts drawn while moving; `arrows`); small plane squares; each ring's front half (`rings`), turning by
  the angle the cursor goes around the center on the screen, by steps (`RingRule` `around`, Blender's; `tangent` and
  `across` where the ring is edge-on); a grey circle around them rolling the item about the view axis (`roll`, a new
  `Handle` kind: the angle the cursor goes around the item's origin, by steps); the area inside the rings turning it as
  the trackball turns the scene (`free`), a faint fill on hover.
- Gizmos (`GizmoController`) are drawn and picked in the overlay layer: a handle inside a structure can be grabbed. A
  gizmo is a list of parts (`GizmoLayout.parts`: meshes, lines or points, each a handle, a hit area or the body, at its
  own screen size and facing the camera or not) and of representations of the app's own (`GizmoLayout.extras`: placed,
  faded and removed with it, a handle where their loci are the handles'). `GizmoLayout.occludedAlpha` per part (by
  default the body x-ray, the handles on top) and `GizmoLayout.screenSize` (the same size on screen at any zoom). A
  slide or plane handle turned edge-on to the view fades out and is not picked. During a drag a turn hides every other
  handle and a move the handles that do not move (the others dim); guides show what it does (a slide's or a ring's axis
  across the view, a plane's two, a ring's radius at the grab and now, a dashed line to the cursor and a double arrow
  there, a cross at the center of a trackball's turn), and a moved handle a grey copy where it started. A part may be
  shown only in a state (`GizmoPart.when`: its group hovered, a kind dragged), at an alpha of its own (`alpha`), or only
  its half toward the viewer (`front`: a ring's, whole while it turns). Mesh parts are unlit (flat, the same color from
  any side); a part shaded by the canvas's lights says so (`GizmoPart.lit`).
- Hit areas larger than what is drawn: `Representation.State.pickOnly` (shape representations;
  `RenderableState.pickOnly`) is drawn in the pick passes only, and `ShapeBuilder.lociShape` reports its picks as
  another shape's loci. `hit` parts (`GizmoPart`), and `transformHandles` gives one: a thin shaft is grabbed anywhere
  along it.
- Gizmo parts as lines (a set width on screen, `GizmoControllerOptions.lineWidth`; their lengths the world's). A
  representation built with `ShapeBuilder.lociShape` is marked (highlight, overpaint, transparency) by that shape's
  loci, as it is picked.
- Gizmos: the transform handles' parts facing the camera are points (`GizmoPart.point`: a radius, a style, a ring's
  width, a depth): the center and roll circles `ring` points, the trackball's fill and the hit discs `circle` points
  (the center's in front of every part, the trackball's behind), the scale knobs `circle` points.
- `pointDepthOffset` (points param, hidden): CSS pixels toward the camera (negative: away), in depth only (as large and
  where it was on screen), clamped into the depth range; GLSL and WGSL.
- `ring` point style: a ring, its width a fraction of the radius (`pointRingWidth`, 1 the full disk), drawn and picked
  on the ring only; GLSL and WGSL.
- `pointFront` (points param, hidden): each point twice its radius toward the camera along the view ray (as large and
  where it was on screen), in front of what meets it, drawn and picked; GLSL and WGSL. Gizmo knobs take it: a corner
  knob wins over the edges ending in it. Gizmo lines are thicker (4 px) and the transform handles' circles and the
  guides grey, not white (lost on a white background or structure).
- Depth of field runs before antialiasing (the usual order), and the overlay and the screen layer are drawn after it:
  gizmos and the corner axes are never blurred.
- A particle list moved and turned as a whole: `Particle.transform` (the coordinates moved, the orientations turned,
  given where it turns a list without them) and the `TransformParticleList` decorator (`ParticlesRegistry`), as
  `TransformStructureConformation` for a structure.
- `Representation.State.previewTransform`: a transient transform after `transform`, for showing a representation moved
  while something is under way (a drag before its release), not a placement: applied on the GPU (a uniform; a merged
  object moves as one, set on what a representation draws; the culling, CPU and GPU, the sphere raster and the drawn
  bounds follow it), no instance, grid or culling layout touched, so setting it every frame costs the same for a
  mesoscale model as for a small one. GLSL and WGSL; `Visual.setPreviewTransform`.
- `moveInstanceGrid` (core, `math/geometry/instance-grid`): an instance grid moved as a whole (its spheres and
  transforms; its cells and instance order shared, the grid it was moved from as `layout`, the move as `placement`); the
  GPU culling of merged objects keeps its split of a grid moved so, moving its cells instead.
- `Particle.transform` records the move (`ParticleList.movedFrom`), `Particle.getMove` gives the move between two lists
  of one line of moves; `moveTransformData` (graphics, `transform-data`) moves instances as a whole. A particle list
  moved (the release of the move handles) moves its targets' instances and grids instead of building them again, and
  keeps what it cached not by position (the target groups, the hierarchy colors' index).
- `Renderer.occlusionTest`: the test of `setOcclusionTest`; `Renderer.renderOverlay` and an `occluder` for `renderPick`:
  the scene's opaque depth an overlay is drawn and picked over.
- `@molstar/graphics/util/gizmo`: handles for direct manipulation in the 3D view, drawn outside the state tree. A
  `GizmoController` on a `Canvas3D` shows an app's items (a `GizmoBinding`: their layouts, what a drag makes of them,
  live previews, one commit, cancel), takes the trackball's drags while a handle is hovered, and cancels on Esc, on a
  change under the drag or a commit not taken. Gestures keep the part held under the cursor (a move, a slide along a
  foreshortened axis, a scale by distance from a pivot, a turn about an axis by the angle around it); primitives (knob,
  tube, arrow, ring, facing the camera) and the standard transform handles (axis arrows, plane squares, axis rings).
- Gizmo controllers on one canvas share the trackball's drags (saved once, put back by the last); a commit that fails or
  is refused cancels its own drag; no drag starts while a commit runs; a ring turns by the point grabbed on it.
- `Canvas3D.holdFrames(until, maxMs)`: frames wait (the last one shown) until a change made in steps is whole.
- A clip object's drawing honours its `transform` (`clipObjectFrame`).
- The camera helper's axes (the corner axes) are slim, shaded, translucent arrows from a small origin sphere, and the
  planes small translucent squares between them, each its own render object with no part inside another. One mesh of
  overlapping rods, caps and planes showed its own insides through its translucency.
- An overlay object that draws nothing (hidden, only picked) no longer costs the overlay's passes and the transparent
  depth they read.
- Images (planes, volume slices) whose texels are all opaque are drawn by the opaque pass alone at alpha 1: a scene with
  one has no transparent pass for it.
- An image or screenshot is cut by the fixed clip of the canvas's camera, as the canvas is.
- Scale line: add `unit` (`auto`, `angstrom`, `nanometer`).
- [Breaking] Headless images show the canvas's marking and what is marked on it; a marking set on the image pass stays.
- Fix `addCylinder` adding degenerate geometry for a cylinder of no length.
- Text can be sized in CSS pixels at any zoom (`Text.Params.screenSize`, as meshes'), on WebGL and WebGPU.
- Labels are anti-aliased: glyph and outline edges are smoothed over one pixel on WebGL and WebGPU (they were cut hard
  at the distance field's middle: stair-stepped edges, broken strokes in small text) (#2030)
- Labels are kerned and spaced by the font's measured advances (they advanced by each glyph's atlas cell, rounded up:
  `AV`, `To`, `LT` had wide gaps); glyphs reaching left of the pen or past their advance (`j`, `f`, italics) are no
  longer clipped (up to 1.5 lineheights of ink); emoji, accented letters with combining marks and astral characters are
  one glyph each (#2030)
- `FontFamilyFonts` maps each label font family (`sans-serif`, `monospace`, `serif`, `cursive`) to the fonts it draws
  with (the UI theme's font stacks by default); `setFontFamilyFonts` points one at other fonts, web fonts included (CSS
  `@font-face`, Google Fonts, a `FontFace`), which download only when a label needs them: text visuals wait for them
  (`loadFontAtlasFonts`, `withFontAtlasFonts`; `clearFontAtlasCache` drops cached atlases) (#2030)
- `TextMeasure` and `splitGraphemes` in `@molstar/core/util/text-measure`: graphemes and kerned pen positions of a text
  from a measure function, adapted from pretext (MIT) (#2030)
- Labels, measurements and MVS labels share one GPU texture per font atlas instead of one per text object (WebGL and
  WebGPU), and upload it only when glyphs were added: 10 distance measurements 983.7 → 613.8 MiB of textures, an MVS
  scene with labels on 6 structures 819.3 → 613.8 MiB (41 MiB per text object saved). `TextureSpecOptions.shared` opts a
  texture of a renderable schema in; `TextureImage.version` marks in-place writes (#2030)
- Fix: label, measurement and MVS label texts share one font atlas per font (the 4 most recent are kept). Each label
  size step or MVS label set kept a new 43 MB atlas for the session: 20 steps of a label slider held 0.86 GB
  (perf-audit-2 08/B6, #2028)
- The label text offsets X, Y and Z accept negative values (domain [-10, 10] instead of [0, 10]), so a label can be
  shifted left, down or behind its anchor point (#1899, #2060)
- The SIFTS Mapping color theme has a legend: one row per UniProt (or other SIFTS database) accession mapped to the
  structure's residues, with its color; accessions that share a palette color share a row (#2108)
- The camera: a transition under way when the animation loop's clock starts again (after an image is drawn, e.g. a
  snapshot's thumbnail) keeps going instead of flinging the camera far out (a negative or huge radius, an empty view); a
  state snapshot keeps where an animating camera is going (`Camera.getSettledSnapshot`) and the view a pending camera
  reset frames (after a load), not the camera before it.
- `CameraTransitionManager` starts a transition at the first tick after `apply` (a one-frame delay under a continuous
  loop).
- [5.x] `cameraClipping.near` (`Camera.Snapshot.clipNear`, default on), as `far`: off, the clipping radius moves only
  the far plane, so a scene can be cut behind a plane with its front intact (#2067)

### Fixes

- Fix disk-style links in the impostor and line builders being drawn from another edge's midpoint
- Fix complex and shape visuals reading the previous geometry's positions after a geometry change
- Fix `computeGaussianDensityTexture3d` computing a 2d texture
- Fix visuals recreated with a layer set (GPU ↔ CPU or backend switch) leaving a merged surface unmerged, every member
  smoothed
- Performance: sphere impostors evaluate the size theme only for a new bounding sphere (rebuild of 1.1M atoms: 44 → 25
  ms); new spheres fill their position-group texture once (1M: 24 → 21 ms)
- Performance: an unchanged merged group skips the merge check at each update (10k members: 39 → 9 ms); a visual's first
  update after a build skips the foreign-resource walk (first cartoon recolor of 1.1M atoms: 65 → 44 ms)
- Performance: inter-unit bond marking walks the smaller side of a loci and a unit pair; the segment mask tests each
  voxel of its box once (124³ box: 100 → 60 ms)
- Performance: the cylinder primitive cache is bounded and checks its keys (20k gizmo radii: 153 → 1.4 MB retained)
- Performance: the illustrative theme lightens each style color once (186k atoms: 26 → 13 ms); cartoon params are made
  once per structure (500 structures, one update: 45 → 0.1 ms)
- `PluginContext.dataTransaction` documents that scripts committing per structure should run inside it
- [5.x] A `static-frame` viewport is rounded to whole device pixels, as a `relative-frame` is, and the sphere raster
  sizes its visibility buffer from whole pixels (at a fractional pixel ratio every frame failed with an invalid storage
  buffer range)
- [5.x] The trackball reads a drag's points as the element's CSS px times the pixel ratio; a pixel ratio changed under a
  held drag no longer turns the camera tens of degrees for a few pixels, and a pinch pans by its centre
- [5.x] A pick reads at the ratio its targets were sized at (`PickPass.pickRatio`), not past them while a pixel ratio
  change is pending
- [5.x] `waitForGpuCommandsComplete` settles after a WebGL context loss
- A destroyed merged paged culler issues no read of its draw records (no "used in submit while destroyed" WebGPU
  warnings while store objects come and go)
- `Canvas3DFrameView.viewport` documented as the camera's viewport, its origin the backend's
- [5.x] Fix cubic interpolation of images (volume slices): a pixel on the edge between two texels could weigh the texels
  one over with the other's weights, a spot off its neighbours on some devices
- [5.x] Fix volume slices: grid slices half a cell off their grid points and their outer cells cut; plane slices not
  covering the whole volume on uneven cells; a click picking the cell below the nearest; a periodic slice placed from
  the grid's first cell, not its origin
- [5.x] Fix highlighting and selecting a volume or isosurface by instance marking the instance at the loci's position in
  its list, not the instance itself
- [5.x] Fix periodic volumes with an origin or a skewed cell: their unit cells found by dividing translations component
  by component (a range collapsed to one cell, or NaN), and `volume-instances`' periodic mode counting the origin twice
- [5.x] Fix WebGL2 3D textures repeating along their third axis (`TEXTURE_WRAP_R` left at REPEAT): reads at a volume's
  first and last layers mixed in the other face
- [5.x] Fix the bounding sphere of a skewed box (`Sphere3D.fromDimensionsAndTransform`) too small: culled or framed
  short
- [5.x] Fix bloom drawing nothing on a canvas drawn at the size it was created with (never resized: headless rendering,
  some exports): its luminosity pass read at the placeholder texture's size, a single texel for every pixel
- [5.x] Fix the multi-sampling level's description: 2^level samples, not level²

## Plugin

### Plugin composition (#1961)

- [Breaking] Plugin registries start empty and a plugin registers only what `PluginSpec.registry` lists.
  `DefaultRegistry` (`@molstar/engine/default-registry`), `DefaultPluginSpec()` and `DefaultPluginUISpec()` provide the
  full built-in set; `Viewer.create` and its options are unchanged
- [Breaking] `PluginSpec.actions`, `animations` and `customFormats` are removed; they are registry entries now
- [Breaking] `StateTransforms` is removed from the library; transformers, formats, presets and selection queries are
  split into modules by functionality. The classic Viewer global keeps `molstar.lib.plugin.StateTransforms`
- [Breaking] `DefaultPluginSpec` and `DefaultPluginUISpec` move to `@molstar/engine/default-spec` and
  `@molstar/plugin-ui-v5/default-spec`; `createPluginUI` and the view models require a spec
- `plugin.register(entry)` registers an entry at run time and returns an undo; registries count registrations by
  provider and reject a different provider under a registered name
- Presets resolve by id or an optional `alias`; the built-in short names (`'default'`, `'auto'`, ...) are aliases
- Script languages other than MolScript are enabled by importing `@molstar/struct-query-language/transpilers/<lang>` (or
  `all`)
- Snapshot loading checks all transformer ids before changing state; unregistered representation and theme names fall
  back to the registry default with a warning
- `@molstar/plugin-ui-v5/default-ui` has the registry-free UI defaults that `DefaultPluginUISpec()` is composed from
- An empty theme or format registry points to the catalog or `DefaultRegistry` in its warning or error
- The `external-structure` and `external-volume` color themes are registered again, as the `ExternalColorThemes` entry
  (`@molstar/engine/themes/external`)
- Mesoscale-explorer no longer bundles the full built-in registry (4.88 MB to 4.21 MB)
- New `examples/slim-plugin` (SDF and ball-and-stick only)
- Example data files move from `examples/` to `data/examples/`

### Downloads and files as Response Data

- [Breaking] `Download`, `ReadFile` and `DownloadBlob` give `Data.Response` (`DownloadBlob`: `Data.ResponseBlob`) unless
  `asResponse: false`: the bytes, held once, read by the parser as text or binary (`data.bytes`, `data.text(ctx)`,
  `data.json(ctx)`, `data.read(ctx, type)`). Every built-in parser takes String, Binary and Response Data; a custom
  parser on top of a download adds `Data.Response` to its `from` and reads through `SO.Data.readText` /
  `SO.Data.readBytes`, or the download sets `asResponse: false`, or `ReadResponse` goes between.
  `builders.data.download` / `readFile` / `downloadBlob` return Response selectors unless `asResponse: false`.
- Text CIF parses from the bytes, never decoded to a string and encoded back: flat-192-cif (124 MB) retained 388 → 270
  MB, read and parse 353 → 336 ms; 7qpd 6.3 → 4.6 MB. No 512 MB string limit for CIF.
- [Breaking] `Download`, `ReadFile` and `DownloadBlob` inflate gzip, told by its bytes and not the name (`decompress`,
  `'auto'` unset, `'none'` for the bytes as received): a server that sends `.gz` without `Content-Encoding` (the EMDB
  maps) gives the data, not gzip bytes. `DeflateData` passes bytes that are not gzip through.
- Asset manager: a download is held as its bytes (not a `File` copy); `resolve(asset, type, { shared, decompress })`;
  `AssetManager.resolveData` inflates for a custom manager that does not.
- `ajaxGet` / `ajaxGetMany` are `fetchData` / `fetchDataMany` (and `FetchDataParams`, `FetchDataTask`,
  `FetchDataManyEntry`); the old names stay as deprecated aliases.
- `ReadFile` recreates when its file changes (it kept the old file's data).
- A response body holds one form, its bytes or its text once a parser reads it: a text format holds one copy. Its header
  and sniffs (`sniffBytes`, `sniffText`) work on either; core `Sniffable`; a provider sets `sniffsResponse` to sniff a
  response as itself (`DataFormatProvider.applicable`).
- [Breaking] Binary parsers take Binary and Response Data, not String Data: applying one to a ref typed
  `String | Binary` no longer compiles.
- Core `asciiIndexOf`, `asciiStartsWith`; zip `isGzip`, `gzipDeclaredSize`.

### Animation playback: per-frame cost

- Snapshot transitions apply each frame once: a frame used to be applied again on every animation tick, and during the
  first frame the camera transition restarted on every tick (1cbs: 181 → 30 state updates over 3 s) (#2022)
- Playing or scrubbing a snapshot transition no longer logs the timing of every frame (exosome: 10,515 log entries in 10
  s → 0); `State.setSnapshot` takes the update options (#2022)
- Snapshot transitions show a frame for its own duration: each frame showed during the slot of the one before it, so the
  second frame never showed and an MVS hold showed the frame after it (also when scrubbing) (#2022)
- [Breaking] The snapshot manager's `changed` no longer emits for the time of a playing transition:
  `events.animationTimeChanged` does, on every tick (the time also moves while a frame holds), so the snapshot list and
  the descriptions no longer re-render at the frame rate (#2022)
- Applying a snapshot with a long transition checks its frames' transformers and theme names once, not on every apply
  (an exosome story step: 18.8 → 0.02 ms) (#2022)
- A frame of a snapshot transition no longer builds every evaluated node's param definition to find its dependencies
  (exosome story: 4.6 → 3.7 ms per frame) (#2022)
- Playing a trajectory updates the model in place and keeps the custom properties that frames of the same topology
  share; every frame disposed their assets (11.5k atoms, the default preset: 13.2 → 9.5 ms and 8.9 → 4.4 MB allocated
  per frame) (#2022)
- With a focus, a trajectory frame is one state update: the focus representation committed a second one per frame, and
  disposing the plugin right after a frame threw in the focus interactions (#2022)
- A trajectory frame recreates no state cell: the structure's properties, the static components and the overpaint,
  transparency, substance, emissive, clipping and wiggle layers update in place, and the components share the new
  frame's root structure (root-level properties computed once per frame, not once per component) (#2022)
- `Structure.remapModel(m, parent?)` takes the parent already remapped (#2022)
- A representation update that changes the representation's own params but neither the structure nor the themes' params
  keeps the color and size themes (an MVS frame changing opacity or emissive: exosome story 3.7 → 3.0 ms per frame)
  (#2022)
- A playing trajectory commits a state update only on the ticks that show a new frame; the ticks in between went through
  the task manager and toggled the busy state (#2022)
- A trajectory frame without a selection no longer clears the selection marks of every representation (#2022)
- The state interpolation animation updates a node only when its interpolated params change (it updated every node that
  differs between the snapshots on every tick) and matches the snapshots' nodes by ref in linear time (#2022)
- The overpaint, transparency, substance, emissive, clipping and wiggle bundle layers below a representation are not
  applied again when the representation updates and their layers and structure are unchanged (#2022)
- A snapshot transition ends on its last frame also when that frame is shorter than an animation tick (#2022)
- A visual checks its render object for another graphics context's resources once per context, not on every update
  (exosome story: 3.0 → 2.1 ms per frame) (#2022)
- A static component of whole units shares the root's units on a trajectory frame, so their boundaries and lookups are
  computed once per frame (#2022)

### Many structures in one scene

Measured with up to 500 separate entries of 1.2k–11.5k atoms in one plugin (`tests/src/pipeline/many.ts`, loads in one

data transaction as `OpenFiles` does), before merging #2008 (whose StructureInfo and measurement changes

overlap two of these). Loading 500 to a full scene: 74 s → 16 s; the representation presets alone 60 s → 10 s,

allocating 72 → 4.2 GB.

- State updates with more than one edit (a preset's component and representation, an empty component deleted) no longer
  walk the whole state tree twice: the reconciler takes deletes and update roots from what the builder's tree recorded
  (`StateBuilder.EditInfo.edits`), the same as the whole-tree diff, which still runs after an update that threw (core)
- The structure info behavior (model and structure indices) keeps its root models and structures instead of walking the
  state for each created model or structure (on top of #2008's skip for other objects): model and structure creation for
  500 entries 7.1 s → 0.36 s
- `updateFocusRepr` (every representation preset) skips themes the focus representation already has; its behavior update
  walks the state once and commits nothing without focus representations. Such an update no longer clears the data
  state's undo history as a side effect
- SelectLoci no longer marks an empty selection on every representation for each representation created
- The volume and particle hierarchies skip their walk while the state has no volume or particle list: with #2008's
  measurement sync, a single theme change, overpaint or removal with 500 structures 122–435 ms → 45 ms; overpaint of all
  6.9 s → 0.19 s

### State performance, snapshots and labels

- `StructureInfo` walks the tree for the max model index only when a model or a structure is created or removed, not for
  every created object; a removed model lowers the max at once, and a model or structure replaced in place (another
  frame) gets it at once (100 structures: first overpaint over all 101 → 39 ms, transparency 79 → 16 ms)
- The measurement manager's sync, on every state change, searches the tree for the measurement group once per tree
  instead of six walks (none when there is no group); it still reports an update on every sync, as before
- `managers.snapshot.setNavigator({ applyKey, applyNext, applyId })` routes the manager's `applyKey` / `applyNext` / new
  `applyId` (the keyboard's first and last; with no snapshot they do nothing instead of throwing) through a host's own
  path (unset: as before), and `clearCurrent()` marks no snapshot current
- Character references in snapshot descriptions and hover labels are the characters they name: `&#x2B05;`, `&nbsp;`,
  `&mdash;`, `&Aring;` no longer show as written (code stays literal)
- Bold and italic hold links and code: a story's `**[heme group](!query=…)**` is a command link again, not its source
- Core: `@molstar/core/util/html-entities` (`decodeHtmlEntities`), one DOM-free decoder for numeric and common named
  references, used by core's markdown parser
- Performance: a hover or click marks only the representations of the hovered structure (and its equivalent copies), not
  every representation in the scene (200 structures: hover 1.7–2.1 → 0.40 ms, select 1.8–3.7 → 0.25 ms per event);
  representations can report the structure roots they mark (`Representation.getStructureRootHashes`)
- Performance: deselecting all (a click on empty space) visits only the representations that were highlighted or
  selected (200 structures: 12.6 → 0.6 ms)
- Startup: `ElementSymbol` memoizes the symbols it reads (at most 4096) instead of a table of 242k strings built when
  `@molstar/model` loads: every app, test worker and future worker starts with 22 MB less heap (35.3 → 13.3 MB after
  importing `PluginContext` + `DefaultPluginSpec` in Node), and that import is ~2× faster
- `StructureInfo` visits the root models only when a root model is created or removed, not for every component; the
  measurement manager keeps its group from cell events instead of searching the whole tree on every state change. 500
  structures: showing them all ~6 % faster; changing the theme, overpaint or removing one structure 58 → 46, 57 → 37, 52
  → 37 ms
- `LociLabelManager` labels highlights only for a consumer. While `behaviors.labels.highlight` has an observer, each
  highlight is labelled and sent as before; with none, its value is one reused object whose non-enumerable `labels` are
  the current highlights' labels, made when read. A provider's throw at such a read is reported as an unhandled rxjs
  error. Hover moves without a label consumer no longer run the label providers (a hover with a focus: 6,152 → 940 B a
  move).
- `LociLabelManager.refresh()` is new.

### The canvas, headless rendering and idle frames

- `PluginContext.attachCanvas3d(canvas3d, context)` attaches a canvas before or after a load, adding the representations
  that exist (rolled back if it fails); `detachCanvas3d()` detaches it keeping the scene. `initViewer` after a load now
  draws what is loaded.
- `behaviors.canvas3d.attached`: each canvas attached (`undefined` after a detach); particle tiles and the animation
  loop's wake follow the canvas attached now.
- `PluginContext.pendingWork`: what the engine started and has not finished (tasks, commands by id, focus
  representation, volume streaming, scheduled immediates and timers); `TaskManager.runningCount`,
  `PluginCommandManager.inFlight`.
- `@molstar/engine-headless`: the canvas host a plugin's `attachCanvas` takes, `CanvasHost` (`/canvas-host`, types
  only), and the headless renderer as one, `headlessCanvasHost` (`/headless-canvas-host`, Node), so any viewer on the
  engine shares it.
- `HeadlessScreenshotHelperOptions.graphics`: a headless plugin or screenshot helper draws with an existing WebGPU
  context (its drawing buffer resized to the canvas size) and leaves it when disposed: several headless renderers in
  turn on one device, its pipelines compiled once (the headless WebGPU tests share one a worker: their summed time 350 s
  → about 215 s)
- Every plugin path that changes the canvas props emits `events.canvas3d.settingsUpdated` (initial props, `clear(true)`,
  snapshot, transition-frame and snapshot-animation restore, canvas context props); new `PluginContext.setCanvas3DProps`
  and `setCanvas3DContextProps` set the props and emit. A direct `canvas3d.setProps` still emits nothing
- At rest in view, the canvas asks for no frames either: `PluginConfig.General.PauseLoopWhenIdle` (off by default) stops
  the plugin's animation loop once Canvas3D has been idle for 250 ms (`Canvas3D.isIdle`: nothing drawn, committed, in
  transition, animating or picking) and starts it on `Canvas3D.wake` (input, a requested draw, a scene, camera or props
  change) or a state animation.

### Snapshots, components and state actions

- `PluginStateSnapshotManager.serialize` takes `extra` (files in a `.molx` beside `state.json`, top-level fields in a
  `.molj`), and `open` returns what it did not use, so a host can keep its own data in a session file.
- The snapshot manager's `getStateSnapshot` and `serialize` take `keepList` (the current scene without changing the
  list)
- `PluginState.registerCustomState(key, { get, set })` lets a component keep its own state in plugin snapshots
  (`snapshot.custom[key]`): saved by `getSnapshot`, restored by `setSnapshot` after the data tree (`undefined` when the
  snapshot has no value), carried by snapshot manager entries and `.molx` / `.molj` sessions
- `PluginState.snapshotApplied`, each snapshot `setSnapshot` applied (before its on-load commands): what tells a story's
  step shown from an edit of the snapshot list.
- `PluginAnimationManager.stop` waits for a frame under way: applying a snapshot during another's transition no longer
  lands that transition's frame over the new snapshot (stepping through an MVS story showed the wrong scene).
- `StructureComponent` (a static one: the presets' Polymer, Water, …) takes a new label on update (it returned Unchanged
  before reaching the label, so a rename did nothing).
- The trajectory animations take `refs`, the frame cells to step (empty: all, as before).
- V5's custom model and structure properties transformers set a property back to its defaults when their params drop it
  or the node is removed, and skip a property no longer registered (an unmounted extension) instead of failing.
- Volume streaming reads a camera model (`VolumeStreaming.setCamera`, the canvas by default) and needs no canvas; a
  stream that goes drops its queued query, aborts its read and keeps nothing.
- [Breaking] `StructureComponentManager.setOptions` moves only the representations that had the previous value of a
  changed option; one given its own value keeps it. `reset` writes options to every representation;
  `reprOptionOverrides`, `reprHasOption`, `applyReprOption`, `reprOptionValue` read and write a representation's
  options. Representation presets give their representations the material, clip objects, interior and animation of the
  options, as `addRepresentation` does.
- `TransformShapeProvider` (plugin, `state/transforms/shape/transform`): a shape moved and turned as a whole, its
  instances' transforms premultiplied; a shape representation is made anew where its provider's transform changes,
  updated in place otherwise.
- Volume streaming: a state that streams other maps than the one before (an MVS state with `molstar_volume_streaming`,
  then another that streams an EM map) recreates the streaming behavior instead of failing with "Cannot destructure
  property 'emDefaultContourLevel'" (#2023)
- Download Structure from ModelArchive reads `modelarchive.org` (`www.modelarchive.org` does not answer a browser's
  cross-origin request, so the download failed).

### Fixes

- [5.x] Fix unit transforms (Unwind Assembly, Explode) not moving the representations whose symmetry groups are not the
  structure's own (e.g. with `includeParent`): their units' transforms are now found by unit
- [5.x] Fix clearing unit transforms (`unitTransforms: null`) leaving the units at their last transforms

## Plugin UI

- [5.x] Keep molecular files selectable in the mobile Safari file picker (iOS and iPadOS).

## MVS

### MVS selectors through model indices

- New MolQL generator `element-schema` (`structure.generator.element-schema`, `sel.atom.element-schema` in MolScript)
  with the data symbols `schema-item` (`structure.type.schema-item`) and `empty` (`core.type.empty`, `empty-value`): it
  resolves tables of `StructureElement.SchemaItem` rows (`label_asym_id`, `auth_seq_id`, `beg_label_seq_id`, ...)
  through the indices of the model instead of testing every atom for every row, as a single set. 1000 rows on a
  720k-atom structure take about 17 ms (seconds before), 10,000 rows about 130 ms. A table can be given as rows
  (`schema-item` for each) or by columns (one `schema-item` whose fields are lists); the compiler passes a list through
  as it is, so the cost of the expression does not grow with its size, and `Schema.toExpression` switches to columns
  from 10 rows
- `null` and lists of values (of `string`, `number`, `boolean` and `null`) are literals in the arguments of an
  expression (`null`, which is what JSON makes of `undefined` in a list, is a missing value)
- `StructureElement.Schema.toExpression`, `toLoci` and `toBundle` (`Loci.fromSchema`, `Bundle.fromSchema`) use it, and
  MVS does for the selectors given as rows of `component` nodes (the plugin's own components, which the classic UI can
  modify), inline tooltips and color layers. Annotation components, labels, annotation colors and tooltips, and
  primitive positions resolve rows through the same indices directly
- Code which reuses buffers between calls registers them with `ScratchMemory` (`@molstar/core/util/int-buffer`) under a
  context (`SchemaSelectionScratch` for the rows), which keeps what is small after each call, and
  `ScratchMemory.release(...contexts)` frees it (every context when none is named); MVS calls it when a load is done
- Rows are resolved the same way everywhere: a residue without `label_seq_id` (ligands, waters) no longer matches a
  `label_seq_id` range or `end_label_seq_id` as MolScript did (it read a missing value as 0), `atom_id` rows select
  every atom with that id, `operator_name` is supported in rows, JSON annotation values of the wrong type (`"10"` for a
  number) are converted (see [migration.md](migration.md)), and a range of `auth_seq_id` with
  `beg_auth_ins_code`/`end_auth_ins_code` is a range of residues in the order of the input file (new in `SchemaItem`,
  not in MolViewSpec yet)
- Components, layers and labels made from rows are named by what they select in a compact form (`A`, `A432`, `A:10-50`,
  `A, B, C`, `120 residues`) instead of a dump of the rows
- Annotation rows use reusable typed-array buffers, a sort-free range union, and paint each element once (later rows
  win, and the pass stops when every element has a row), so overlapping rows no longer cost the sum of their sizes: the
  union of 20,000 rows allocates 26 MB instead of 1.4 GB, and 20,000 overlapping rows take about 3 ms instead of 1.5 s
- The row indices are shared by the frames of a trajectory (10 frames of 720k atoms, 100 rows: about 800 ms to 150 ms),
  and rows without chain criteria (`residue_index`, insertion code, `comp_id`) use whole-model lookups instead of a
  lookup in every chain

### MVS load

- Expanding MVS animations into frames no longer uses `produce` (mutative): a compiled update plan (`ObjectMutator`,
  `@molstar/core/util/object-mutator`) copies only what changed; ~20× faster for long animations, identical frames
- `UUID.create22` is a random per-process prefix and a counter instead of a random id per call: ~70× faster, still 22
  URL-safe base64 characters and unique
- MVS animation frames are built without a `StateBuilder`, from a ref-hash cache, and reuse the transforms they share
  with the previous frame or their snapshot; frames keep a camera and canvas only with `include_camera` /
  `include_canvas`; subtrees a frame did not change are converted and loaded once and replayed after. What structure and
  model nodes collect from unchanged subtrees is cached. A node whose own inputs did not change replays its own
  transforms. Loading motm1 4× and exosome 5× faster than before this work, 4–5× less memory kept
- [Breaking] `@molstar/mvs/load-generic`: `UpdateTarget.update` and `UpdateTarget.commit` are removed
  (`UpdateTarget.updateState` for loading extensions); see [migration.md](migration.md)
- MVS animations with large color maps (thousands of keys interpolated as a whole): each distinct map is made once and
  shared by every frame and transition that has it; transform versions of large params hash from their parts. A story of
  22,546 frames over a 118 MB document loads in ~2.5 s (Node) instead of failing after minutes, keeping ~95 MB instead
  of 1.6 GB
- MolQL validation of MVS trees skips values that cannot hold an expression (color maps, coordinate lists): 0.8 s → 3 ms
  on that story
- MVS animation frames with `include_camera` / `include_canvas` take the same incremental path
- MVS: unchanged `download` subtrees of animation frames are replayed whole, the animated snapshot itself shares the
  frames' memos, and color fades repeated with the same maps share one plan
- MVS tree validation checks known value types without io-ts contexts (a sound fast path; `decode` still reports the
  errors): 1 s → 0.25 s on the 118 MB story

### Standalone MolQL and MVS authoring

- [Breaking] Language builders, symbol tables, text parsers, and transpilers move to `@molstar/struct-query-language`;
  executable query compilation and molecular `Script` operations stay in model
- `@molstar/mvs-builder/molql` exposes `MolScriptBuilder` and `compileScript` for MolScript, PyMOL, VMD, and Jmol,
  without loading the molecular query runtime or requiring plugin language registration
- MVS standalone validation and `mvs-validate` reject malformed MolQL, unknown callable names, and invalid argument
  names using symbol-definition tables; custom vocabularies use an explicit lookup
- `mvs-validate` reports file/expression paths and continues checking later inputs after malformed JSON or file errors
- [Breaking] Remove the duplicate `@molstar/mvs-builder/expression` module; use
  `@molstar/struct-query-language/language/expression`

### Fixes

- A `clip` plane whose normal points straight down (antiparallel to +y, e.g. `normal: [0, -1, 0]`) clips the lower half
  again, instead of turning into an upward plane and clipping the upper half

## Query language

- Fix atom-set `count-query` counting matches in the entire input instead of the current atom set (#2070)
- PyMOL selections can name objects and named selections through `TranspileOptions.resolveName`.
- Fix `not X` in PyMOL and VMD selections selecting nothing when `X` selected nothing (`not hydro` in a structure
  without hydrogens).

## Extensions

### Video export

- [Breaking] Rename the MP4 export extension/package, public APIs and viewer option to video export; retain its
  serialized behavior ID
- Add a video renderer backend interface and make Mediabunny the default, with runtime-generated codec/container
  parameters
- Support all Mediabunny video codecs when an encoder is available, with quality/bitrate, FPS and advanced codec
  settings
- Native PD group presets provide Balanced (default), Fast preview, High quality and Smooth motion video settings;
  presets preserve the selected format and codec, with Automatic hardware selection; unsupported FPS/resolution disables
  rendering instead of silently replacing the codec
- Reject invalid API settings, accept fractional Mbps bitrates, and discover codecs supported outside the High preset
- Reuse codec discovery across formats and regenerate UI schemas only for resolution, FPS or format changes
- Keep H.264 WASM available through an explicit backend import for headless use; the MVS CLI continues to use it
- [Breaking] Encoded video results include data, MIME type and extension; backend settings replace top-level
  quantization
- Fix encoder cleanup on failure/cancellation, the extra terminal frame and swallowed headless file-write errors

### New extensions

- `@molstar/bond-orders-extension`: bond-order perception from 3D coordinates as a bond provider (see Model, Bond
  providers).
- `@molstar/screen-effects-extension`: screen effects written outside Mol\* (chromatic aberration, camera motion blur,
  colour grading, vignette, colour vision simulation, pixelate; see Graphics).
- `@molstar/shader-backgrounds-extension`: backgrounds drawn by a shader (see Graphics).
- `@molstar/command-language-extension`: PyMOL and VMD commands for the Struct\* viewer (see New packages).

## Apps

- The Viewer and the Mesoscale Explorer use WebGPU by default where the adapter has the features WebGL2 has
  (`graphics-backend=auto`, which stays on WebGL2 where blending into float32 targets is missing, e.g. older Firefox);
  `graphics-backend=webgpu` asks for WebGPU, `webgl` for WebGL (WebGL2, else WebGL1), `webgl2` and `webgl1` for that
  version only.
- [Breaking] The `preferWebgl1` option and `prefer-webgl1` URL parameter of the Viewer and the Mesoscale Explorer are
  removed: `graphicsBackend: 'webgl1'` (`graphics-backend=webgl1`)

## Servers and CLI

### ModelServer: memory leak and request handling

- The structure cache freed nothing: expired entries stayed in memory, every hit added a duplicate, and the size limit
  undercounted until the heap ran out (molstar#1816). 35 RCSB entries, 2 cycles, 512 MB cache, after the TTL and a full
  GC: 240 → 416 MB heap and 0.6 → 1 GB outside it retained, growing per cycle → back to the 28 MB baseline. The issue's
  3J3Q and 7ARV, left alone after the TTL: ~300 MB stayed → freed by V8 without a forced GC.
- `cacheMaxSizeInBytes` counts approximate memory (×2.5 BinaryCIF, ×2.8 text CIF, + 2 MB an entry; measured), not source
  bytes.
- Requests run at most `maxConcurrentJobs` (new, default 2) at a time; `maxQueueLength` is enforced (503 +
  `Retry-After`); jobs of clients that left are skipped; concurrent requests for an entry share one read; a model's
  structure and custom properties are built once per cached entry.
- Remote sources: `fetchTimeoutMs` (new, 30 s, body included) replaces a hard 500 ms to the first byte that failed most
  large RCSB entries (3J3Q, 7ARV); network errors are retried; 404 for a missing entry, 502 for a failing source.
- Status codes 400/404/500/502/503 (every failure was 404, bad parameters 500); graceful shutdown on SIGTERM/SIGINT;
  `model-server-query` exits when done.

### ModelServer: query-many bundles

- Security: web requests can no longer name the `_local_` data source, which took the entry id for a path or URL (any
  CIF or BinaryCIF file on the server read, any URL fetched); 400.
- Query-many honors `encoding`: `sdf`, `mol` and `mol2` came out as CIF. With `asTarGz`, one SDF (MOL, MOL2) file per
  `ligand` query, named by the query's new `filename`; the spec's `filename` names the archive. Without it, an SDF or
  MOL2 file with a record per query. A bad spec (ligand formats for other queries, an unknown encoding, no queries)
  answers 400 before anything is sent.
- Tar.gz entries are sized in bytes: non-ASCII text corrupted the archive from that entry on. `Encoder.getSize()` of the
  text CIF and ligand encoders is the UTF-8 size (`StringBuilder.getByteSize`, new).
- An empty archive is answered (it hung until the socket timeout); an error after the first entry aborts the response;
  consecutive queries of one entry read it once; atom tests of four or more fields matched nothing.
- JSON query params (POST bodies, query-many `params`) get the REST params' defaults, types and validation: without
  `radius`, `residueSurroundings` found nothing; `radius: 50` (REST allows 1–10) took the whole structure.

### Extended PDB ids

- [5.x] VolumeServer and ModelServer: `idNormalization` config prop (`--idNormalization TYPE MODE` and
  `--idNormalization SOURCE MODE`): rewrites request ids of a VolumeServer type or a ModelServer source before `idMap`
  or `sourceMap` maps them to a path. `pdb-extended` turns legacy PDB ids into extended ones (`1ABC` → `pdb_00001abc`),
  so storage named by extended ids (e.g. `x-ray '/data/${id.substr(9, 2)}/${id}.mdb'`,
  `pdb-bcif '/data/${id.substr(9, 2)}/${id}.bcif'`) serves requests by either id; `pdb-legacy` does the reverse for
  storage still named by legacy ids. An unknown mode fails at startup. VolumeServer 0.9.8 (ported from #2085)
- Other ids are passed through: lowercased by the VolumeServer, as given by the ModelServer, as before. The PDB id
  helpers are shared in `@molstar/common-server/normalize-id`

## New packages

Three efforts of v6 ship as packages for the first time; their changes before this release are not listed one by one.
What they changed in the shared libraries is listed in the areas above.

### Struct\*: `@molstar/struct-plugin`, `@molstar/struct-viewer` and the `apps/struct-viewer` app

- Struct\* is the new structure viewer, marked beta until people have tested it; it aims to replace v5's viewer, which
  stays available.
- `@molstar/struct-plugin`, the headless plugin on the Mol\* engine: `createStructPlugin` composed from features,
  extensions and overrides; commands as undoable steps (groups, gestures, `history.*`) behind a typed `plugin.api`;
  edits as optimistic transactions (a drag is one undo step and rolls back with its reason when refused); a coded log;
  behaviors and events; a read policy by origin over the assets port; sessions (with a translator of v5 sessions),
  snapshots, links and playback; presets, themes and style layers; a format registry with lazy formats and loads by
  entry, URL, data, files, trajectory, MolViewSpec and SeqViewSpec; volumes and density streaming, particles, shapes,
  the unit cell, clipping, moving a model, superposition and the state tree; an extension host with lazy stubs;
  `MinimalStructPluginSpec` and `DefaultStructPluginSpec`; `@molstar/struct-plugin/testing`.
- `@molstar/struct-viewer`, its default UI on `@molstar/ui` (`createStructViewer`, `StructViewerSpec`): Home with load
  wells carrying v5's options, Scene (a tree of the scene and an inspector of the picked row), a command menu (⌘K) whose
  sentences complete targets, the Selection panel (color, transparency, glow and material layers, Show as, components,
  measurements, clipping with 3D handles, superposition, focus, moving by hand), Export (images with crop and tiling
  past the device, the camera, sessions, models, geometry), Settings with every v5 canvas setting, Help with keys to
  change, History and the Log, Snapshots and the Story card, a sequence band above the canvas (Seq\*), volumes, particle
  lists and the state tree.
- Hosts: a viewer in any element by one call (`createStructViewerHost`, v5's `Viewer.create` options mapped), the
  `<struct-viewer>` custom element, every v5 viewer URL parameter read as v5 read it, and `struct-viewer.js`, one ES
  module with every lazy part inlined.
- Mol\*'s extensions in the viewer, loaded on first use: PDBe, RCSB, wwPDB, Zenodo, G3D, backgrounds, ANVIL, DNATCO, SB
  NCBR (partial charges, tunnels), Kinemage, Model Archive (pLDDT and QMEAN presets, the PAE plot, PAE fetched from
  AlphaFold DB), assembly symmetry, video export, geometry export and debug helpers; each extension's `./struct-plugin`
  and `./struct-viewer` entries. `@molstar/command-language-extension`: PyMOL and VMD commands in the command menu and a
  Console tab, with script files (`.pml`, `.tcl`, `.vmd`), each run one undo step.
- Docs in Storybook (Struct\* › Viewer › Docs: Introduction, Principles, Features, Concepts, Extending, Embedding,
  Performance).

### Seq\*: `@molstar/seq-core`, `@molstar/seq-viewer`, `@molstar/seq-ext-rondo` and `@molstar/seq-render-cli`

- SeqViewSpec, a language for sequence views as a tree (JSON, printed as S-expressions, MessagePack), over one
  coordinate model where data on one system shows on every system it maps to; a builder (`createSeqSpec`), queries,
  patches and stories; language 0.14.0 at this release.
- `@molstar/seq-core`: a source protocol read region by region (tiles, levels, summaries) with a byte-bounded store;
  readers for FASTA and its index, aligned FASTA, Stockholm, Newick, records (TSV, CSV, JSON, MessagePack), GFF3 and
  GTF, the BED family, bigWig, VCF by tabix, GenBank and mmCIF; archives (`.seqx`); specs and data read as untrusted
  input, bounded before the work starts; SVG and PNG export (`renderSvg`, `renderPng`), headless.
- Layers and layouts: letters, ranges, values, variants, secondary structure, rulers and numberings (Kabat, IMGT),
  logos, alignments' rows with their tree, pairs (arcs, chords, dots), grids (dot plots, PAE), matrices, bands and
  frames; tracks, a text layout for ESPript-like figures, rings, and blocks for complexes and genomes, with bridges
  between sections and navigators.
- `@molstar/seq-viewer`: `createSeqViewer` composed from an explicit spec, DOM-free models and a Canvas2D backend;
  selection, highlight channels and a keyboard cursor carried across linked sections, hover cards, legends, track
  headers, editing with undo, and an accessible SVG export; `linkStructure` and `linkHost` link it to a structure viewer
  both ways. Performance on 3-million-position fixtures: pan and zoom frames under 2.3 ms.
- `@molstar/seq-ext-rondo`: a genome ring of links bundled into ribbons. `seq-render` (`@molstar/seq-render-cli`): a
  spec file to SVG or PNG.

### `@molstar/ui`: the shared UI

- `@molstar/ui/dom`: a JSX DOM runtime on `@molstar/core/reactive`, with no virtual DOM: components run once, states
  update the nodes they bind; scopes, keyed and time-sliced lists, one animation frame a page, work queues.
- Foundations (design tokens `--msui-*`, type on a 4px grid) and components: buttons, tooltips, selects, popovers,
  context menus, a color picker, virtual lists and trees, legends, Markdown, toolbars, segmented pickers and swatches,
  an iso level control and a transfer function editor, and the params form.
- Commands and the command menu; the shell (views placed by one docking model, the rail, bands, a split stage, layouts
  kept and undone); the stage (toolbar line, hover label, status, selection bar); log, status, history and playback as
  DOM-free models that work headless; React bindings (`@molstar/ui/react`); accessibility checked with axe-core.
