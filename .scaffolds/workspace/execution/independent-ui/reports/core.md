# Core, io, model and the build: what to change

Checked against `upstream/library` at `51e60324c`, by reading and searching. I ran no tests or builds. Where a line says
"checked in Node", I ran a one-line script outside the repository.

`repr/` stands for `packages/core/src/repr/`, `seq/` for `packages/seq/core/src/`.

## The order, inside one pull request

| Step | Change | Needs | Size | Risk |
|---|---|---|---|---|
| 1 | No dependency cycle, and a check for it | – | small | low |
| 2 | A long integer in text is read exactly; what each schema type does with it | – | medium | medium |
| 3 | The readers in Seq\* that expect a number | 2 | medium | medium |
| 4 | The same exactness in JSON | 2, 3 | medium | medium |
| 5 | A column of 64-bit ids (`uint64`) | 2 | medium to large | medium |
| 6 | An mmCIF assembly read without its targets skips their sites | – | small | low |
| 7 | A bad NDJSON line is an error with its line number | – | small | low |
| 8 | DOM tests keep their parsed style sheets | – | small | low |
| 9 | A written rule for prebuilt WebAssembly | – | small | none |

Steps 2 and 3 must land together: after step 2 alone, some Seq\* code throws. Steps 6 to 9 can go in at any point.

**v5.** Nothing here breaks a published v5 API. `repr/`, `data/cbor/` and typed columns are not in the tag `v5.14.0`. Step
7 changes how a v5 function fails (see there).

---

## Step 1. The dependency cycle

Counting every kind of dependency, the 94 packages hold exactly one cycle. At run time there is none.

| Link | Kind | Where |
|---|---|---|
| `engine-headless` → `geo-export-extension` | dev only | `packages/engine/headless/package.json:49` |
| `geo-export-extension` → `struct-plugin` | dev and optional peer | `packages/extensions/geo-export/package.json` |
| `struct-plugin` → `engine-headless` | dependency | `packages/struct/plugin/package.json:84` |

Removing the first link leaves no cycle of any kind. Two test files in `packages/engine/headless/src/_test/` are its only
users; both subclass `MeshExporter`:

- `webgpu-isosurface-lines.test.ts`: import :54-55, exporter :174-203, test :607-672
- `webgpu-merged-arena-surfaces.test.ts`: import :62-63, exporters :95-161, tests :997-1035 and :1266-1316

**Change.**

1. Move those three tests, their exporters and the few helpers they use to
   `packages/extensions/geo-export/src/_test/webgpu-arena-export.test.ts`.
2. Give `geo-export` the dev dependencies they need (`@molstar/engine-headless`, `@molstar/model`). Drop
   `geo-export-extension` from `engine-headless`. Update the lock file.
3. The moved file loads `webgpu` by name (`import('webgpu')`), as
   `packages/struct/plugin/src/features/export/_test/image-webgpu.test.ts:18-39` does. `vitest.config.ts` finds WebGPU
   tests by that text; one that reaches Dawn another way is skipped in every job.

**The check.** `scripts/workspace/release-rules.mjs:155-156` already refuses cycles, among run-time dependencies only.
Pass `DependencyFields` (`package-graph.mjs:25`) in place of `RuntimeFields`. It runs in `pnpm version:check`. Add a line
to the root `AGENTS.md`, under "Packages release together".

**Test.** A dev-only cycle is refused. The moved file's name appears in the WebGPU job's log.

---

## 64-bit ids: where this lives, and the rules

It is in `@molstar/core/repr`: its text reader, its codecs, its schema and its columns.

A JavaScript number is exact only to 2^53 − 1. Past that, two neighbouring ids such as `720575940623626001` and its
successor can become one, with no message.

- **An id is a name.** It is compared, looked up, sorted and printed. Never added, averaged or used as a size.
- **One form an id**: a number while `Number.isSafeInteger` holds, else a bigint. So 2^53 is a bigint.
- **`5` and `5n` are never two ids.** The tree does tell them apart (`Object.is`; the hash, `repr/tree/hash.ts:285`), and
  keeps doing so, because it keeps what it was given. Ids go through one helper that gives the one form.
- **Sort with `<`, never `a - b`**: a bigint minus a number throws.
- **The range is 0 to 2^64 − 1.**

---

## Step 2. Text, and the schema types

**Today.** `readWord` (`repr/tree/atoms.ts:98`) returns `Number(word)`, so a long integer is rounded silently. Both text
readers use it (`repr/codecs/sexpr/read.ts:57,217`, `repr/tree/address.ts:554,624`), so one change covers files and
addresses.

| Where | Change |
|---|---|
| `atoms.ts:98`, reading | Digits with an optional sign, whose number is not exact: `BigInt(word)`. A point or an exponent still means a number |
| `atoms.ts:231`, printing a bigint | Past the exact range: bare digits. Inside it: with `n`, as today |
| `atoms.ts:212-216`, printing a number | A whole number past the exact range prints with an exponent |
| `repr/codecs/sexpr/print.ts:79` | The same for a 32-bit float |
| new `repr/tree/ids.ts` | `integerId(v)`: the one form of an id, or undefined when `v` is none |
| `repr/patch/language.ts:148,335` | A list of row values may hold a bigint; today the patch is refused |
| `repr/schema/docs.ts:65` | Print a bigint with `printAtom` |

**Why the number printer changes.** `2**60` prints today as `1152921504606847000`. Under the new rule that text is a
bigint, another value. `1.152921504606847e+18` reads back as the same number. Checked in Node on 200,000 random doubles
and 200,000 numbers past 2^53.

**Hashes do not move**: the hash writes numbers its own way (`hash.ts:277`). Only a document that held a rounded integer
gets a new one.

### What each schema type does with a long integer

Today no declared type but `any` lets a bigint through (`repr/schema/checker.ts:326-340`).

| Type | A bigint | What it says or does |
|---|---|---|
| `number` | **admits**, as the nearest number | As today. A measured value loses nothing it had |
| `integer` | **refuses** | "This integer is too large to be exact here (past 2^53 − 1)". Today it is rounded silently |
| `integer` with `long: true` (new) | **admits**, in the one form | For ids. `min` and `max` still apply |
| `any` | admits, as it is | The reader of the slot decides (step 3) |
| `string`, `symbol` | refuses | As for every number. Add a hint: "quote it to write it as text" |
| `quantity`, and `number` with a unit | the nearest number | `720575940623626001 nm` is a measure |
| `boolean`, `bytes`, `ref`, `node`, `record`, `map`, `list` | refuses | As today; `list` and `map` ask their item type |
| `union` | the first member that admits it | `normalize.ts:262-264` skips bigints here ("never changed"): that shortcut must go, or a `number` member keeps a bigint |
| `column` of an integer type, 32 bits or less | refuses | As today: out of range |
| `column` of a float type | the nearest number | `repr/tree/column.ts:303-335`, both `toColumn` and `columnMisfit` |
| `column` of `category` | refuses | As today: it takes strings |
| `column` of `uint64` | admits | Step 5 |
| `table`: an undeclared column | admits | A plain list or a column, as today |
| `table`: its key | compared in the one form | `checker.ts:482-492` uses a `Set`, where `5` and `5n` differ |

**Tests.**

- Words of 15 to 20 digits, both signs, at 2^53 − 1, 2^53 and 2^53 + 1; with a point, an exponent, a unit. The pattern
  oracle in `repr/tree/_test/words.test.ts:38-44` needs the new rule.
- Two ids one apart: different text, different hash, not equal, each found by its address.
- `2**60`, `1e20` and the largest double stay numbers, alone, in a float column and in a quantity.
- The table above, a case a row, through validation and normalization.
- `integerId`: `5`, `5n`, −1, 1.5, 2^53, 2^64 − 1, 2^64.
- The pinned hashes unchanged. The reader's fixture re-recorded for `12345678901234567890n`, which now prints bare (also
  `repr/codec/conformance.ts:117`).

---

## Step 3. Who reads these values and expects a number

**How a bigint gets there.** Declared params are safe after step 2. Four doors stay open:

1. a slot typed `any`: inline data (`seq/lang/language.ts:277`), and a theme's compared value, domain end and colour list
   (`seq/lang/theme-language.ts:32,38,83`);
2. an undeclared column of a table, given as a plain list;
3. a query or an address (`(item :id 720575940623626001)`), which no schema normalizes;
4. another namespace's params and custom data, which core does not check.

I searched Seq\* core, viewer and ribbons for `typeof … 'number'` (157 places), `JSON.stringify`, sorts, typed-array
copies and column casts, then read each one that a door reaches.

### Throws

| Where | When | Guard |
|---|---|---|
| `seq/theme/compile.ts:555` (`ruleLabel`, `JSON.stringify`) | A theme rule compares with a long id: compiling the theme throws | `printAtom` |
| `packages/seq/ext-rondo/src/ribbons.ts:248` (`JSON.stringify` of the colour theme) | The same rule on ribbons | Key by core's hash |
| `seq/story/store.ts:33` (`sizeOf`) | A story's steps are stored over a spec holding one anywhere | A replacer that gives its digits |
| `seq/theme/compile.ts:515-530` (`resolveDomain`) | A theme domain's end is a bigint: it is passed on as a number, and the scale's arithmetic mixes the two | The nearest number, here |
| `seq/theme/compile.ts:157,163,170` | The same messages, for a tree not normalized | `printAtom` |

### Wrong with no message

| Where | What happens | Guard |
|---|---|---|
| `seq/theme/compile.ts:357-375` (`same`, `ne`, `one-of`) | A field gives a long id as text, the rule holds a bigint: `eq` is never true, `ne` never either | Turn a bigint in a rule into its digits when compiling |
| `seq/lang/theme-check.ts:169` | The compared value has no type, so a mismatch is not said | Count it as text |
| `seq/render/filter.ts:23-28` | `(item :id …)` with a bigint never matches the field's text | The same digits |
| `seq/query/forms.ts:283-288` (`fits`) | Matches a raw bigint, not one held as text (a list column of ranges becomes text, `resolve/model-entries.ts:424-428`) | Compare digits when either side is a bigint |
| `seq/resolve/held.ts:79` | A pair's long id becomes null: gone from tooltips, themes and queries | Give its digits |
| `seq/view/templates.ts:31` | A template's order or filter reads it as absent | Give its digits |
| `seq/data/records.ts:485-495` (`numberOf`), `:1157` (`cellNumber`), `:1085` (`isFlat`) | A measured value in inline data becomes NaN, or the matrix is not seen as flat. Today it is rounded | The nearest number |
| `seq/data/records.ts:595-599` (`fieldType`) | The first cell decides: a short id first makes the column floats, and every long one NaN | Any bigint in the column makes it text |
| `seq/io/structure-nodes.ts:314` | A value over positions is missing | The nearest number |
| `seq/render/values.ts:144,785-786` | A bigint domain end is taken for an open one | The nearest number |

### Refused, with a message

| Where | What it says today | Change |
|---|---|---|
| `seq/query/expressions.ts:75-83` (`coerce`) | "takes a word", "takes an integer" | For a word its digits; for a number its nearest; an integer stays refused |
| `seq/query/genome-forms.ts:21-26` | "takes a name", without the "quote it" hint | Test for a bigint beside the number |
| `seq/query/forms.ts:121` | "A numbering is named by a word" | Its digits |

### Already rounding ids, even as text

Not caused by this change, but the same fault. An id given as **text** is still turned into a number for order and
display: `numericValues` (`seq/render/rows-model.ts:710-724`, used at `rows-lay.ts:586` and `rows-columns.ts:240`) and
`fieldOrder` (`seq/render/members.ts:116-125`). A row column then shows the rounded id. **Guard**: values are numbers only
if each whole one is exact; else text.

`seq/data/alignment-source.ts:114-120` keeps numeric row fields as 32-bit floats, exact only to 2^24. Use 64-bit floats.

### Fine as they are

- `query/elements-form.ts:70` and `query/items.ts:93` stringify only values `coerce` has passed: numbers and text.
- `seq/lang/bounds.ts:164`, `data/records.ts:523`, `render/tooltips.ts:612-619`, `render/channels.ts:259` and
  `render/items.ts:121` handle or print a bigint.
- Casts of declared columns to numbers (about 40, in `lang/check*.ts` and `resolve/`): the schema refuses another element
  type (`checker.ts:431-440`).
- Numeric sorts: all sort positions, ranks or offsets, none an id, except the two named above.

### Struct\*, io, model, the command line

| Where | Finding |
|---|---|
| Struct\* sessions | Every param of the session language is `any` (`packages/struct/plugin/src/session/language.ts:49,78`), so the schema protects nothing. But the engine has no bigint params, and the file is read with plain `JSON.parse`, then `fromJson` (`session/io.ts:118,124`). **Leave that as it is**: numbers stay numbers. Say why in a comment |
| `session/document.ts:59`, `v5.ts:188`, `write.ts:180` | `JSON.stringify` on engine params: would throw on a bigint, none reaches it. `session/values.ts:55` admits one: report it as dropped instead |
| Struct\*'s other uses of `repr` | Types, spec building and patches: no arithmetic on atoms |
| io | One file, a re-export (`packages/io/src/repr/msgpack.ts`) |
| model | Does not import `repr`. `element/schema.ts:79` already allows a bigint |
| `cli/seq-render/src/cli.ts:86-90` | Hands the tree to Seq\*: covered above |

**Tests.** One spec with a long id in each open door: a pairs column, a ranges column, inline records, a theme rule, a
filter, a query, a template and a story. It must draw, find the right one of two neighbours, and show every digit.

---

## Step 4. JSON

Two faults today, and **they must be fixed together**.

1. `parseJson` (`repr/codecs/json/json.ts:203`) uses `JSON.parse`, which rounds.
2. The writer writes `1e20` as `100000000000000000000` (:139-142, :194-196). Once the reader is exact, that would come
   back as a bigint.

**Change.**

- **Writing**: a whole float past the exact range is `{ "$number": "1e+20" }`. The tag exists for NaN and the infinities
  (:70). `decodeTag` (:395-403) and `$q` (:415-423) accept the new values. Bigints stay `{ "$bigint": "…" }`.
- **Reading**: when the text has a run of 16 or more digits, parse with a reviver that reads the number's own text
  (`context.source`). Otherwise as today.
- **An engine without `context.source`** gives an issue, never a rounded value.
- **Deep nesting**: a reviver overflows at a depth plain parsing survives (20,000, checked in Node). Report
  `repr.tree.depth_exceeded`, not "not JSON".

**Cost.** 6 ms becomes about 200 ms for 300,000 numbers (one run in Node), only for a text with such a run of digits.

**Left alone.** CBOR already reads a long integer as a bigint. MessagePack refuses 64-bit integers from other writers
(`packages/core/src/data/msgpack/decode.ts:333`, as in v5); nothing needs them yet.

**Tests.** The values of step 2 through all four codecs; a string of 20 digits; deep nesting; a stand-in parser without
`source`; a Struct\* session with a param of `1e20`, saved and opened.

---

## Step 5. A column of 64-bit ids

**Today** a `BigUint64Array` is no column (`repr/tree/column.ts:107-120`), so such ids are a list of values.

**Change.** A type `uint64`, kept apart from the numeric columns: code for those does arithmetic, and `bigint * 2` throws.
Its items are read in the one form of an id.

| Where | What |
|---|---|
| `column.ts` :16-40, :66-120, :190, :303+ | The type, its constructor, range and items. Its own branch in `integerRange` and `toColumn`, or it is taken for a float |
| `column.ts:260-274`, the hash | Append `uint64` **last** in the list of types: a type's place is part of the hash |
| `repr/codecs/msgpack/msgpack.ts:76-128,336-347` | Extension code `0x1e`, the first free one |
| `packages/core/src/data/cbor/typed-arrays.ts:28-70,102` | Tags 71 and 67 become readable. Signed 64-bit stays refused |
| `json.ts:145-161,444-471` | A number while exact, else `$bigint` |
| `repr/codecs/sexpr/read.ts:89,751`, `print.ts:173-190` | Reading, printing, eliding |
| `repr/patch/rows.ts:42-44,117,169-176` | Types only |
| `repr/schema/check.ts:203-205`, `language.ts:200-229`, `type-names.ts:13` | A declared column; a missing value is refused |

**Seq\* accepts any core column type, so it needs guards in the same step.**

| Where | Effect | Guard |
|---|---|---|
| `seq/data/seq-format.ts:144` | Accepts `uint64` from a file by itself | Refuse by name for now |
| `seq/data/records.ts:593-658` | Its own list of constructors lacks it: throws | Make the field text |
| `seq/lang/theme-check.ts:41`, `theme-builder.ts:87`, `resolve/held.ts:82-85`, `render/channels.ts:262+` | Take every typed column for numbers | Treat it as text: a colour scale over ids means nothing |
| `seq/resolve/model-entries.ts:429-432`, `resolve/model-entries.ts:266`, `render/members.ts:56` | Copy the items out as raw bigints | Give the one form |
| `seq/data/tables-columns.ts:47,62` | Works through core's constructor; the types say numbers | Types |

**Tests.** The column joins the conformance language, so every codec runs it. Also: a view at an odd byte offset, both
CBOR byte orders, set, diff and merge of rows, an id as a table's key, the pinned hashes of the other types, the Seq\*
guards.

---

## Step 6. An mmCIF assembly without its targets

`createParticleListFromMmcifAssembly` with `resolveTargets: false` drops the targets
(`packages/model/src/formats/particles/mmcif.ts:614`) but still does their work: `getAtomSiteGroups` (:164, called at
:484) walks every atom twice and fills positions, radii and elements for each.

**Change.** A flag on `getAtomSiteGroups`. Without the sites, keep the centres and the largest distance from each, and
allocate no arrays. Check whether the second caller (:743) should follow the same option.

**Test.** Poses and radii are equal with and without; without, no sites are made. Existing case:
`_test/mmcif.test.ts:547`. The function is published in v5: its signature and result stay.

---

## Step 7. A bad line in CryoET NDJSON

`packages/io/src/reader/cryoet/ndjson.ts:80` parses each line with a bare `JSON.parse`. A broken line throws the engine's
message with no line number, though the reader's other failures are returned errors.

**Change.** Return the reader's error with the line's number. A file with no readable record stays an error (:88): the
design note `annotation-lines.md` decides that.

**v5.** `parseCryoEtDataPortalNdjson` throws the same way in v5. Code that catches the throw now gets an error result:
say so in the changelog entry.

---

## Step 8. Style sheets in DOM tests

`packages/ui/core/src/styles/registry.ts:59-120` removes a sheet with its last user, right in an app. In jsdom every mount
then parses the sheets again.

**Change.** A helper in `packages/ui/core/src/testing/` that holds the sheets for one test file. A file asks for it; not
everyone, since several tests check that styles do go (`styles/_test/jsdom-sheets.test.ts`,
`testing/_test/sheets-canary.test.ts`, `packages/struct/viewer/src/_test/theme.test.ts:167`).

**Measure one large file first.** I have no number for the gain. If it is small, drop this step.

---

## Step 9. Prebuilt WebAssembly

The build has no Rust step and needs none: the app build copies a dependency's `.wasm` beside the entry with its licence
(`scripts/esbuild/app.mjs:404+`). Add a short rule to the contributing guide: a prebuilt binary comes from its own
package, which says its source, version, build command and licence.

---

## Not now

All true, but nothing in this repository uses them. Build each with its first user.

| Need | Today | Why wait |
|---|---|---|
| Asset sources that compose | Only the policy wrapper (`packages/core/src/util/assets-policy.ts`) | A design without a user |
| A range reader opened with an expected version | It gives its validators after opening (`util/assets-range.ts:22-36`) | Saves one page read |
| Ray against a distance field at a level, with closed faces | Neither (`math/geometry/distance-field-ray.ts:191`) | The faces touch the skipping logic |
| Rotations over typed columns | `Quat` works on its own objects only | Small; add with a user |
| Value noise equal on CPU and GPU | Only the hash (`data/util/hash-functions.ts:597-610`) | Half is graphics |
| A Zarr reader | None | Large; needs its own design |
| GenBank, GFF3 and bigWig parsers in io | In `seq/runtimes/`, reachable by subpath | Their messages are tied to Seq\* |
| BinaryCIF decoded in a worker | A field's `storage()` gives an array a caller can transfer | Mostly met |

## Questions for the maintainer

1. **Should bare digits past 2^53 mean a bigint?** Recommended: yes. The alternative, refusing them unless written with
   `n`, is stricter, but other tools do not write the `n`.
2. **Should an `integer` slot refuse one it would round?** Recommended: yes. A count or an id would be wrong.
3. **Add `long: true` to `integer`?** Recommended: yes, so languages do not each write the check.
4. **Only unsigned columns?** Recommended: yes, until a source has negative ids.
5. **`uint64` in Seq\* files: refuse for now?** Recommended: yes, until a source needs it.

## Not checked

- Needs already marked done in these packages.
- Seq\*'s stories, examples and tests were searched for these patterns only in part; I list none from them.
- Code that reads a value without any of the searched patterns (a plain `+` on an `any` value, for example) would be
  missed. The end-to-end spec in step 3 is there for that.
- How a 32-bit float past 2^53 prints today (`packages/core/src/util/number.ts:112`).
- Whether Seq\*'s theme checks run on a spec the schema has already refused.
