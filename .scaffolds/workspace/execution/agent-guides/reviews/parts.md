# Review: a view made of parts ([`drafts/cdn-and-call.md`](../drafts/cdn-and-call.md))

2026-12-24. **Run**: a throwaway core of about 300 lines with two fake plugins (one ideal, one that treats layers, representations, labels and themes as
the commands do), random trees, 12–21 s. **Read**: the code at the places cited, in a tree others were editing, so lines may move. **Asked**: two fresh
agents, one task each. Nothing ran in a browser or on the real plugin; what is reasoned and not seen says so.

**Verdict: the direction is ready for the author's decision, the text is not ready to build.** Parts as values, with lists that combine, is the right answer to
"everyone wants their different flavor of simple", and its laws hold. Three things under it do not yet: the update rule as written gives wrong pictures, today's
commands cannot keep its promises (order, taking away, one step, neighbours that stay), and only a page made by `mount` can use the parts.

## Must change

### M1. The update rule is wrong in five cases

Decision 1 › Updating: "compared … scope by scope", "an ordered part changed, or come between, runs the later ones of its kind again".

| Update | What the rule does |
|---|---|
| `structure('a', color('red'), color('blue'))` → the two swapped | Both are "that one": nothing runs, blue stays on top |
| `[structure('a'), color('red')]` → `[structure('a', color('blue')), color('red')]` | The scopes are compared apart: the new blue lies over the red beside it |
| `structure('a', superpose('R'))`, and `R` becomes another entry | `superpose` is equal by value: the old transform stays |
| `R` is taken away, or arrives late | The transform stays, or is never made |
| Two `superpose` in one structure, one removed | No rule says which counts |

**Do**: an ordered kind is one list for each structure, inside then beside. The first difference in it reruns the rest, undone in reverse first. A part that names
another structure depends on it and reruns when that one is new, changed or gone. The last `superpose` wins. With these the ideal plugin had no failure in 58,000 updates.

### M2. The commands do not do what the parts promise

Even with M1's rule, 4,145 of 15,000 close updates ended differently from a fresh mount.

- **Order.** `add-layer` on a place already colored replaces the value *where the old layer was* ([`layers.ts:568-574`](../../../../../packages/struct/plugin/src/features/look/layers.ts)).
  `color('red', 'chain A')`, `color('blue', 'ligand')`, `color('red', 'chain A')` leaves the ligand blue, on the first mount already. Removing the later of two colors on one place removes both.
- **Themes are no layer.** `representation.color-by` sets the theme of representations, and every layer lies over it. So `color('red')`, `color({ theme })` stays red: 46 % of random color lists with a
  theme came out wrong. It also finds only representations whose component *is* the target ([`targets.ts:75`](../../../../../packages/struct/plugin/src/features/look/targets.ts)):
  `color({ theme }, 'resi 45-60')` fails with "Nothing shown there to color" unless a `show` has that very selection. `color({ rows })` as a theme inherits both.
- **Shows alike are one.** `representation.set` on the same target and type changes the one there ([`index.ts:154`](../../../../../packages/struct/plugin/src/features/representation/index.ts)):
  a style's cartoon and the page's are one cell. It returns no ref, and removing it leaves its component.
- **Labels alike are one**: `measurement.add-label` returns the one there ([`measurement/index.ts:181`](../../../../../packages/struct/plugin/src/features/measurement/index.ts)), so
  removing the second takes the first. It takes no text (that is `set-options`' `customText`) and makes one label a target, so "each residue's name and number" is a command a residue.
- **Refs come back.** A layer's id is the highest plus one (`layers.ts:576`). After an undo, a person's own layer can get the id the view holds, and the next update removes theirs.

**Do**: one new command that writes the whole ordered layer list of one owner on a structure: the page's under the person's, themes and rows among the colors. The engine's `clear` layer value can
let a theme show through at its place (reasoned, not tried). Each `show` gets a component of its own (`component.add`, then `representation.set` on its ref). Labels get an owner too.
`samePlace: 'stack'` ([`look-config.ts:118`](../../../../../packages/struct/plugin/src/models/look-config.ts)) fixes the order of plain colors alone (0 of 15,000 wrong on a mount), but it is the whole
plugin's setting. The table "Onto what exists" lists all of this as there; it is CALL-1's largest item.

### M3. "One step" and "its neighbours stay" exclude each other

A group is all or nothing: the first inner run that fails aborts it and puts everything back ([`group.ts:120-126, 304-316`](../../../../../packages/ui/core/src/commands/group.ts)).
One misspelt `color('red', 'resn RET')` would leave an empty page.

**Do**: loads first, each its own run. Then one command of the view's with effect `commit`, each part a group *joined* to it: such a group's failure is its caller's, not the run's (`#join`). Presets
join a run the same way. What a part wrote before it failed is not put back that way: resolve every target before the first write.

### M4. Undo, sessions and a person's own edits are not mentioned

Every `commit` run is a step. The history holds 10 ([`config.ts:136`](../../../../../packages/struct/plugin/src/config.ts)), so a page that recolors on a slider pushes the person's own steps out.
After an undo the compared tree still says "applied": an equal update does nothing and the picture stays undone; a changed one calls `remove-layer` with a ref that is gone
(`struct.layer.not-found`). `session.open` makes every ref void. In a bare canvas I found no undo key, so it is reached by commands only; in a viewer it is one keystroke.

**Do**, in the text: (a) an update that follows another in one gesture coalesces with it; (b) a part whose things are gone counts as not applied; the view learns it from the plugin's `history` events and
from a session opening; (c) what a person made is never touched, what they changed on a page's part stays until that part changes; (d) a session keeps the picture, not the parts. Tests for each.

### M5. Two worlds: the parts stop where the viewer starts

Who begins with `mount` and then wants controls goes to `createStructViewerHost` and writes everything again: `paper`, `site(4)` and `lesson(…)` work on no viewer. `ctx.place('right')` is a second
idea of places beside the viewer's.

**Do**: the core runs on any plugin: `attach(plugin, ...parts): View`. `mount` is "make a plugin with what the parts need, then `attach`". The viewer's page is `attach(host.plugin, paper)`. A part whose
feature the plugin lacks is an issue that names it. It costs little now, since `apply` sees only a plugin. The viewer's tabs and cards stay `StructViewerSpec`'s; say so.

### M6. Adding a part takes the look away

`theirs = structure('1cbs')` shows Mol\*'s look. `[theirs, show('surface', 'ligand')]` shows a surface on the ligand and nothing else. So combining is not adding, for the shortest flavor there is. And
`[structure('1cbr'), bind(structure('1cbs'), () => show(…))]` takes the look from `1cbr` too.

**Do**: only a `show` or `look` *inside* a structure turns its look off; one beside it adds. `look('none')` says nothing at all. The rule is then local: a structure means the same wherever it stands. The
draft's `paper` for several structures is given inside each. While a `show` inside is on its way (`bind(from(…), …)`), the look is drawn and then replaced: say so.

### M7. "No privilege" is not true yet

`definePart` returns `(props, ...inside)`, but `PartDefinition` has nothing to do with `inside`, no scope to give, no other structure to reach, no "last one wins". So `structure`, `superpose`, `look`,
`background`, `focus`, `from` and `on` cannot be made with it.

**Do**: add to the definition `inside` (what a container gives its children), `reads` (refs it depends on, M1) and `takes: 'each' | 'last'`. Or say plainly that seven parts are the core's and an outsider makes
what acts on a structure or a page. The first is better, in the second release; the sentence in Intent changes today.

### M8. The first guess is wrong too often, in two places dangerously

Section 4 has the evidence.

- **`mount('app', a, b)`**: both agents wrote it, three times and twice. The second part lands in `options`, and nothing is specified to complain. → `mount(element, ...parts)`, a last plain object with only
  `origin` or `guide` being the options.
- **`view.update(focus(…))`** removes the structure (run). Both agents looked for a way to change one thing: `view.focus(…)`. → `view.add(part): () => void`: laid after the page's part, taken away by what it
  returns, kept over an `update`. It is the list's own operation, and what a table row wants.
- **`label(text, where)`**: both wrote it so. → the same order for all: *what, then where*. The default becomes `label({ each: 'residue' }, where)`, as `color` has `{ theme }`.
- **`sequence('1cbs')`** reads the id as letters. → an issue that says `structure('1cbs', sequence())`; letters with a digit are never a sequence.

### M9. A selection that is missing means everything

`show('ball_and_stick', s.ligands[0])` for an entry without a ligand is `show(type, undefined)`: the whole protein in sticks (run). `color` the same. The types do not catch it: indexing a `readonly Residue[]`
gives a `Residue`, unless the project sets `noUncheckedIndexedAccess`.

**Do**: an argument given as `undefined` is an issue ("no such place") and shows nothing; only a left-out one is everything. For options without a place, write `'all'`.

## Should change

- **S1. Associativity as typed is false.** `bind` takes a `PartNode`, a `then` returns a `Part`. With `f = () => null` or `() => [a, b]`, the right side `bind(f(a), g)` is not allowed: 21 % of cases.
  `bind` takes any `Part`, and a list's or nothing's result is `undefined`: then all three laws hold.
- **S2. A flavor loses its result.** Most flavors are lists, and a list has none: `bind(lesson('1cbs', []), (s) => …)` gets `undefined`. → S3 makes it unneeded.
- **S3. One way to depend on a structure.** A function is a `Part` everywhere: inside, called with that structure; beside, with each. It is the rule every other part has already, so
  `[lesson('1cbs', []), (s) => focus(s.ligands[0])]` extends a stranger's flavor. `from(address, (rows) => color({ rows }))` takes functions too. `Inside` goes, and `bind` leaves the beginner's path.
- **S4. Taking away.** `without(label, lesson('1cbs', words))`: a part that drops what one maker made in all below it, functions and `bind` included. It names a maker, not a node's shape, so nothing private
  gets public. "Theirs, but without…" is half of what a different flavor means. Not run.
- **S5. CALL-1 is larger than its two rows.** A built-in mounted late also has its models under `models.ext[id]` ([`host.ts:400`](../../../../../packages/struct/plugin/src/extensions/host.ts)), not
  `models.volume`, where its own code looks. `needs.config` and `needs.overrides` are read at creation only. Two parts that want different config have no rule: the later wins, with an issue.
- **S6. Making the plugin again** loses the person's selection, edits and history, and leaves `view.plugin` a promise of a disposed one. → `view.plugin()` gives the one there now, and the remake is an issue that
  says to name the code at the start: `use(…)`. Better: no remake in the first release.
- **S7. Loaded already.** `data.load-entry` skips an entry that is loaded and reports it in `skipped`. Two structures of one source with their own `ref` need `copy: true`. Not in the text.
- **S8. A failure is a result, and results are kept.** Then a load that failed is not tried again by an equal update, only by Retry. Say it, and what Retry does to a `from`.
- **S9. Wrong place, found late.** `bind(from(…), () => superpose('1cbs'))` is wrong only once the file is there: it cannot throw at once. Whatever a function returns is an issue, never a throw.
- **S10. `view.superseded`** aborts the group: the update before it is put back whole, a flash of the older picture. Reasoned, not seen.
- **S11. Accept `'sticks'`** (both agents; the menu knows the word already, `TypeWords` in `representation/index.ts`) and `'#app'`.
- **S12. The object for a residue**: both agents wrote `{ chain: 'A', residue: 111 }` and `residues: [45, 60]`, neither `resi`. Take these, or answer with the right line. Two forms of one object is enough: MolViewSpec's and this.

## Could

- `near` returns a selection among a dozen that return parts: PyMOL's `within 4 of ligand` inside the text does it, once `within` is right ([findings](../findings.md)). Keep `near` for residues from data.
- `background` inside a style is the page's. Two styles in two structures fight, and the last wins in silence: the guide's line.
- `on('error')` and `ready` say the same; one in the first release.
- "`targets` not even reported" is out of date: `NotApplied` has it now (`host.ts:97`).

## 1. The laws

15,000 cases each unless said, each on a mount and after an update from another random tree.

| Law | Verdict | Smallest counterexample |
|---|---|---|
| grouping | holds | |
| empty list, `null` | holds | |
| `[a]` is `a` | the picture yes, the result no | `[from('k')]` has no result (S2) |
| `bind`, left and right identity | hold | |
| `bind`, associativity | holds if `bind` takes any part; **broken as typed** | `f = () => null` (S1) |
| mount b = mount a, update b; rule as written | **broken**: 1,280 of close updates | M1's table |
| the same, M1's rule, ideal plugin | holds, 0 of 58,000 | |
| the same, M1's rule, commands as they are | **broken**: 4,145 | two labels on one place, one removed (M2) |
| later over earlier, on a mount, commands as they are | **broken**: 1,740; with themes 6,907 | `red A, blue ligand, red A`; `red, theme` (M2) |
| results late, in any order | as written broken (237 of 29,000), M1's rule holds | `structure(a, superpose(R))`, `R` later |
| a failing part among good ones | holds in the pure core; **not** in one group | M3 |
| the same tree with new closures | holds: no command | |

The places asked about:

- *A list inside a `bind`*, *`bind` inside a structure*: fine. The scope goes through.
- *A part beside a structure that comes through a `then`*: fine, if "beside" is read again at each arrival.
- *`color` from a `then` that is late*: lands in its place in the list, not on top, with M1's rule only.
- *`look()` turned off from elsewhere or later*: consistent at the end, wrong as a rule (M6). It flashed in 156 of 29,000 random trees; in a page with `bind(from(…), show…)` it does so every time.
- *`superpose` onto a structure inside a `bind`*: works with "depends on" (M1). One that never comes is an issue only when everything has settled. Chains of superposition: not run.

A close update keeps, moves, adds or drops parts of one small page: what an app does. Wholly random pairs hid most faults (17 of 43,000), so the draft's test "from a random other tree" would have passed too easily: add close ones.

## 2. Ten flavors

```js
const pocket = (id) => structure(id, (s) => site(5)(s));                                  // 1 a chemist: fine
const brand = [show('cartoon', 'polymer'), color('#0a5', 'polymer')];                     // 2 a company's constant: fine
const night = (id) => [lesson(id, []), background('black')];                              // 3 on the draft's teacher: fine
const nightGold = (id) => [night(id), color('gold', 'ligand')];                           // 4 on 3: fine once M1 holds
const surfaced = (part) => [part, show('surface', 'polymer', { opacity: 0.2 })];          // 5 on anyone's: loses their look (M6)
const bare = (id) => without(label, lesson(id, words));                                   // 6 takes away: impossible today (S4)
const swapped = lesson('4hhb', words);                                                    // 7 only since `lesson` asks for the entry
const pair = [structure('1cbs', brand), structure('1cbr', superpose('1cbs'), look())];    // 8 two styles: fine
const slider = definePart({ id: 'me.opacity', on: 'structure', apply(p, ctx) { … } });    // 9 a control with state: awkward
const app = createStructViewerHost('app', …);                                             // 10 the full viewer: starts over (M5)
```

- **5** is the plainest way to extend someone's flavor, and it is the one that breaks.
- **7**: `theirPage = structure('1cbs', …)` as a constant cannot be given another entry. A convention for the docs: publish the style, let the page say the structure.
- **9**: `apply` puts a slider in `ctx.place`, and its state has nowhere to live. A changed prop is "taken away, applied again", so it goes back to its start. Moving it should change *another* part (a `show`'s opacity),
  which a part cannot do. → `ctx.show(part)`: a part may say parts of its own, again at each change. It is `view.add` for the inside.
- **Is it served?** For looks and pages, yes, better than any object: 1–4 and 8 are one line and need nobody's leave. For taking away, for controls and for the way up, not yet.
- **Privileged**: yes, seven parts (M7). **Two worlds**: yes (M5).

## 3. Monad

**Honest**, with two reserves the text half says: equality is "the same picture once settled", and it holds for pure functions only. It is a monad over one value that few flavors have (S2). What people compose
every day is the *list*, and that word carries the design. Say "parts are values; a list of parts is a part; a function of what was loaded is a part", and keep the laws for the spec and the tests.

**`bind` does not earn the first page.** With S3 a function child and `from(address, fn)` write every example in the draft. What is left is one structure that depends on another's result. Keep it, one paragraph in
`library/parts.md`, for who writes flavors: the author asked for it by name, and it is ten lines.

**Cut**: `given` from the entry (a law's unit, kept in the tests); `Inside`; `use` from the first release; `from` with a key and a reader (a page can await its own data and `update`); `describe` and `plugin` on `View` if
`element.molstar.app` has them.

**Names a beginner needs** for the ten requests: 12 (`mount`, `structure`, `show`, `color`, `label`, `focus`, `superpose`, `sequence`, `on`, `near`, `from`, `bind`), 9 with the changes here. Exported: 17 functions with
`background`, `look`, `use`, `given` and `definePart`, 19 with the languages, and about a dozen types.

## 4. An agent that read nothing

My own guess is worth nothing: I had read the API before I came to this question. So two fresh agents of different models were asked, with no tools used, eight requests twice: knowing only `mount(element, …)` (A), then with the
exported names and one line, `mount('app', structure('1cbs', show('cartoon', 'polymer')))` (B). They had the repository's `AGENTS.md` in context. Two answers are a hint, not a measure.

- **A**: one object from one of them (`{ pdb, representations, colors, … }`), an id and options from the other. **Nobody guessed parts.** The draft's "honest cost" is right.
- **B**: both took up parts at once. One line was enough to teach the shape. **Fully right as the draft has it: 1 of 8**, for both.

| Request | Both wrote | The draft |
|---|---|---|
| the structure | `structure('1cbs')` | right |
| ligand as sticks | `show('sticks', 'ligand')` | throws, with the list |
| residues 45–60 red | `color('red', { chain: 'A', residues: [45, 60] })` | the order right, the object wrong |
| a label | `label('Holds it', { … residue: 111 })` | **the other order** |
| two, superposed | `superpose()` beside; `superpose(a, b)` around | throws: "superpose outside" |
| own scores | `color((r) => …)`; `color(from(scores, …))` | `{ rows }` |
| click, then focus | `mount('app', a, on(…))`; `view.focus(…)` | second part lost; no such method |
| surface, background, sequence | `mount('app', a, background('white'), …)` | second part lost |

`color(what, where)`: right, twice. `show(type, where)`: right. So the rule *what, then where* is what they expect, and `label` is the exception. `superpose()` beside should mean "each onto the first": the rule for parts beside
already says it. With M8, S11, S12 and this, my count is six of eight right the first time; TASKS should say.

**The one line decides.** What an agent meets first (the README, npm's description, the type's comment) must be a line with parts in it, never prose about them.

## 5. Claims, checked

| Claim | Found |
|---|---|
| `compose.ts`: ids once, ordered by `depends`, checked | True. A missing dependency throws: a part that brings `Measurement` must bring `selection` and `tools` too. |
| `mount` gives a built-in the narrow context; a lazy one in `features` too | True (`plugin.ts:534-537`), against `security.md`'s "gets the built-in's context". Not all of it: S5. |
| settings, labels, tools, presets read at creation only | True (`host.ts:97`). |
| `density`'s commands | True: `data.load-volume` with `pdb-xray`, `made`, `volume.remove`. |
| `representation.set`, `.remove` for `show` | Half: no ref comes back, the component stays (M2). |
| `add-layer`, `remove-layer`, `move-layer` for `color` | Taken away one by one only while no two share a place; a color over several structures returns the first ref only (`layers.ts:583`). |
| focus | `focus.set` and `focus.clear`, effect `view`: no step, nothing saved. Good. |
| superposition | `by-chains`, and `remove` for one structure: good. No ref is needed. |
| "in its one step" | M3. |
| `mountSequenceBand` | There; needs the `sequence` feature and what it depends on. |
| The classic viewer's breaks, sizes, CDN counts | The two breaks in `plugin-spec.ts` by reading: true. Sizes and counts not checked again. |

## 6. The guide

It follows the author in most: off by default, one module, fetched when asked for, the same from npm. Four points.

- **The moment is not what they said.** "By default … off with a message for how to turn this on, and only once" reads as one line in any page; the draft prints it only once something is wrong. The draft's reason is good (a silent
  finished page). But an agent whose code is *right and incomplete* never hears of the guide. **Ask the author**; I would keep the draft's moment, since the README's line reaches the agent before any console does.
- **After a throw the line is noise**: the message is enough by itself. Print it for issues only.
- **The words are long, and one address can be wrong.** With `npm install molstar` under pnpm, `node_modules/@molstar/view` is not at the project's root; `molstar`'s own copy is. The build knows which it is:
  `[molstar] 1 problem. To see it and the fix: mount(…, { guide: true }). More: node_modules/molstar/README.md`.
- **A visitor's typing is not the page's mistake.** A wrong id in a search field prints a developer's line in a finished page. An issue from a view with `origin: 'url'` prints none.

**What stays in the start** (throws, codes, the line, the switch) is right. *2–3 kB* is not checked; the lists of types and options may be most of it. **The ways in** are right: an `import()` behind an option, not `NODE_ENV`. Whether
Next and webpack leave it out of the start is assumed there and here. **Missed when it is off**: a covered color, a selection that matched nothing: silent but for the one line, and in `ready`. Enough.
**Privacy**: the list is sound. Add the text of a `then`'s error, which can hold data: cut, in quotes.

## 7. Missing, wrong, too much

- **Missing**: undo and sessions (M4), the viewer (M5), taking away (S4), control state (flavor 9), keyboard and screen reader beyond the loading line, what a page prints or exports.
- **Too much for one text**: three designs (parts, guide, distribution) and the 5.x list. The author decides on the first. Split: the `molstar` package and 5.x can be decided and built now (CDN-1 depends on none of this).
- **Question 1** for the author gets a second half with M6: does something put *beside* a structure add to its look, or replace it? Recommended: add.

**The smallest first release**, to find out whether the idea works: `mount`, `attach`, `structure`, `show`, `color` (a color only), `label`, `focus`, `on('click')`; lists and functions as parts; `view.update`, `view.add`, `view.ready`,
`view.dispose`. No `from`, `use`, `definePart`, sequence, themes or rows, no late code, no guide module: thrown messages and issues only. In this order:

1. The core with M1's rule and M6's look, on a fake plugin, with close updates among its tests. No canvas.
2. The choice probe with ten agents: one line of parts against one object, eight requests, the first and the second try counted. **If parts lose clearly after the second try, stop here.**
3. The owner's layer list and the owned component (M2, M3) on the real plugin; then the same laws there, headless.
4. Three flavors by people who did not write it, one inside the full viewer by `attach`.

Themes, rows and `sequence` come next: requests 1, 5 and 6 of the ten need them. `definePart` after two outsiders have asked for something it must do.
