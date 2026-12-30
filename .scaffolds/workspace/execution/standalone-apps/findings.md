# Findings: standalone apps

## Tried, 2026-12-30

Headless Chrome (software GL), every address outside the page blocked; `molstar` and the story element as built on
2026-12-29; the structure 1TUP, 342 kB of BinaryCIF.

| Tried | Result |
|---|---|
| an app of one's own: a button and an output, a stylesheet, a local TypeScript module, `fflate` from npm, a top-level `await`, `molstar` by its CDN address; packed by a 20-line script, opened from a disk | **works**, 5 files; the button changes the picture |
| parts, modules, from a server | works; 173 files read, 5.3 MB raw |
| parts, modules, from a disk | nothing runs: the browser refuses the module (CORS) |
| parts, the plain script, data in the page, from a disk | works |
| the same, the structure by a relative address | "relative locations are not read" |
| `structure('1tup')` with no network | "the page could not reach www.ebi.ac.uk": nothing can give it the file today |
| a story as `.mvsx`, the element's modules, from a server | works; 57 files, 5.1 MB raw |
| a story, the element as one script (built by hand with esbuild), from a disk | works |
| both as one `.html`, from a disk | works (7.4 and 10.1 MB raw; 2.35 and 3.18 MB gzipped) |
| a scene with two snapshots saved by the default plugin, opened by a story page's plugin | opens, the steps are there and run |
| the same with no network | fails: an address is saved, not its file (`session/write.ts`, `engineAsset`) |

Leaner compositions, each bundled by esbuild into one script from the sources (six in 4 s in all), opened from a disk; each
drew 1TUP:

| Composition | raw | gzipped |
|---|---|---|
| all that `molstar` starts with | 9.8 MB | 3,174 kB |
| `@molstar/parts-extension` alone | 7.1 MB | 2,229 kB |
| `createStructCanvas` with the minimal plugin | 5.7 MB | 1,808 kB |

Keeping WebGL alone by the repository's backend set took only 30 to 50 kB more off, against about 270 kB off the start in
[plugin-size](../../plans/plugin-size.md): not looked into. In modules the minimal plugin starts at about 1,013 kB (the same plan).

Sizes, gzipped: `molstar-view.global.js` 3,091 kB; `mvs-story.global.js` 2,279 kB. The app's data in that trial was wired by
hand; the table of files is not built.

## Built, 2026-12-30 (Stage 1)

- **The first picture's load, measured** (`examples/p53-variants`, gzipped, a server of our own): one file 3.3 MB in 5 files, modules
  2.2 MB in 111. The start chunk is 1.3 MB of it: not the number to quote.
- **AlphaFold DB refuses Node's nameless client** (403): the command says who it is. Struct\* in Node has the same trouble.
- **`list.length && color(…)`** hands a part list a `0`, and the update throws ("0 is not a part"). Met while making the guide's app; agents write
  this often. `null` and `false` are none: should `0` and `''` be? Asked at Gate 1.
- **`color()` paints every representation of its structure**, sticks beside a cartoon too; a close-up with its own colors is the entry
  once more with a `ref`.
- **A page of a claim's data**: "in tumors only" was wrong for 26 changes; found by counting, not by looking.

- **A fresh review of the command found 15 things**, the worst a package written over the app it was made from. All fixed, with a test each
  but for Linux as root (not tried). The evals' own Vite app then found two more (a long string taken for a file's name, an address pattern
  taken for an address): the kit is run on its right answers after each change of the command.
- **A page is seen while it loads** (the author, 2026-12-30: "while the APP loads in storybook it shows "bad ui""): a guide shows its app once
  drawn, and the app has no empty table before its data. Goes to TEMPLATES: a template loads well by itself.

## EVAL-1, 2026-12-30: 30 runs

Five tasks, Haiku and Sonnet, three runs each. **29 of 30**: 26 by the judge, 3 by eye (`small-sonnet`, all three: scripts of their own on
Mol\*'s low-level code, whose picture has no words). The one that failed made the right site and left it in `my-app/out`, not `out`.

- **What the score does not say.** The first ten were judged 6 of 10 at first; two were refused for a changed source, a rule since dropped
  for `web`. The command and the packages were refreshed between the first ten and the other twenty. The judge sees no colors: two of three
  `small-haiku` pages lost the look and passed.
- **Not clean**: the agents ran in this project's session, with its memory, and one took `1tup.bcif` from another checkout on the disk. For
  EVAL-2: a folder and a user of their own.
- **Cost**: 7 to 38 tool calls, 40 s to 10 min; `small` and `web` with Sonnet the longest.
- **Sizes**: 2.1 to 2.4 MB before the first picture for `web` and most of `build` (3.0 packed over a build that had Mol\* in it); `small`
  1.9 to 2.3 MB with Haiku, 0.86 with Sonnet's own scripts.

What they stumbled on:

- **Names put together in code** (`'1cb' + x`) are given by `--data`: all six found it, the words are enough.
- **A build that leaves Mol\* outside** renames `structure`; its entry was not found. Fixed, with a test.
- **The smallest option lost the look**: the README's table named `createStructCanvas` with its size only. It now says what it lacks.
- **`source/` of a built app** is the build over again (8.8 MB of 18). Open.
- **A site built with Vite alone** has no licence file of Mol\*'s. Open.
- **`check` presses no buttons**; the better runs pressed them by a script of their own. Open: a way to say what to press.
- **Two made a still** for slow lines: a picture after 0.5 and 1.1 s, the live one after 14 to 19. Goes to TEMPLATES.
- The backends' folders of `@molstar/graphics` "cannot be imported": so on purpose, and both found the public way.

Of Mol\* itself, seen again here:

- **Two representations in one place: the first written wins** (sticks around a residue, then the residue in orange: it stays pink). Five
  runs told of it. Fixed, with a test (parts `_spec` §6, §7).
- **The camera is not fitted anew when `update` brings another structure**: the third carrier is cut off below. Fixed, with a test (parts `_spec` §6, §7).

**Modules on a slow line, measured** (p53 app, HTTP/1.1, gzipped, until the picture is ready; one run each): 1.6 Mbit/s 15.4 s against 17.8
as one file; 10 Mbit/s 4.4 against 4.6; 30 Mbit/s 3.6 against 3.4. A third less to load, but 112 files in waves.

**The first picture's files named in the page** (`modulepreload`, 106 files; medians of three, one at 1.6; s): p53 app 30 Mbit/s 2.27 →
1.68, 10 Mbit/s 3.64 → 2.84, 1.6 Mbit/s 15.1 → 13.1; a page of the default `mount` 30 Mbit/s 2.84 → 2.20, 10 Mbit/s 3.86 → 3.17. The same
bytes. The static imports alone gain nothing; the data named too, nothing measurable. Built into `pack`.

**The default `mount` loads the sequence band's code (0.5 MB, 68 files) on every page**, also where no `mountSequence` shows it: the
behavior that follows a load asks for it ahead. Fixed: `config.sequence.onDemand` (plugin `_spec/loading.md`, On demand).

## Built, 2026-12-30 (Stage 2)

- **A story was blank on desktop, drawn on a phone**: `.story { height: 100% }` in a host stretched by `flex: 1` is 0.
  Fixed in the element (`inset: 0`), not in the template.
- **`check` said a drawn story is empty**: its canvas has an `app` with no `ready`; `check` now waits for its words.
- **A document that is not valid was packed without a word** (an unknown node): `pack` and `data` say so.
- **An entry named by a variable** (`entry = '1hew'`) was not found; only `entry:` was.
- **The story's picture stays white in a dark page** where its document names no ground (`choices.ts`: what its author saw).
  The sample names one, dark, for both.
- `camera.reset` shows all of it from the side the reader is on, not from the first one. Enough for a way back.
- `--record` presses each button once, the page as it is after the one before: two pressed together are not tried.
- Left: a build's `source/`; `.molsx` alone (stage 3).

## Stage 3: a page out of the viewer, changed by an agent (Sonnet, one run)

A scene of 1CBS with two saved views, exported, then "a page for my students": an introduction, a pocket button (sticks and
labels), a water button. Done with the folder and the page alone, `check` passes; opened again and pressed by us.

- The note and `app.js` named `view.describe({ can: 'command' })`, which finds nothing: `{ can: true }`. Fixed.
- `water within 3.5 of …` took every water, silently: a word is one group to PyMOL's `within`. Fixed, with a test.
- A label's level (`params: { level: 'residue' }`) was guessed: `describe` of `representation.set` names no params of a type.
  `representation.set` gives no ref back. `camera.frame` has no margin. Open: for EVAL-2.
- It said which of its facts it had not checked, unasked by the note (its brief asked). The note asks where each is from.
- `scripts/deploy.js` takes the page's files from `distributions/molstar/build`: an old build there makes pages that do not
  open. A deploy builds first (`pnpm deploy:local`).

## Stage 4

- **The smoke check found what the tests could not**: every app that imports `molstar` was given the full file, for its bundle
  names all of the module's exports. The stand-in of the tests had three names. Now read from the sources, with a test.
- The hosts' pages read again (2026-12-30): Netlify does not say how long an unclaimed drop stays; Cloudflare points new
  static sites to Workers; GitLab's limited access has to be allowed by the instance's administrator.

### EVAL-2, first set (2026-12-30, 14 runs: seven tasks, one each of Haiku and Sonnet)

**12 of 14**: 11 by the judge, `small-sonnet` by eye. Not done: `build-haiku` stopped to ask before it downloaded 1TUP (a rule of the
session it ran in, not of ours) after it had taken the harder way; `story-haiku` left its screenshot and log beside the one file asked for.
Not clean, as before: one listed file names of the whole disk; all saw this repository's instructions.

- **`check` pressed no buttons**: four wrote a browser script of their own, one used a script it had, three left it to the person. Now `--press`.
- **`pack` did not say that it replaces the CDN address**: three Haiku runs changed the import by hand first, two Sonnet runs wondered. Said now.
- **A build of one's own** was shown nowhere from end to end. In the README now, and the map no longer says "a bundler's setup" is not needed.
- **A command that fails says nothing**: the scene template's `run` tells the console, which `check` reports. The template shows sticks that
  are taken away again; `scene-haiku` took 109 calls to find that.
- `<step> --help` gave the whole help; "for a visitor" did not say compressed; `--no-source` was advised to who had given it.
- One report of a run was wrong about itself (its count of calls, a flag "needed" that was never left out): judge the page, not the report.
- **Open**: modules name about 90 kB of particles and 155 kB of a second backend for the first picture; `camera.frame` has no margin;
  `check` moves no slider (done since).

### EVAL-2, second set (2026-12-30, 28 runs: seven tasks, two each of Haiku and Sonnet, after the first set's fixes)

**28 of 28**: 26 by the judge, both `small-sonnet` by eye. The brief also said that public structures may be downloaded and that
no other folder is read. Haiku's calls, first set → first run here: scene 102 → 26, computed 13 → 7, build 16 → 13, web 11 → 8.

Fixed out of it: a slider, a phone's width and a still in `check`; what a press hid told from what it removed; where an error was;
the size of modules said as a visitor loads them; the README's Vite example (the import has to name the package), its sizes by form.

- **`check` was slow for its drawing, not for the load**: software frames take seconds each while the picture is refined. On a Mac by
  its own graphics (`metal`): 3 to 4 s against 12 to 20. Elsewhere still by software. How it is captured makes no difference (tried).
- `small`: both Sonnet runs left the plugin and drew with the libraries alone (0.9 MB); asked, one had not weighed what is lost by it.

**The diagnostic turn** (nine asked, eight of the first tries; checked in the runs):

- **They do not look for what there is.** One never opened the README of `molstar`; one searched the minified code for what a command
  takes; none found `describe({ can: 'focus.set' })`. Hence `molstar-app find`, and pointers where they do look.
- One left its screenshot in the folder handed over without a thought; one took "OK" for every step of a story being right.
- Asked for one sentence that would have saved it, most named one that is there now; `camera.frame` with a margin is wanted twice.
- One answered with its report again: say in the question that the report has arrived.

**Of Mol\* itself, fixed since** (2026-12-31): the first picture's modules held both backends and particles, by one import of
`@molstar/struct-plugin/default` in the parts' scene (2,082 kB → 1,843 with WebGPU, 1,795 with WebGL2; the build refuses it now);
`Canvas3D.create` with a part of a settings group threw; a camera command right after `camera.set` started from the view before it
(the canvas makes a move at its next commit: what comes next has it made first). **Open**: `camera.frame` has no margin (public API:
asked). **Of the command**: an exported folder packed again has Mol\* in `source/` too (13.7 MB for 7; `--no-source`):
left, for without it that source would not open.

## Found in passing

- `MVSData.toMVSX` leaves out what a text names (`![](a.png)`, `!play-audio`) and the animation's addresses, and throws at
  the first file that fails. Goes to ADDRESSES.
- `distributions/molstar/build/view` has no third-party licence file; `build/viewer` and `build/mvs-stories` have one. Done:
  `build/view/THIRD-PARTY-LICENSES.txt`.
- `mvs-mvsj-to-mvsx` is described in `@molstar/mvs-render-cli`'s README, but the package's `bin` has only `mvs-render`.
- A script inlined in HTML: neither file has `</script` in it today, both have `<!--`. The maker escapes both.

## Questions for Gate 0

All as recommended (the author, 2026-12-30: "Start stage 1").

1. **The names**: `@molstar/app-cli` with `molstar-app`, `@molstar/app-builder-extension`. Recommended: these; "pack" is
   `particle-pack`'s. Goes to: the design, §1 and §8.
2. **One file or modules**: answered (the author, 2026-12-30): both, a choice. Left: what is done when nothing is said.
   Recommended: one file, which opens from a disk too. In §4.
3. **The table of files**: answered (the author, 2026-12-30: "can we jut write a custom asset manager?"): yes, and core stays as it
   is. `createStructPlugin` takes one already; only `mount` and the canvas have to pass it on. In §3, FILES.
4. **What the viewer exports**: answered (the author, 2026-12-30): a script and its data, not bound to a format of ours;
   MolViewSpec where it fits. A session is only how a scene made by hand is kept beside the script. In §5.
5. **Is the source kept in the package by default?** Recommended: yes: an app somebody's agent can go on from. Goes to: §4.
6. **The order**: the steps and `pack` first, then stories, then the viewer? Recommended: so; the viewer could go before stories. Goes
   to: the plan.
