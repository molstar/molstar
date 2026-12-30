# @molstar/app-cli

`molstar-app` makes a web page that uses Mol\* stand alone: Mol\*, its data and its scripts go with it, so that it can
be sent to somebody, opened by a double click with no network, or put on any web host.

```sh
npx @molstar/app-cli new my-app                  # a page to go on from, if you have none
npx @molstar/app-cli pack my-app -o my-app.zip   # all of it
npx @molstar/app-cli check my-app                # opens a page with no network, says what is missing
npx @molstar/app-cli check my-app --press 'Show the pocket' --screenshot my-app.png   # and presses that
npx @molstar/app-cli find hydrogen bonds         # what Mol* has for that, before you write it
```

The page is yours: its HTML, its scripts, its look. It needs no build, and is only read.

```html
<div id="picture" style="height: 400px"></div>
<script type="module">
  import { mount, structure, show } from 'molstar';
  mount('picture', structure('1tup', show('cartoon')));
</script>
```

**Before you write something, ask whether Mol\* has it**: `find` looks through the parts, the commands and the functions
of the installed libraries, and says how each is imported. `find 'align sequences'`, `find 'surface area'`; of one name
(`find focus.set`, `find globalAlign`) it says what it takes.

**`new` writes readable source**, a sample to replace by what you want: places in a structure with a list beside the
picture (`--template app`, the default; `places.js` has what it says and shows), or a page around a MolViewSpec story
(`--template story`; your own with `--scene my.mvsj`). `--scene` takes a scene saved from the viewer too (`.molsx`,
`.molsj`): its snapshots are the steps; one with none gets a page with a button for each saved view.

**An import from the CDN stays as it is**: `pack` puts the installed Mol\* in its place. `pack` bundles its scripts
(TypeScript, npm packages, imports by address), brings in outside styles and pictures, and packs the entries, addresses
and files its code names. What a script puts together as it runs is not found by reading it: `check` names it, and
`--data` packs it; `--record` runs the app once in a browser with its network, presses its buttons, and packs what it
read. Of a MolViewSpec document, every file that it names goes in: structures, pictures and sounds.

| You want                                | Do                                                                          |
| --------------------------------------- | --------------------------------------------------------------------------- |
| to send it                              | `pack my-app -o my-app.zip`; "unzip it, then open index.html"               |
| one file                                | `pack my-app -o my-app.html`; many mail systems refuse an `.html`: zip it   |
| a web site with a quicker first picture | `pack my-app -o site --layout modules`; opens from a server only            |
| a MolViewSpec story by itself           | `pack my.mvsj -o my-story` (or `.mvsx`): it gets a page                     |
| a scene saved from the viewer           | `pack my.molsx -o my-scene`: a page around it, or its snapshots as a story  |
| something its code computes             | `--data 1tup`, `--data AF-P04637-F1`, `--data https://…`, `--data ./my.cif` |
| what it reads found for you             | `--record`                                                                  |
| an app with a build of its own          | build it, then `pack dist -o site`                                          |
| all of Mol\* in one file                | `--full`: with the sequence viewer, particles and WebGPU                    |
| to keep your layout and your build      | the parts alone: `runtime`, `data`, `inline`, `zip`                         |

**Nothing of yours is written over.** A package made again replaces only the files that `molstar-app` made and nobody
changed since; a web host's own (`CNAME`, `.git`) and what you put beside them stay. Files whose names start with a dot,
keys and `node_modules` are left out of `source/`; of a page given alone (`pack talk.html`), only what it uses goes in.

**For whoever goes on from it**, a folder or a zip (one `.html` has neither: keep your own folder) has the app as it was
written in `source/`, and `HOW-TO-CHANGE.md` says how it is packed again. `--no-source` leaves both out: better where
people only open the page, who may take the `index.html` in `source/` for it.

**In one file, Mol\* is the light one** where your code names neither a sequence viewer, particles nor WebGPU: the same
names, a third less. Something missing says so as the page runs, and `--full` has it.

**How large it is follows from what you import.** Measured with one structure, as a visitor's browser takes it:

| The app imports                                                                                                               | Size   |
| ----------------------------------------------------------------------------------------------------------------------------- | ------ |
| `molstar`, or its CDN address: the ready-made file, nothing to install                                                        | 2.2 MB |
| the same with `--full`                                                                                                        | 3.3 MB |
| `@molstar/parts-extension`: parts and MolViewSpec, the same picture as with `molstar`                                         | 2.3 MB |
| `<mvs-story>` alone                                                                                                           | 2.3 MB |
| `createStructCanvas` of `@molstar/struct-viewer/canvas`: Mol\*'s own look, no `show` or `color`                               | 1.8 MB |
| `@molstar/graphics` and `@molstar/model` by themselves: a picture to turn and zoom; no hover, no click, much code of your own | 0.9 MB |

The same small page as each form, on a disk and for a visitor's browser:

| Form                                       | On a disk | To load                       |
| ------------------------------------------ | --------- | ----------------------------- |
| `-o page.html`: the smallest that opens    | 3.0 MB    | 2.2 MB                        |
| `-o page.zip`, to send                     | 2.2 MB    |                               |
| `-o folder`, and the zip once unzipped     | 7 MB      | 2.2 MB                        |
| `-o folder --layout modules`, for a server | 13 MB     | 2.2 MB, in many files at once |

`check` needs an installed Chrome, Chromium or Edge. It tells what each picture shows in words, whether anything is
drawn in it, and the step for each thing missing. `--press '<words>'`, as often as there is something to press, presses
the button, the row or the tab with those words and says what the picture shows then; with `--screenshot page.png` there
is a `page-1.png` after the first press, and so on. Without it nothing is pressed, and data that only a press reads is
not missed: press it, name it to `pack` (`--data`), or record it (`--record`, which leaves alone what sends a form and
what is in a shadow root). `--press '#near=8'` gives a slider a value, and `--width 390` shows the page as a phone does.
Keep these pictures outside of the folder you hand over.

**A build of your own** (Vite, say) goes one of two ways. Build it, then pack what it made: `pack dist -o site`. Or keep
the build whole, with Mol\* from npm in it, and give it the data only:

```sh
npx @molstar/app-cli data public/data 1tup --layout modules   # what the app names: entries, addresses, files
```

```html
<!-- index.html: the line that the command said, before the app's own script -->
<script src="./data/files.js"></script>
<script type="module" src="/src/main.js"></script>
```

Here the import has to name the package: `import { mount } from 'molstar'`, not the CDN's address, with `molstar` in the
`dependencies` of its `package.json`. (Vite warns that `files.js` "can't be bundled": it is copied as it is, which is
right.) In the app it stays `structure('1tup')`, read from that folder now. With `base: './'` in `vite.config.js` the
site works in any folder of a server.

**While Mol\* loads**, a slow line shows an empty box for some seconds. A still of the first view fills it:
`check my-app --still my-app/still.webp`, then `#picture { background: url(still.webp) center / cover }`, and pack
again. Keep it small (`.webp`, tens of kB): it goes into the stylesheet. Take it again when the first view changes.

**The first version is a start.** Before you call it done, press every button, turn the picture, and look at it on a
phone's width. Easily missed: a way back to the whole picture after a click that zooms in, which says so
(`(await view.plugin).commands.run('camera.reset')`, on a button and on Escape). Tell whoever asked for the page what
you are not sure of, and that changes are expected.

**Where to put it**: [Netlify Drop](https://app.netlify.com/drop) is the quickest,
[GitHub Pages](https://docs.github.com/pages) stays;
[which we would pick for what](https://molstar.org/docs/v6/start/on-the-web/), with the steps. A public page shows its
data to everybody, and its source in `source/` too (`--no-source` leaves that out).

`molstar-app --help` lists every option and the exit codes. The steps are functions too:
`import { pack, check } from '@molstar/app-cli'`.
