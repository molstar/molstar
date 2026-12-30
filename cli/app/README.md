# @molstar/app-cli

`molstar-app` makes a web page that uses Mol\* stand alone: Mol\*, its data and its scripts go with it, so that it can
be sent to somebody, opened by a double click with no network, or put on any web host.

```sh
npx @molstar/app-cli pack my-app -o my-app.zip   # all of it
npx @molstar/app-cli check my-app                # opens a page with no network, says what is missing
```

The page is yours: its HTML, its scripts, its look. It needs no build, and is only read.

```html
<div id="picture" style="height: 400px"></div>
<script type="module">
  import { mount, structure, show } from 'molstar';
  mount('picture', structure('1tup', show('cartoon')));
</script>
```

`pack` bundles its scripts (TypeScript, npm packages, imports by address), brings in outside styles and pictures, and
packs the entries, addresses and files its code names. What a script puts together as it runs is not found by reading
it: `check` names it, and `--data` packs it.

| You want                                | Do                                                                          |
| --------------------------------------- | --------------------------------------------------------------------------- |
| to send it                              | `pack my-app -o my-app.zip`; "unzip it, then open index.html"               |
| one file                                | `pack my-app -o my-app.html`                                                |
| a web site with a quicker first picture | `pack my-app -o site --layout modules`; opens from a server only            |
| something its code computes             | `--data 1tup`, `--data AF-P04637-F1`, `--data https://…`, `--data ./my.cif` |
| an app with a build of its own          | build it, then `pack dist -o site`                                          |
| to keep your layout and your build      | the parts alone: `runtime`, `data`, `inline`, `zip`                         |

**Nothing of yours is written over.** A package made again replaces only the files that `molstar-app` made and nobody
changed since; a web host's own (`CNAME`, `.git`) and what you put beside them stay. Files whose names start with a dot,
keys and `node_modules` are left out of `source/`; of a page given alone (`pack talk.html`), only what it uses goes in.

**How large it is follows from what you import.** Measured with one structure, as a visitor's browser takes it:

| The app imports                                                                                 | Size   |
| ----------------------------------------------------------------------------------------------- | ------ |
| `molstar`, or its CDN address: the ready-made file, nothing to install                          | 3.3 MB |
| `@molstar/parts-extension`: parts and MolViewSpec, the same picture as with `molstar`           | 2.3 MB |
| `createStructCanvas` of `@molstar/struct-viewer/canvas`: Mol\*'s own look, no `show` or `color` | 1.8 MB |

`check` needs an installed Chrome, Chromium or Edge. It tells what each picture shows in words, whether anything is
drawn in it, and the step for each thing missing. It presses no buttons, so data that a press reads is yours to name
(`--data`).

**The first version is a start.** Before you call it done, press every button, turn the picture, and look at it on a
phone's width. Easily missed: a way back to the whole picture after a click that zooms in, which says so
(`(await view.plugin).commands.run('camera.reset')`, on a button and on Escape). Tell whoever asked for the page what
you are not sure of, and that changes are expected.

**Where to put it**: [Netlify Drop](https://app.netlify.com/drop) is the quickest,
[GitHub Pages](https://docs.github.com/pages) stays. A public page shows its data to everybody, and its source in
`source/` too (`--no-source` leaves that out).

`molstar-app --help` lists every option and the exit codes. The steps are functions too:
`import { pack, check } from '@molstar/app-cli'`.
