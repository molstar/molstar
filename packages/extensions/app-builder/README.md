# @molstar/app-builder-extension

Makes a page that uses Mol\* stand alone: files in, a package out. Pure, the same in Node and in a page. What most
people want is the command over it, [`@molstar/app-cli`](https://www.npmjs.com/package/@molstar/app-cli).

- `dataTable(files, layout)`: the files a page reads, by the addresses it reads them from, as a script to load before
  Mol\*. `structure('1tup')` then draws with no network.
- `inlinePage(html, read)`: the page with its scripts, styles and pictures in it.
- `zipFiles(files)`: a zip of them.
- `templateFiles('app' | 'story', { version })`: readable source to go on from, a file a name; `story` takes the title
  and the address of a document of one's own.
- `noteText({ data })`: what a package says to whoever changes it next (`HOW-TO-CHANGE.md`).
