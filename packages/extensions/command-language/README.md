# @molstar/command-language-extension

Run PyMOL, VMD and ChimeraX commands on structures in a web page.

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

Lets people type PyMOL, VMD or ChimeraX commands (`show sticks, ligand`, `mol addrep top`, `color ligand byhetero`) in
Struct*, doing the same thing in Mol* or saying that it cannot. The language layer imports only `@molstar/core` and
`@molstar/struct-query-language`. Entries: `/mount`, `/scripts`, `/struct-plugin` and `/struct-viewer`.

```js
import { mount, pymol } from '@molstar/command-language-extension/mount';

const view = mount('picture', pymol('fetch 1cbs; as cartoon; color red, resn REA'));
```

`vmd(…)` and `chimerax(…)` are the same. The text is the whole picture: `view.update(pymol(text))` says it again, and
lines added at its end keep what the reader changed. A line that does not read is a value, and the picture stays: show
its `message` and its `hint` ("Did you mean color?"):

```js
const { issues } = await view.update(pymol(text));
said.textContent = issues.map((i) => [i.message, i.hint].filter(Boolean).join('\n')).join('\n');
```

A page made with it:
[`examples/script-in-page`](https://github.com/molstar/molstar/tree/master/examples/script-in-page); the rest is in
[Embedding Struct\*](https://molstar.org/docs/v6/viewers/embedding-struct/).

## You need this, use that

| You need                                  | Use                                                                                       |
| ----------------------------------------- | ----------------------------------------------------------------------------------------- |
| a picture that is a script                | `mount('picture', pymol('fetch 1cbs; as cartoon'))` of `/mount`                           |
| a script's answers or images              | `const { outputs, files } = await run(view, pymol('count_atoms organic'))`                |
| scripts beside another way to say a scene | `createMount([Scripts, …])` of `@molstar/struct-viewer/mount`, `Scripts` of `/scripts`    |
| these commands run from code              | `plugin.commands.run('script.run', { dialect: 'pymol', source: 'show sticks, organic' })` |
| ChimeraX's selection in a PyMOL command   | `show sticks, "chimerax: ligand :<5"`                                                     |
| a command none has, or one not done here  | `await plugin.targets.addWords('page', [{ name, about, args, run }])`                     |

[Adding words](https://molstar.org/docs/v6/selections/adding-words/) says what `args` and `run` take.

## Install

```sh
npm install @molstar/command-language-extension@dev
```

It plugs into your app's plugin and takes the packages it plugs into as peers, which npm installs with it: keep them at
one version, so the app has one copy of each.

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/extensions/command-language>
- Licence: MIT
