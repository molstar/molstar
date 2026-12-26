# @molstar/struct-query-language

Read PyMOL, VMD, ChimeraX, Jmol and MolScript selections in JavaScript.

```js
import { compileScript } from '@molstar/struct-query-language/compile';

const expression = compileScript('vmd', 'within 5 of name FE'); // MolQL; what does not read throws, with why
```

For a molecule in a web page, start with [`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

MolScript (MolQL) expression builders, the script parser, compilation and validation, and transpilers from PyMOL, VMD,
ChimeraX and Jmol selection languages. Used by `@molstar/model` and by anyone who writes or translates selections;
import from its subpaths, e.g. `@molstar/struct-query-language/transpile`.

## You need this, use that

| You need                                                 | Use                                                        |
| -------------------------------------------------------- | ---------------------------------------------------------- |
| a PyMOL, VMD, ChimeraX or Jmol selection as MolQL        | `compileScript('pymol', text)`, `/compile`                 |
| what an unknown name in the text means (an object)       | its option `resolveName`                                   |
| a word the language does not have, alone or with a value | its option `words` (`LanguageWords`, `/transpilers/words`) |
| which word a text used that nothing has                  | the `UnknownWordError` it throws: `word`, `compared`       |

## Install

```sh
npm install @molstar/struct-query-language@dev
```

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/struct/query-language>
- Licence: MIT
