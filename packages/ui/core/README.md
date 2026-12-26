# @molstar/ui

Mol* shared UI: a JSX DOM runtime on core's reactive states, the shell, the stage and components

A layer under the viewers. For a molecule in a web page, start with
[`molstar`](https://molstar.org/docs/v6/start/in-a-page/); in an app, with
[`@molstar/struct-viewer`](https://molstar.org/docs/v6/viewers/embedding-struct/).

The UI shared by Struct* and Seq*: a small JSX DOM runtime on `@molstar/core`'s reactive states (`@molstar/ui/dom`), the
shell, the stage, the command layer and menu, the status line, the selection grammar and the components apps compose. It
holds general mechanisms, not any one app's concepts. For authors of Mol* apps and viewers, and of any page that wants
one part: each is imported by itself and brings only what it is made of.

## Install

```sh
npm install @molstar/ui@dev
```

In `tsconfig.json` (bundlers read it too):

```json
{ "compilerOptions": { "jsx": "react-jsx", "jsxImportSource": "@molstar/ui/dom" } }
```

## A first page

A button with a tip and a menu, in `<div id="app"></div>`:

```tsx
import { Button } from '@molstar/ui/components/button/button';
import { openMenu } from '@molstar/ui/components/context-menu/open-menu';
import { mountUi } from '@molstar/ui/elements/mount';
import { state } from '@molstar/ui/state';

const picked = state('nothing yet');

mountUi(document.getElementById('app')!, () => (
  <div style="padding: 24px;">
    <Button
      aria-haspopup="menu"
      title="What to do with the sample"
      onClick={(e) =>
        openMenu({ below: e.currentTarget as Element }, [
          { id: 'open', label: 'Open', run: () => picked.set('Open') },
          { id: 'remove', label: 'Remove', danger: true, separated: true, run: () => picked.set('Remove') },
        ])
      }
    >
      Sample
    </Button>
    <p>Picked: {picked}</p>
  </div>
));
```

JSX makes real DOM nodes, once; a state in it (`picked`) is followed in place. `mountUi` returns what takes the content
off again. There is no stylesheet to link. In a custom element of your own extend `UiElement`
(`@molstar/ui/elements/ui-element`); `render` of `@molstar/ui/dom` alone brings no styles.

## Theme and colors

`mountUi(el, content, { theme })`: `auto` (the system's, the default), `light`, `dark`, `blue` or `contrast`, kept on
the element as `data-msui-theme`. For your page's own colors set tokens **on that element**, not on one around it: every
surface, line and shade is mixed from them there. This palette is a light one, so its page is
`mountUi(app, content, { theme: 'light' })`; for `auto` give one for the dark too, in
`@media (prefers-color-scheme: dark)`.

```css
#app {
  --msui-bg: #fdf6e3;
  --msui-fg: #3b2f1e;
  --msui-accent: #b5410a;
}
```

A class of your own on a component (`class="mine"`) needs its place in the rule: `.card .mine { … }`, or `style`, or a
token (`.mine { --msui-control-height: 32px }`). `.mine { … }` alone loses, by design: so does a page's `button { … }`,
which would otherwise bend every control.

## What there is

| For                                                                    | Import                                                                                                             |
| ---------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------ |
| A part                                                                 | `@molstar/ui/components/<part>/<part>`, as `@molstar/ui/components/table/table`                                    |
| A menu                                                                 | `@molstar/ui/components/context-menu/open-menu`                                                                    |
| What stays beside something: a card, a popover                         | `@molstar/ui/components/popover/floating`, with `@molstar/ui/components/card/floating-card` in it                  |
| Tips where `mountUi` is not used: without them a `title` shows nothing | `installTooltips` of `@molstar/ui/components/tooltip/tooltip`                                                      |
| An icon                                                                | by its name: `IconName` of `@molstar/ui/icons` lists them, Storybook's Components/Icon draws them                  |
| Undo and redo                                                          | `@molstar/ui/history/history-model`                                                                                |
| Commands, their keys, their menu                                       | `@molstar/ui/commands/manager`, `@molstar/ui/commands/root-keys`, `@molstar/ui/commands/command-menu/command-menu` |
| Messages and running tasks                                             | `@molstar/ui/status/status-model`, `@molstar/ui/status/status-line`                                                |
| A form over parameters                                                 | `@molstar/ui/forms/params/params-form`                                                                             |
| Docked panels and windows                                              | `@molstar/ui/shell/shell-model`, `@molstar/ui/shell/shell-view`, `@molstar/ui/shell/parts/*`                       |
| Tools over a canvas                                                    | `@molstar/ui/stage/stage`                                                                                          |
| A part in React, React in a view                                       | `UiPart` and `reactView` of `@molstar/ui/react`                                                                    |

## A key without the commands

An action's `keys` only say its key. The commands listen for theirs; a page without them listens itself, as for Undo:

```ts
import { HistoryShortcuts } from '@molstar/ui/history/history-commands';
import { chordMatches, fieldKeepsChord, isMac } from '@molstar/ui/keys/keys';

/** A page's `keydown`: ⌘Z on macOS, Ctrl+Z elsewhere; a text field keeps its own. */
export const undoKey = (history: { undo(): unknown }) => (e: KeyboardEvent) => {
  if (fieldKeepsChord(e) || !chordMatches(HistoryShortcuts.undo, e, isMac())) return;
  e.preventDefault();
  void history.undo();
};
```

What each does and why is in the specs, in the repository: `src/<area>/_spec/` and `src/components/<part>/_spec/` of
[packages/ui/core](https://github.com/molstar/molstar/tree/master/packages/ui/core/src).

## About

Part of [Mol\*](https://molstar.org) v6, published as `@molstar/*` packages at one version. v6 is in development: a
`dev` release may change its APIs before 6.0.0.

- Documentation: <https://molstar.org/docs/v6/>
- Source: <https://github.com/molstar/molstar/tree/master/packages/ui/core>
- Licence: MIT
