# Parts of @molstar/ui in a React page

A small photo album (made-up data, nothing loaded): React owns the page, and the parts in it are
[`@molstar/ui`](../../packages/ui/core/README.md)'s, through `@molstar/ui/react`. No molecules, no engine, no Struct\*:
`package.json` names `@molstar/core` and `@molstar/ui` alone.

```sh
pnpm dev:examples -- ui-react   # http://localhost:1338/examples/ui-react/build/, watching the sources
pnpm -C examples/ui-react build # esbuild → build/
pnpm -C examples/ui-react typecheck
```

- [`src/album.ts`](src/album.ts): what the album holds and does, without React and without a document: states, the
  selection (`ListSelection`), undo (`HistoryModel`), the commands (`CommandManager`).
- [`src/index.tsx`](src/index.tsx): the page. `UiPart` shows a part in React's tree (`Tree`, `CommandButton`,
  `CommandMenu`; `Crop` over an `<img>` of React's own), `useReactive` reads a state, `useScopeEffect` installs the keys
  (`rootKeys`) and the tooltips; the theme is an attribute React sets.
- [`src/parts.tsx`](src/parts.tsx): a part of the page's own, composed of the library's (`TextInput`, `Slider` and
  `ChoiceRow` in a form) with its JSX: the file's first line says so, and React's JSX stays in the other files.
- [`src/picture.ts`](src/picture.ts): the made-up photos.

To try: pick photos with Shift and ⌘ (Ctrl), change the light of several at once, give one a title (one undo step), draw
a crop on the picture, undo with ⌘Z, open the commands with ⌘K; close the album and open it again.
