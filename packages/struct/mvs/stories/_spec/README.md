# `@molstar/mvs-stories`

A MolViewSpec story, told: the view (`view.tsx`), which `apps/stories-viewer` shows as a page and `<mvs-story>` as a
part of somebody's. The README is the element's contract.

## 1. Files

| File                       |                                                                                       |
| -------------------------- | ------------------------------------------------------------------------------------- |
| `index.ts`                 | the entry: defines the element                                                        |
| `element.ts`               | `<mvs-story>`: when to draw, what is told; no code of Mol\* but its version           |
| `mount-inline.tsx`         | what draws, loaded late: the view as a part of a page, the page's theme, ink and font |
| `view.tsx`, `styles.ts`    | the scene, the text, the steps, View and Export; laid out by its own box              |
| `reader.ts`, `words.ts`    | the reading of one story with no page: tested headless; the words of a failure        |
| `compose.ts`, `choices.ts` | the plugin (no Selection, Focus, Measure); what our page decides for its readers      |
| `testing.ts`               | a story's document and plugin, for the tests here and the app's                       |

`./view` and `./testing` are our own page's: no contract, said in the README.

## 2. The element

- **Small, then late**: the start is the element alone (2 files, 30 kB, 10 gzipped); one chunk is what a story starts
  with (`molstar.mergeStart` names `mount-inline.tsx`; 1,264 kB gzipped, under the page's bound of 1,300). A first story
  brings 1,770 kB of code gzipped in 55 files, as the stories page does; its own data is beside that. Why: a page pays
  for a story when its reader comes near it.
- **One address**: the whole path at an exact version. jsDelivr answers a bare address in place, so a relative chunk of
  it would miss: `any-address.js` (`jsdelivr` in `package.json`, written by the build) imports the whole path. unpkg
  redirects: its field names the file itself.
- **One plain script too** (`build/mvs-story.global.js`, `molstar.single` with `format: 'iife'`; 2,587 kB gzipped, its
  bound in `budgets.json`): the same element, all it draws with in it. Why: a page opened from a disk runs no module and
  finds no chunk. A page from a server has the module, 10 kB until a story comes near. `mvs-story.light.global.js`
  (`light: true`) is it without particles and WebGPU (the app builder's `_spec`, Size).
- **Files packed with the page** (plugin › Security › Packed files) are read by the address the tag and the story say;
  from a disk `src` is against `PackedBase`, which stands for the page's folder.
- **A session of the viewer** (`src` ending in `.molsx`, `.molsj`) is a story by its snapshots, from the first whatever
  step it was saved at; one with none says that `mount` shows it. Known by its address: the canvas gets its features
  before anything is read.
- **A canvas only near the window**: drawn within a screen of it, let go of over two away, at its step when it is back,
  its last picture in its place meanwhile; what it told is not told again. Why: a browser keeps about 16 contexts, fewer
  on a phone, and takes the oldest without asking. A story in a hidden tab is far too.
- **Moved in the page it stays** (a microtask is waited); a new `src` or `story` is a new reading, and the last one
  asked for is the one told.
- **What is inside the tag stands until the story does**, and again with nothing to show (`src` taken away), with the
  reason where the story could not be opened. An element that holds much of the page was not closed: the console says
  so.
- **While nothing of the story is there** the middle of the box says "Loading the story…", in the page's font and ink:
  from the start's own code, 300 ms after it is wanted, until its text or its failure (`InlineStory.waits`); not over
  the last picture of one coming back. Why: the late chunk and the story take seconds on a slow line, and an empty box
  reads as broken.
- **Nothing of ours stands over the picture** while the text is there: what acts on the scene is in the text's header.
  With no text to hold them, the tools are one group in a corner, dim until the pointer, the focus or a touch of the
  picture comes near, "Show the text" first. Why: a reader looks at the picture, not at buttons.
- **A part of the page**: no ground; ink and font are the computed ones where it stands, followed. No `theme`: dark
  where the text is light. Why: the reader's system says nothing of a page that is always white. A forced theme that is
  not the page's brings its own ground and ink: the page's would not read on it (`data-apart`; the ground is a rule of
  the element that has the theme, as a variable set above it would be the page's). Controls keep our font.
- **`←` `→` only with the focus in it**, stopped there. Why: `↑ ↓ Space` never given back trap a keyboard's reader; a
  deck of slides that hears `→` too turns its slide.
- **The wheel and a finger** are `mount`'s rule (`createStructCanvas`' `scroll: 'page'`).
- **Under 760 px the text is under the scene, 640 px high**; under 560 px View and Export are in the menu (`⋯`). The
  height is a rule of `:host`: any of the page's wins, a stretched one too (`flex: 1`): what is in it is laid out by
  `inset: 0`, as a height of 100% of a stretched box is none.
- **Whose reads**: `src` and `story` as `host`; what a document names as `file` under the `embedded` policy, the folder
  of `src` the page's own too (`config.security.folders`). Why: a page at `/lesson/1` and its story at `/data/` would
  fail on localhost and work online.
- **A failure** names the whole address and the likely reason (`whyNotRead`), once: `story-error`, the console, and in
  the text's place. No picture is no failure of the story: the text and the steps are told.
- **Its sheet is a constructed one**: a page's `style-src` does not stop it.
- **Its controls have their tips** (`installTooltips` on the page's root, the element's too): the arrows' name the step
  they go to, which nothing else on the page does.
- **The focus in a text that goes** (a link to a step) is the text's then. Why: on `body`, `→` did nothing.
- **Taken out for good it leaves nothing** but its styles' one sheet and the scheduler's one `message` listener (core's,
  for the page's life): no listener, live region or picture.
- **Defined once a page**: the first stays; the console names both, each by version and address.
