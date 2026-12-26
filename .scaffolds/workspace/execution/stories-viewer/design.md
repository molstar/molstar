# Stories viewer v2: design

A page made for reading one published story: `apps/stories-viewer`; seen in Storybook, `Struct*/Viewer/Stories viewer`,
which is the app's own page. Settled: [plan.md](plan.md). What the author can turn is one place, `src/choices.ts` (§10).

## 1. The page

The scene, the step's text, the steps, View, Export and one menu. Nothing of ours on the canvas while the text is there.

| Part | What | Why |
|---|---|---|
| Scene | the canvas alone (`createStructCanvas`), what is under the pointer | buttons over a picture distract from it (the author, 2026-12-26) |
| Header | the story's name, small, but where the step's heading says it; back to the step's view, View, Export, the menu (`⋯`: hide the text, text size, theme, full screen, Edit) | a reader turns the molecule and must find the way back; the name says where one is; the step's own title is the big one |
| Text | the step's title, unless its text starts with a heading; the Markdown at reading size | the way on is the arrows right under it: Next says "Next: \<title>", in its tooltip and its name |
| Foot | the playback bar (`StoryPlaybackBar`, inline): previous, play, next, "3 / 11" opening the list of steps, the animation's control; the narration over it | the same bar as the viewer's, learned once; always in the same place |

Left out, with why: the tool rail, the Scene tree, the command menu, selection, the sequence (a story has said what to
look at); axes and scale bar (chrome over somebody's picture).

**The composition** is `StoryPluginSpec` (`@molstar/struct-plugin/story`) with Audio and the exports' stubs: no Focus,
Selection, Measure or pointer binding, so a click or a double click changes nothing. Its features and commands are a
test's list: one more is a decision.

**View** (sliders): Background (the story's, White, Dark), Illumination, Shadows, Outlines, "Reset to the story's". Laid
over the story by `canvas.set-shown-look`, never into it: it stays from step to step, for this visit; an item not
touched is each step's own. Illumination waits while a step plays or spins, and says so. **Export**: a picture (1, 2 or 4 times the scene's size, with or without background), a video
(the step's animation, or one turn), a 3D model, the story's own file; what is seen, the look included. Each loads at
its first press. On a tall page they open under the scene, 44 px rows.

### 1.1 Sizes

- **Wide**: the scene, and the text at its right, 36% of the page between 340 and 560 px, a line at most 68 characters.
- **Tall** (portrait, or under 560 px wide): the scene over the text, 44% of the height; the text scrolls between it and
  the foot; the foot is at the bottom edge, its buttons 44 px, centred: either thumb reaches them. v1 split on portrait
  too, but its steps were at the top of the picture.
- **A phone on its side** is the wide page.
- **The text hidden**: the scene takes the page, the foot is a pill over its bottom. The header's tools
  are one group in the picture's corner, "Show the text" first, dim until the pointer, the focus or a touch comes near.
- The page never scrolls as a whole; only the text does. Decided by the page's own box (a container query), so an
  `iframe` is laid out as a page of its size.

### 1.2 Look

- `@molstar/ui`'s tokens, themes light, dark and the system's; the reading text is 16/24, headings 20/28 (small 14/20,
  large 20/28). The UI's own 12 px is for controls, not for reading.
- **The scene's background is the story's.** MolViewSpec's default is white, so a story that names none is white in the
  dark theme too (decision 1).

## 2. States

| State | The page |
|---|---|
| Opening | the layout at once: a skeleton where the text goes, the scene empty; what is being read in the scene's corner after 400 ms ("Downloading… 1.2 MB") |
| Slow | the same line goes on saying bytes; after 10 s it adds a Cancel. No spinner over the page |
| Failed | in the text's place: "The story could not be opened.", the reason, Try again |
| A part failed (one structure of a step) | the story is told; a line over the text says what is missing, with Try again |
| No story in the address | what the page is for, a link to the published stories. Not an error |
| A step being read | the text changes at once, the old scene stays until the new one is there, the corner line after 400 ms |
| No text in any step | the scene alone with the pill and the tools in its corner; no button to show a text that is not there |
| No text in this step | its title; the text's place stays, so the scene does not jump |
| Narration | its bar while a step or a link opened one: play or pause, where it is, close. A browser refuses sound before the first press: then the bar stands there, paused, ready to play |
| Transition | plays as the step shows (never by itself under reduced motion); its control in the step row unfolds a scrubber |

The end does not wrap: Previous is off at the first step, Next at the last; the way back is the list of steps, or the story's own link.
Why: going round looks like a mistake to someone who reads.

## 3. What else belongs in it

| | |
|---|---|
| Text size, theme | yes: small, medium, large; light, dark, as the system (default); in the menu, kept in the browser |
| Look, export | yes: §1. The look is not kept: one for this story should not darken the next |
| Full screen | yes: the menu and `f`; for a talk. Hidden where the browser has none (an iPhone) |
| Table of steps | yes, as the list "3 / 11" opens. No sidebar: it would be a third column beside a text |
| Resume by address | yes: `#<key>` is the step shown, replaced at each step (no history entry), read at the start (`firstSnapshot`) and when it changes. Sharing a step is copying the address |

Settings are kept under the app's own key, never the viewer's.

## 4. Keys

| Key | |
|---|---|
| `←` `→` | the step before, the next, wherever the focus is but in a field, a slider or an open menu |
| `↑` `↓` `Space` `Page Up` `Page Down` | the text, also when nothing has the focus |
| with the focus in the scene | arrows turn, `+` `-` zoom, `0` the step's view, as `mount` has it; `←` `→` are then the scene's |

`Space` is not play: on a page of text it scrolls. A step's number and title are announced as it changes (the bar does).

## 5. Addresses

| Parameter | |
|---|---|
| `story-id` | v1's: a published story; wins over `story-url` |
| `story-url` | v1's: any `.mvsj` or `.mvsx` |
| `story-session-url` | v1's: only where Edit leads |
| `data-format` | v1's: read and ignored, the bytes say what they are |
| `theme` | new: `light`, `dark`, `auto`, for this visit; not kept |
| `example` | new: one of the page's own six, where no story is named |
| `embed` | new: `1` for an `iframe`: no kept settings, no `f`; the menu stays |
| `#<key>` | new: the step |

Everything in the address is a stranger's: read with origin `url`, the story's own reads as `file`, under the `app`
policy (public `https:` only). `story-session-url` goes into a link, encoded, and is never read.

### 5.1 Links

- **Edit in MolViewStories**: as v1: by `story-id`, else by `story-session-url`, else not there.
- No "Open in Mol\* Viewer" for now (the author, 2026-12-25): Export was its main use.
- v1's "Source Code" goes: it is the reader's last question and the app's README answers it.

## 6. A story in somebody's page

An `iframe` of this page with `embed=1` where a page is not programmed; `mount` for one scene; the parts of §7 for a
layout of one's own; and **an element, `@molstar/mvs-stories`** (the author, 2026-12-25; `reviews/design-element.md` taken
whole, with the coordinator's decisions). Its rules are the package's: `packages/struct/mvs/stories/_spec/README.md`; its
look in Storybook, `Embedding/A story in an article`.

- **API**: `src`, `step`, `theme`, `tools`; the properties `story`, `step`; `story-load`, `story-step`, `story-error`;
  `--mvs-story-accent`. Not: `story-id`, methods, `plugin`, `::part`, framework types in a path of their own. More can come
  later and break nobody.
- **A part of the page**: no ground of its own, the page's font, light or dark as the text around it.
- **One view** for the page and the element (`StoryView`, its `inline`); the app imports it from the package.
- **The name**: v1's private app had it; it is `@molstar/mvs-stories-app` now, its files, page and elements the same. v1's
  tag is `mvs-stories-viewer`: both can be on one page.

### 6.1 Images in the text

**Shown**, unlike Struct\*'s links. A story's pictures are part of what it tells (the myoglobin painting of MotM 1), v1
shows them, and the reader chose to open this story. The cost: the picture's server sees the reader's address. It sees
it for the structures already, whose hosts the story names too, so nothing new is given away. Bounds: `https:` and
`data:image/` only, no private network, no referrer, read as they come near the view and let go of with the step, bounded each and together
(`config.markdown`), at most 420 px high (a press shows the whole). One no page may read (no CORS) is
a link with why: an `<img>` of its address would follow a redirect past the policy. An `.mvsx`'s own pictures come from its bytes. In the Struct\* viewer the default stays links: a file opened
there was not chosen as a page to read.

## 7. What Struct\* and @molstar/ui gained

Each general, its rule in the specs, its line in the changelog: `@molstar/struct-viewer/story` (both bars, the player);
`models.snapshots` `title`, `coming`, `missing`, `picture`; `data.load-mvs` `file()`, `partial`; `audio.seek`,
`audio.open`; `createMarkdownHost`'s `images: 'policy'`; `Markdown` and `PlaybackBar` size `lg`, `wrap: false`;
`canvas.set-shown-look`; `StoryPluginSpec`.

**Left: a story's camera on a tall canvas crops the sides**, as v1's does on the same canvas. A `camera` node is a
position with a vertical field of view: the author's word in every MolViewSpec viewer; only `focus` is fitted.

## 8. The app, its build, the deploy

- `apps/stories-viewer` (`@molstar/stories-viewer-app`, private, not in `molstar`'s distribution):
  `address.ts`, `page.tsx` (what is the page's; the story is `@molstar/mvs-stories`' view), `index.html` (the theme before the first paint).
- `scripts/deploy.js` copies it to `stories-viewer/v2/` (`--stories-v2-prefix`); `stories` stays v1's. Pushed
  only with `--stories-v2` until the author passes the page. `--out <folder> --only <app,…>` prepares a part elsewhere, to compare.

### 8.1 Size

| Measured 2026-12-25, minified | gzip | |
|---|---|---|
| **the page's start** (the static imports, 2 files) | **1,258 kB** | bound 1,300; raw 3,875 kB, `budgets.json` 4,070 |
| v1, one file | 1,737 kB | React and the classic UI in it |

- None of the build's 170 chunks has code of React or the classic UI, the exports' included.
- The first load of the kinase, medians of 3: at 130 ms a request the first paint at 0.16 s, the story there at 1.8 s; at
  Chrome's fast 4G 0.2 s and 3.9 s. Later: the next step's files read while this one is read.

## 9. Lanes

- [x] **PARTS** (§7). [x] **APP**. [x] **DEPLOY**: v1's files byte for byte as before, shown by a run into a scratch folder.
- [x] **ELEMENT** (§6): the package, the rename, its README, docs page and Storybook page; read, mended, read again.
- [x] **PARITY** (`parity.md`): the six examples and the published stories, v1 beside v2 by step: the picture, the links that run, the
  sound. Differences listed for the author, not fixed silently.
- [ ] **GATE**: the author, desktop and phone, light and dark.

## 10. Open to the author

The first three are a line each in `choices.ts` of `@molstar/mvs-stories`.

1. **The scene of a story that names no background**: white in every theme (built: MolViewSpec's default, what the
   colours were chosen on), or the page's. A default only: View changes it.
2. **Pictures in the text shown** (built, §6.1), or links as in Struct\*.
3. **The steps do not wrap** (built, §2), or go round as v1's.
4. **The element shows View and Export** (built, §6), or only where `tools` asks for them.
