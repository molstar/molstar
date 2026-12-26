# Stories viewer v2: MolViewSpec stories on Struct\*

The author, 2026-12-25: an updated version of the `mvs-stories` app on `packages/ui`, with the nicer new look; the
deploy script builds it into a `v2` subfolder.

## Today

- `apps/mvs-stories` (React, the classic UI): the page `stories-viewer/v1/` on molstar.org (`?story-id`, `?story-url`,
  `?story-session-url`, `?data-format`), the elements `<mvs-stories-viewer>` and `<mvs-stories-snapshot-markdown>`
  (linked by `context-name`), the script's `mvsStories` (`loadFromURL`, `loadFromData`, `loadFromID`,
  `downloadCurrentStory`, `getContext`, `MVSData`), and `build/mvs-stories/` in `molstar`.
- Struct\* has the parts: the Story card and its stepper (`packages/struct/viewer/src/views/story/`), the playback bar
  (`playback.tsx`), narration, markdown with command links; the example stories run in Storybook
  (`Viewer/MolViewSpec stories`).

## Settled

1. **v1 stays as it is**: its page at `stories-viewer/v1/`, its files in `molstar`, its elements and script. Why:
   published links and pages that load `molstar@latest`.
2. **v2 is an app of its own**, a composition of Struct\*'s and `@molstar/ui`'s parts, no React, deployed to
   `stories-viewer/v2/` beside v1 by `scripts/deploy.js`, with a `--<app>-prefix` like the others.
3. **A v1 address works in v2** with `v1` replaced by `v2`: the same query parameters, the same meaning.
4. A part a story needs and Struct\* lacks is added to Struct\* or `@molstar/ui` for every app, not to this one.
5. **No "Open in Mol\* Viewer"** for now (the author, 2026-12-25).
6. **A web component in a package of its own**, `@molstar/mvs-stories`, for a CDN and for npm: a much simpler API than the
   viewer's, its root a shadow root for the styles (the author, 2026-12-25). It and the page compose one story view. v1's
   private app package, which has the name today, is renamed; its files, page and elements stay.
7. **A few looks of the reader's own, and export** (the author, 2026-12-25): background, illumination and the like laid
   over the story, not into it; export because it was the main reason for "Open in Mol\* Viewer". The canvas stays clean:
   both are in the text's header.
8. **The plugin is a story's** (the author, 2026-12-25): no Focus, Selection or anything else a click would change.
9. A story is an untrusted document: the read policy, links and scripts as in the Struct\* viewer.

## Lanes

- [x] DESIGN: `design.md` (at most 200 lines) and a working page in Storybook; reviewed; looked at by the author
- [x] APP: the page, its parameters, View and Export; tests
- [x] ELEMENT: its design (`design.md` §6) and a draft in Storybook, reviewed; then the package, its README, the docs page
- [x] PARITY (`parity.md`): every example story and the published ones that can be read, v1 beside v2
- [x] DEPLOY: the script, the README, the changelog, its docs page
- [ ] GATE: the author's eye: desktop, phone, light, dark
