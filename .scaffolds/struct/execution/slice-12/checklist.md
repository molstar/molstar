# Checklist: slice-12

<!-- Stage 1: the first hour -->
- [x] GATE 0: the six questions and [drafts/parts.md](drafts/parts.md), as recommended (the author, 2026-12-24)
- [x] **FIXES-EMBED** (normal) EMBED-1 a page reads its own server: relative, and its own origin over `http:`
- [x] FIXES-EMBED: EMBED-2 a composed extension's load actions, presets, keywords and settings are read
- [x] FIXES-EMBED: EMBED-8 the viewer never takes the host page's focus at start
- [x] FIXES-EMBED: EMBED-9 a container with no position or no size: the canvas stays in it, or the mistake is said
- [x] FIXES-EMBED: EMBED-10 a format of an unknown category is refused, not loaded to nothing
- [x] FIXES-EMBED: EMBED-12, 13, 14, 17 the theme's rail item, "Show" without History, two viewers in one element, a click's empty label
- [x] **SPEC** (core) `overrides` and `add` typed by `StructParts`; EMBED-5, 6, 7 refused by name; the views' context, its type
- [x] SPEC: the entries named, `./*` closed, the viewer's and the plugin's
- [x] **CANVAS** (normal, after slice-11's SHELL-FIRST) `createStructCanvas`, its entry, its size
- [x] **DOCS** (normal) the pages, the examples `struct-canvas`, `struct-react-panel`, `struct-less-tabs`, each built and tested
- [x] DOCS: a storybook group `Embedding`, a page a way to embed, each in a stand-in host page with its code beside it, run from the example's own source
- [ ] GATE 1: the three examples followed from the docs alone

<!-- Stage 2: the middle -->
- [x] **PARTS** (core, after slice-10's ACTIONS) sections, inspector blocks, actions as entries; one override, three places
- [x] PARTS: the `frame` place; the test that leaves out each id in turn; no dead control; the example `struct-parts`
- [ ] **MOUNT** (core) `createStructUi`; Export alone; then planned again
- [ ] MOUNT, next ([drafts/mount-next.md](drafts/mount-next.md), reviewed): PANELS, SELECTION-ALONE, VALUE, CONTROL, SCENE-ALONE, ONE HOST done
- [x] ONE HOST: its fresh review: `reviews/code-panels-alone.md`
- [x] A session keeps what was loaded from every format: kinds taken from the registered formats, 34 swept, read and closed (2026-12-25): `reviews/code-sessions.md`
- [ ] PARTS, MOUNT: their pages in `Embedding`: a part left out, added, replaced; a panel alone, several in one page
- [ ] **REACT** (normal) `/react`; the Vite example
- [ ] **SCRIPT** (normal) the script-tag build in the distribution, its page tested
- [ ] **the novice pass** from the docs and the packed packages: a canvas, a panel, a part replaced; once
- [ ] the fix lane: its failures
- [ ] the measurements against the plan's budgets
- [ ] GATE: last
- [ ] FINALIZE
