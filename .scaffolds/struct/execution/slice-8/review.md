# Review: slice-8

The author's look at the whole viewer and a fresh strong review of Struct* (`briefs/review.md`), collected first; at
SORT every entry gets a decision: **fix** (a slice-8 lane), **TODO** (Struct*'s TODO, named) or **drop**.

Entries: `- <where> — saw: <what> — expected: <what> — <blocker | major | minor | polish> [— <screenshot>] — source:
<author | review> — decision: <fix | TODO | drop | open>`

## The author's look

Started 2026-12-01 (the author: "starting of review records, then we sort").

### Docs and status

- Storybook › Struct* › Docs › Principles (`packages/struct/storybook/src/_stories/docs/2-principles.mdx:110`) — saw:
  "Struct\* replaces Mol\* v5's viewer, so what v5 could do stays reachable" — expected: "aims to replace" (the
  author: "instead of replaces... aims to replace"); the same claim wherever else the docs, READMEs or the app say it —
  minor — source: author — decision: open
- Struct* as a whole — saw: no status marking; the app presented as finished — expected: marked **beta** for some time,
  until people test it (the author: "i think we should mark this "beta" for some time until people test it. it turned
  out to be quite a big app"); where: the docs' first page, the app (its title or about), the packages' READMEs and the
  changelog entry — major — source: author — decision: open

### Storybook

- Storybook › Struct* › Viewer › Extensions — saw: five entries (Assembly symmetry, Console, Icons, PAE, Video export);
  16 extensions have Struct* parts (anvil, assembly-symmetry, backgrounds, command-language, debug-helpers, dnatco,
  g3d, geo-export, kinemage, model-archive, pdbe, rcsb, sb-ncbr, video-export, wwpdb, zenodo) — expected: every
  extension gets an entry (the author: "every extension shuold get a storybook entry?"): what it adds (its panels,
  menus, formats, representations), shown live on a local fixture (no network: a fetching one with its loads stubbed)
  — major — source: author — decision: open
- Storybook › Struct* › Docs › Performance, the Specs list — saw: the spec citations (`packages/struct/.../_spec/
  README.md › Session`, …) as code chips that run past the page's right edge, cut off — expected: citations wrap in the
  page's width (a docs-page pattern for code in prose, shared by every docs page) — minor — source: author (the
  screenshot) — decision: open

### Home

- Home (1TQN loaded), the load sections — saw: the built-in sections (Download structure, Open files, Download density,
  Download file, Load trajectory, Download, Paste data) with their chevron right after the label; the extensions'
  sections (Zenodo Import: `packages/extensions/zenodo/src/struct-viewer.tsx`; Tunnels: `packages/extensions/sb-ncbr/
  src/struct-viewer.tsx`) with it at the row's right edge — expected: one section row for both, the chevron at the right
  edge (the author: "the top level ones should get the arrow all the way to the right"); one shared `@molstar/ui` row
  that the host renders for every section, built-in or an extension's, so they can't differ — minor — source: author
  (the screenshot) — decision: open
- Home, the "Download" section (`data.download`, `packages/struct/plugin/src/features/data-loads/index.ts:101`; v5's
  tree root `Download` transformer: raw text or bytes as a data node) — saw: "Download" beside "Download file" (which
  opens what it reads), the two told apart only by their descriptions; the comment above it garbled ("v5's and / v5's
  Download") — expected: "Download data" (the author: "download -> download data?"), the action's label and Home's
  form title (`home-forms.ts` 248, 269, 344 where they are this action's); the comment fixed — minor — source: author —
  decision: open

### Code and comments

- `storybook/packages.ts` 45, 52 — saw: Struct*'s entry called "its design mocks", Seq*'s "the new implementation" —
  expected: what each package is now (Struct*'s docs, viewer and design stories; Seq*) — polish — source: orchestrator
  (the deploy's check) — decision: open

## The strong review
