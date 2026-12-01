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

## The strong review
