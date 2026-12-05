/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One docs style for every Struct* docs page (each page draws it: `<style>{DocsCss}</style>` after its `Meta`, so it
// lives while the page does and reaches no other package's pages). Code in prose wraps inside the page's width:
// Storybook's inline code never breaks (`white-space: nowrap`), and a spec citation (`packages/struct/.../_spec/
// README.md › Session`) ran past the page's right edge, cut off. Code blocks (`pre`) keep their own scroll, and so
// does a table wider than the page, in its wrapper (`<div className="docs-scroll">` around every table: viewer ›
// Layout L5, a table may scroll sideways, the page never).

export const DocsCss = `
.sbdocs :not(pre) > code {
  white-space: normal;
  overflow-wrap: anywhere;
  word-break: normal;
}
.sbdocs .docs-scroll {
  max-width: 100%;
  overflow-x: auto;
}
.sbdocs td :not(pre) > code,
.sbdocs th :not(pre) > code {
  overflow-wrap: anywhere;
}
`;
