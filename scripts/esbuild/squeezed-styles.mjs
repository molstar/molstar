/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import fs from 'node:fs';

/**
 * A stylesheet's text without what only a reader needs: indents, line ends, the space after a property's colon, a
 * rule's last semicolon. For CSS as `packages/ui/core/scripts/css.mjs` writes it (a declaration a line, no comments);
 * no value, selector or order changes. A line inside a value or a selector list keeps its line end.
 */
export function squeezeCss(css) {
  return css
    .replace(/^[ \t]+/gm, '')
    .replace(/^([\w-]+): /gm, '$1:')
    .replace(/ \{$/gm, '{')
    .replace(/([{};])\n+/g, '$1')
    .replace(/;\}/g, '}');
}

/** A generated style module (`_generated/x.css.ts`) with the CSS in its template squeezed. */
export function squeezeStyles(source) {
  const open = source.indexOf('`', source.indexOf('defineStyles('));
  const close = source.lastIndexOf('`');
  if (open < 0 || close <= open) return source;
  return source.slice(0, open + 1) + squeezeCss(source.slice(open + 1, close)) + source.slice(close);
}

/**
 * The generated style modules' CSS squeezed in a production build: esbuild minifies the code around a string, not the
 * string, and the UI's styles are strings (`@molstar/ui`'s styles § 9).
 */
export const squeezedStylesPlugin = {
  name: 'molstar-squeezed-styles',
  setup(build) {
    build.onLoad({ filter: /[\\/]_generated[\\/][^\\/]+\.css\.(ts|js)$/ }, async ({ path: input }) => ({
      contents: squeezeStyles(await fs.promises.readFile(input, 'utf8')),
      loader: input.endsWith('.ts') ? 'ts' : 'js',
    }));
  },
};
