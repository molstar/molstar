/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The visual language's lint-able subset (viewer › Visual language › Lint) over the viewer's sources, so the rules hold
// after the mocks: no raw `<input>`, `<select>`, `<textarea>` or `<button>` in JSX (the components draw controls); no
// inline style setting a control's or a row's look (`border*`, `background*`, `box-shadow`, `outline*`, `padding*`,
// `margin*`, `font*`, `color`: layout, a token's gap and a fixed region's width are allowed); no `--msui-accent` in a
// view's own style (the components apply it); no hard-coded color in an inline style (hex, `rgb()`, `hsl()`).
// Comments are not read. A line may opt out with `// visual-language-ignore: <why>` on the line before.
//
//   node packages/struct/viewer/_lint/visual-language.mjs [files or folders…]   (default: the viewer's src)

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const here = path.dirname(fileURLToPath(import.meta.url));
const DefaultRoots = [path.join(here, '../src')];

const RawControl = /<(input|select|textarea|button)(?=[\s>/])/;
const LookProps =
  /(?:^|[;{\s"'`])(border(?:-[a-z-]+)?|background(?:-[a-z-]+)?|box-shadow|outline(?:-[a-z-]+)?|padding(?:-[a-z-]+)?|margin(?:-[a-z-]+)?|font(?:-[a-z-]+)?|color)\s*:/;
const HardColor = /#[0-9a-fA-F]{3,8}\b|\brgba?\(|\bhsla?\(/;
const Accent = /--msui-accent\b/;

/** The text of `src` with comments blanked (line numbers kept). */
function stripComments(src) {
  return src
    .replace(/\/\*[\s\S]*?\*\//g, (m) => m.replace(/[^\n]/g, ' '))
    .replace(/(^|[^:'"`\\])\/\/[^\n]*/g, (m, lead) => lead + ' '.repeat(m.length - lead.length));
}

/** The inline `style` values of a line (`style="…"`, `style={'…'}`, `` style={`…`} ``). */
function styleValues(line) {
  const out = [];
  for (const m of line.matchAll(/style=(?:"([^"]*)"|\{\s*(?:'([^']*)'|`([^`]*)`|"([^"]*)")\s*\})/g))
    out.push(m[1] ?? m[2] ?? m[3] ?? m[4] ?? '');
  return out;
}

/** The problems of one source text: `{ line, rule, text }`. */
export function lintSource(src, file = '') {
  const problems = [];
  const raw = src.split('\n');
  const lines = stripComments(src).split('\n');
  const tsx = file.endsWith('.tsx');
  lines.forEach((line, i) => {
    if (/visual-language-ignore:/.test(raw[i - 1] ?? '')) return;
    const at = (rule) => problems.push({ line: i + 1, rule, text: raw[i].trim() });
    if (tsx && RawControl.test(line)) at('raw-control');
    if (Accent.test(line)) at('accent');
    for (const v of styleValues(line)) {
      if (LookProps.test(v)) at('inline-look');
      if (HardColor.test(v)) at('hard-color');
    }
  });
  return problems;
}

/** Every `.ts`/`.tsx` under the roots, tests left out (they plant what they look for). */
function sources(roots) {
  const out = [];
  const walk = (p) => {
    const s = fs.statSync(p);
    if (s.isFile()) {
      if (/\.tsx?$/.test(p)) out.push(p);
      return;
    }
    for (const e of fs.readdirSync(p, { withFileTypes: true })) {
      if (e.name === '_test' || e.name === 'node_modules' || e.name === '_generated') continue;
      walk(path.join(p, e.name));
    }
  };
  for (const r of roots) walk(r);
  return out;
}

export function lintFiles(roots = DefaultRoots) {
  const found = [];
  for (const f of sources(roots))
    for (const p of lintSource(fs.readFileSync(f, 'utf8'), f)) found.push({ file: f, ...p });
  return found;
}

if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  const args = process.argv.slice(2);
  const found = lintFiles(args.length ? args.map((a) => path.resolve(a)) : DefaultRoots);
  if (found.length) {
    console.error(
      `The visual language's lint-able subset (packages/struct/viewer/_lint/visual-language.mjs):\n${found
        .map((p) => `  ${path.relative(process.cwd(), p.file)}:${p.line} ${p.rule}: ${p.text}`)
        .join('\n')}`,
    );
    process.exit(1);
  }
}
