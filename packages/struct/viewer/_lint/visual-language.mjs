/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The visual language's lint-able subset (viewer › Visual language › Lint) over the viewer's sources, so the rules hold
// after the mocks: no raw `<input>`, `<select>`, `<textarea>` or `<button>` in JSX (the components draw controls); no
// inline style setting a control's or a row's look (`border*`, `background*`, `box-shadow`, `outline*`, `padding*`,
// `margin*`, `font*`, `color`: layout, a token's gap and a fixed region's width are allowed); no `--msui-accent` in a
// view's own style (the components apply it); no hard-coded color in an inline style (hex, `rgb()`, `hsl()`). Inline
// styles in every form: a string or a template (over lines), an object (`style={{ … }}`), `el.style.*`, `cssText`,
// `setProperty`; a control made by `document.createElement` counts as raw. Over the viewer's `src` and the Storybook's
// stories of the built viewer (`_stories/viewer/`). Comments are not read. A line may opt out with `// visual-language-ignore: <why>` on the line before.
//
//   node packages/struct/viewer/_lint/visual-language.mjs [files or folders…]   (default: the roots above)

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const here = path.dirname(fileURLToPath(import.meta.url));
/** The viewer's sources and the Storybook's stories of the built viewer. */
const DefaultRoots = [path.join(here, '../src'), path.join(here, '../../storybook/src/_stories/viewer')];

const Controls = '(?:input|select|textarea|button)';
const RawControl = new RegExp(`<${Controls}(?=[\\s>/])`, 'g');
const CreatedControl = new RegExp(`createElement\\(\\s*['"\`]${Controls}['"\`]`, 'g');
const LookName =
  /^(?:border(?:-[a-z-]+)?|background(?:-[a-z-]+)?|box-shadow|outline(?:-[a-z-]+)?|padding(?:-[a-z-]+)?|margin(?:-[a-z-]+)?|font(?:-[a-z-]+)?|color)$/;
const HardColor = /#[0-9a-fA-F]{3,8}\b|\brgba?\(|\bhsla?\(/;
const Accent = /--msui-accent\b/g;

/** `backgroundColor` → `background-color`. */
const kebab = (name) => name.replace(/[A-Z]/g, (c) => `-${c.toLowerCase()}`);

/** The text of `src` with comments blanked (offsets and line numbers kept). */
function stripComments(src) {
  return src
    .replace(/\/\*[\s\S]*?\*\//g, (m) => m.replace(/[^\n]/g, ' '))
    .replace(/(^|[^:'"`\\])\/\/[^\n]*/g, (m, lead) => lead + ' '.repeat(m.length - lead.length));
}

/**
 * The inline styles of a text, each with its offset: `style="…"`, `style={'…'}`, `` style={`…`} `` (over several
 * lines), `style={{ … }}` (an object: its keys as CSS names), `.style.cssText = …`, `.style.<prop> = …` and
 * `.style.setProperty('<prop>', …)`.
 */
function inlineStyles(text) {
  const out = [];
  for (const m of text.matchAll(/style=(?:"([^"]*)"|\{\s*(?:'([^']*)'|`([^`]*)`|"([^"]*)")\s*\})/g))
    out.push({ at: m.index, css: m[1] ?? m[2] ?? m[3] ?? m[4] ?? '' });
  for (const m of text.matchAll(/style=\{\{([\s\S]*?)\}\}/g)) {
    const css = [...m[1].matchAll(/([A-Za-z]+)\s*:\s*([^,]+)/g)].map((k) => `${kebab(k[1])}: ${k[2]}`).join('; ');
    out.push({ at: m.index, css });
  }
  for (const m of text.matchAll(/\.style\.cssText\s*\+?=\s*(?:'([^']*)'|`([^`]*)`|"([^"]*)")/g))
    out.push({ at: m.index, css: m[1] ?? m[2] ?? m[3] ?? '' });
  for (const m of text.matchAll(/\.style\.([A-Za-z]+)\s*=\s*([^;\n]*)/g))
    if (m[1] !== 'cssText') out.push({ at: m.index, css: `${kebab(m[1])}: ${m[2]}` });
  for (const m of text.matchAll(/\.style\.setProperty\(\s*['"`]([a-z-]+)['"`]\s*,\s*([^)]*)\)/g))
    out.push({ at: m.index, css: `${m[1]}: ${m[2]}` });
  return out;
}

/** The problems of one source text: `{ line, rule, text }`. */
export function lintSource(src, file = '') {
  const problems = [];
  const raw = src.split('\n');
  const text = stripComments(src);
  const starts = [0];
  for (let i = 0; i < text.length; i++) if (text[i] === '\n') starts.push(i + 1);
  const lineOf = (offset) => {
    let lo = 0;
    let hi = starts.length - 1;
    while (lo < hi) {
      const mid = (lo + hi + 1) >> 1;
      if (starts[mid] <= offset) lo = mid;
      else hi = mid - 1;
    }
    return lo;
  };
  const at = (offset, rule) => {
    const i = lineOf(offset);
    if (/visual-language-ignore:/.test(raw[i - 1] ?? '')) return;
    problems.push({ line: i + 1, rule, text: raw[i].trim() });
  };
  if (file.endsWith('.tsx')) for (const m of text.matchAll(RawControl)) at(m.index, 'raw-control');
  for (const m of text.matchAll(CreatedControl)) at(m.index, 'raw-control');
  for (const m of text.matchAll(Accent)) at(m.index, 'accent');
  for (const s of inlineStyles(text)) {
    const names = s.css.split(';').map((d) => d.split(':')[0]?.trim() ?? '');
    if (names.some((n) => LookName.test(n))) at(s.at, 'inline-look');
    if (HardColor.test(s.css)) at(s.at, 'hard-color');
  }
  return problems.sort((a, b) => a.line - b.line);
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
