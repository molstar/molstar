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
// `setProperty`; a control made by `document.createElement` counts as raw. Over the viewer's `src`, the Storybook's
// stories of the built viewer (`_stories/viewer/`) and Seq*'s packages (its stories left out). And over every package and
// app: no `var()` of a `--msui-*` token that nothing sets (with a fallback too, but in `@molstar/ui`, whose own is a
// knob a host may set). What Seq* still breaches is counted by file and rule in `visual-language-breaches.json`: more
// fails, and so does fewer, so the counts only shrink. Comments are not read. A line may opt out with `// visual-language-ignore: <why>` on the line before.
//
//   node packages/struct/viewer/_lint/visual-language.mjs [files or folders…]   (default: the roots above)

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const here = path.dirname(fileURLToPath(import.meta.url));
const repo = path.join(here, '../../../..');
/** The viewer's sources, the Storybook's stories of the built viewer, Seq*'s packages. */
const DefaultRoots = [
  path.join(here, '../src'),
  path.join(here, '../../storybook/src/_stories/viewer'),
  ...['core', 'viewer', 'ext-rondo', 'examples'].map((p) => path.join(repo, 'packages/seq', p, 'src')),
];
/** What draws with the tokens: every package and app but the classic UI (its own look). */
const TokenRoots = [
  'packages/ui/core/src',
  ...['packages/struct', 'packages/seq', 'packages/extensions', 'apps'].flatMap((area) =>
    fs
      .readdirSync(path.join(repo, area))
      .map((p) => `${area}/${p}/src`)
      .filter((p) => fs.existsSync(path.join(repo, p))),
  ),
].map((p) => path.join(repo, p));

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

/** Every `.ts`/`.tsx` (or what `kinds` says) under the roots, tests left out (they plant what they look for). */
function sources(roots, kinds = /\.tsx?$/) {
  const out = [];
  const walk = (p) => {
    const s = fs.statSync(p);
    if (s.isFile()) {
      if (kinds.test(p)) out.push(p);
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

/** The `--msui-*` names a text sets: a declaration, an object's key, a `setProperty` or `setStyle`. */
export function tokensSet(src) {
  const out = [];
  for (const m of stripComments(src).matchAll(/(var\(\s*)?(--msui-[\w-]*\w)(?=['"`]?\s*(?::|,\s))/g))
    if (!m[1]) out.push(m[2]);
  return out;
}

/** The `var()`s of a token not in `set`: `{ line, rule, text }`. `knobs`: one with a fallback is a host's to set. */
export function lintTokens(src, set, knobs = false) {
  const lines = src.split('\n');
  const text = stripComments(src);
  const problems = [];
  // (a name built in a template, `--msui-text-${size}`, is not read)
  for (const m of text.matchAll(/var\(\s*(--msui-[\w-]+)(\$\{)?\s*(,)?/g)) {
    if (m[2] || set.has(m[1]) || (knobs && m[3])) continue;
    const line = text.slice(0, m.index).split('\n').length;
    problems.push({ line, rule: 'undefined-token', text: `${m[1]}: ${lines[line - 1].trim()}` });
  }
  return problems;
}

/** Every use of a token nothing sets, over the packages and the apps. */
export function lintTokenFiles(roots = TokenRoots) {
  const files = sources(roots, /\.(?:tsx?|css|scss)$/).map((file) => ({ file, src: fs.readFileSync(file, 'utf8') }));
  const set = new Set(files.flatMap((f) => tokensSet(f.src)));
  const ui = path.join(repo, 'packages/ui/');
  return files.flatMap(({ file, src }) => lintTokens(src, set, file.startsWith(ui)).map((p) => ({ file, ...p })));
}

/** What is found beyond the counts listed by file and rule, and the listed that are found less often. */
export function beyondListed(found, listed) {
  const by = new Map();
  for (const p of found) {
    const key = `${path.relative(repo, p.file).split(path.sep).join('/')} ${p.rule}`;
    by.set(key, [...(by.get(key) ?? []), p]);
  }
  const more = [...by].flatMap(([key, all]) => (all.length > (listed[key] ?? 0) ? all : []));
  const fewer = Object.entries(listed)
    .filter(([key, n]) => (by.get(key)?.length ?? 0) < n)
    .map(([key, n]) => `${key}: ${by.get(key)?.length ?? 0} left of ${n}, lower it`);
  return { more, fewer };
}

export const listedBreaches = () =>
  JSON.parse(fs.readFileSync(path.join(here, 'visual-language-breaches.json'), 'utf8'));

if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  const args = process.argv.slice(2);
  // files named: everything in them
  const { more, fewer } = args.length
    ? { more: lintFiles(args.map((a) => path.resolve(a))), fewer: [] }
    : beyondListed([...lintFiles(), ...lintTokenFiles()], listedBreaches());
  if (more.length || fewer.length) {
    console.error(
      `The visual language's lint-able subset (packages/struct/viewer/_lint/visual-language.mjs):\n${[
        ...more.map((p) => `${path.relative(process.cwd(), p.file)}:${p.line} ${p.rule}: ${p.text}`),
        ...fewer.map((f) => `visual-language-breaches.json: ${f}`),
      ]
        .map((l) => `  ${l}`)
        .join('\n')}`,
    );
    process.exit(1);
  }
}
