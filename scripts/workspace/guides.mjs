/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// What the v6 docs and the packages' READMEs name is there (AGENTS.md, Keep the published agent guides true), from the
// sources alone, for `pnpm lint`:
//
// - an import in a block of code: the package exports that module, and the module that name;
// - a command in a call (`run('camera.reset'`): it is a row of a command table;
// - a link to a docs page: the page and its heading are there; each page has the `description` that `llms.txt` tells it by.
//
// The rest is checked where it is made: an `.mdx` page quotes `examples/` (`ExampleCode`), and that nothing public is
// left off the map of needs is the build's of `molstar` (`scripts/view-map.mjs`).
//
// Usage: node scripts/workspace/guides.mjs

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { exportTargets, resolveExport } from './exports.mjs';

const Docs = 'apps/docs/src/content/docs';

/** The text of each block of code in `languages`, with the line it begins at. */
export function blocksOf(text, languages = ['ts', 'tsx', 'js', 'jsx', 'html']) {
  return [...text.matchAll(/^( *)```(\w+)[^\n]*\n([^]*?)^\1```$/gm)]
    .filter((m) => languages.includes(m[2]))
    .map((m) => ({ code: m[3], line: text.slice(0, m.index).split('\n').length + 1 }));
}

/** The imports of a block, by module: the names, none for a module alone. */
export const importsOf = (code) =>
  [...code.matchAll(/^\s*import\s+(?:([^'";]*?)\s+from\s+)?['"]([^'"]+)['"]/gm)].map(([, what = '', from]) => ({
    from,
    names: (/\{([^}]*)\}/.exec(what)?.[1] ?? '')
      .split(',')
      .map(
        (n) =>
          n
            .trim()
            .replace(/^type\s+/, '')
            .split(/\s+as\s+/)[0],
      )
      .filter(Boolean),
  }));

/** A heading's anchor, as the site makes it. */
export const anchorOf = (heading) =>
  heading
    .replace(/\\/g, '')
    .replace(/\[([^\]]*)\]\([^)]*\)/g, '$1')
    .replace(/`/g, '')
    .trim()
    .toLowerCase()
    .replace(/[^\p{L}\p{N}\s_-]/gu, '')
    .replace(/\s/g, '-');

/** The names a source exports, `export *` followed; `undefined`: one of a package from outside is among them. */
export function namesOf(file, moduleOf, seen = new Set()) {
  if (seen.has(file)) return new Set();
  seen.add(file);
  const text = fs.readFileSync(file, 'utf8').replace(/\/\*[^]*?\*\/|^\s*\/\/.*$/gm, '');
  const names = new Set();
  for (const [, name] of text.matchAll(
    /^export\s+(?:declare\s+)?(?:default\s+)?(?:abstract\s+|async\s+)?(?:const\s+enum|const|let|var|function\*?|class|interface|type|enum|namespace)\s+([\w$]+)/gm,
  ))
    names.add(name);
  for (const [, list] of text.matchAll(/^export\s+(?:type\s+)?\{([^}]*)\}/gm))
    for (const n of list.split(','))
      names.add(
        n
          .trim()
          .replace(/^type\s+/, '')
          .split(/\s+as\s+/)
          .at(-1),
      );
  for (const [, as, from] of text.matchAll(/^export\s+(?:type\s+)?\*\s*(?:as\s+([\w$]+)\s+)?from\s+'([^']+)'/gm)) {
    if (as) {
      names.add(as);
      continue;
    }
    const next = from.startsWith('.') ? sourceOf(path.resolve(path.dirname(file), from)) : moduleOf(from)?.file;
    const more = next && namesOf(next, moduleOf, seen);
    if (!more) return undefined;
    for (const n of more) names.add(n);
  }
  return names;
}

const sourceOf = (file) =>
  [file, ...['.ts', '.tsx'].map((end) => file.replace(/\.js$/, end))].find(
    (f) => /\.tsx?$/.test(f) && fs.existsSync(f),
  );

/** Finds a module of the workspace by what it is imported as: its source, or that there is none. */
function modules(root) {
  const { packages } = JSON.parse(fs.readFileSync(path.join(root, 'scripts/workspace/inventory.json'), 'utf8'));
  const all = new Map(
    packages.map((p) => {
      const dir = path.join(root, p.path);
      return [
        p.name,
        { dir, exports: JSON.parse(fs.readFileSync(path.join(dir, 'package.json'), 'utf8')).exports ?? {} },
      ];
    }),
  );
  return (from) => {
    const name = from
      .split('/')
      .slice(0, from.startsWith('@') ? 2 : 1)
      .join('/');
    const found = all.get(name);
    if (!found) return undefined;
    const target = resolveExport(found.exports, `.${from.slice(name.length)}`);
    const files = exportTargets(target ?? null).map((t) => path.join(found.dir, t));
    return {
      file: files.find((f) => /\.tsx?$/.test(f) && !f.endsWith('.d.ts') && fs.existsSync(f)),
      isThere: files.some((f) => fs.existsSync(f)),
    };
  };
}

const walk = (dir, test, out = []) => {
  for (const e of fs.readdirSync(dir, { withFileTypes: true })) {
    if (['node_modules', 'lib', 'build', 'dist', '_test'].includes(e.name) || e.name.startsWith('.')) continue;
    const full = path.join(dir, e.name);
    if (e.isDirectory()) walk(full, test, out);
    else if (test(e.name)) out.push(full);
  }
  return out;
};

/** The ids of the command tables' rows, and of an extension's stub that tells its commands in a list. */
export const commandsIn = (text) =>
  [...text.matchAll(/^\s+(?:'([a-z][\w-]*\.[\w.-]+)'\??:|id: '([a-z][\w-]*\.[\w.-]+)')/gm)].map((m) => m[1] ?? m[2]);

/** What is wrong in the guides of the workspace at `root`. */
export function guideProblems(root) {
  const moduleOf = modules(root);
  const pages = walk(path.join(root, Docs, 'v6'), (n) => /\.mdx?$/.test(n));
  const readmes = ['packages', 'apps', 'distributions', 'cli', 'servers'].flatMap((d) =>
    walk(path.join(root, d), (n) => n === 'README.md').filter(
      (f) => !f.includes(`${path.sep}_`) && !f.startsWith(path.join(root, 'apps/docs')),
    ),
  );
  const commands = new Set(
    ['packages/struct', 'packages/extensions', 'packages/seq']
      .flatMap((d) => walk(path.join(root, d), (n) => /\.tsx?$/.test(n)))
      .map((f) => fs.readFileSync(f, 'utf8'))
      .filter((t) => /CommandTable|LazyStructExtension/.test(t))
      .flatMap(commandsIn),
  );
  const wrong = [];
  const anchors = new Map();
  const anchorsOf = (file) => {
    if (!anchors.has(file))
      anchors.set(
        file,
        new Set(
          [
            ...fs
              .readFileSync(file, 'utf8')
              .replace(/^```[^]*?^```$/gm, '')
              .matchAll(/^#+ (.+)$/gm),
          ].map((m) => anchorOf(m[1])),
        ),
      );
    return anchors.get(file);
  };
  const names = new Map();
  for (const file of [...pages, ...readmes]) {
    const text = fs.readFileSync(file, 'utf8');
    const at = (line, what) => wrong.push(`${path.relative(root, file)}:${line}: ${what}`);
    if (pages.includes(file) && !/^---\n[^]*?^description: \S[^]*?^---$/m.test(text))
      at(1, 'no description, which llms.txt tells it by');
    if (pages.includes(file) && /^description: .{170}/m.test(text))
      at(1, 'a description over a line and a half in llms.txt');
    for (const { code, line } of blocksOf(text))
      for (const { from, names: wanted } of importsOf(code)) {
        if (!/^(?:@molstar\/|molstar(?:\/|$))/.test(from) || /\.css$/.test(from)) continue;
        const found = moduleOf(from);
        if (!found?.isThere) {
          at(line, `no module '${from}'`);
          continue;
        }
        if (!found.file) continue;
        if (!names.has(from)) names.set(from, namesOf(found.file, moduleOf));
        const has = names.get(from);
        for (const n of wanted) if (has && !has.has(n)) at(line, `'${from}' exports no ${n}`);
      }
    for (const m of text.matchAll(/\brun\(\s*'([a-z][\w-]*\.[\w.-]+)'/g))
      if (!commands.has(m[1])) at(text.slice(0, m.index).split('\n').length, `no command ${m[1]}`);
    for (const m of text.matchAll(
      /\]\((?:https:\/\/molstar\.org)?\/docs\/(v[56](?:\/[\w/-]*?)?)\/?(?:#([\w-]+))?\)/g,
    )) {
      const base = path.join(root, Docs, m[1]);
      const page = ['.md', '.mdx', '/index.md', '/index.mdx'].map((end) => base + end).find((f) => fs.existsSync(f));
      const line = text.slice(0, m.index).split('\n').length;
      if (!page) at(line, `no page ${m[1]}`);
      else if (m[2] && !anchorsOf(page).has(m[2])) at(line, `no heading #${m[2]} in ${m[1]}`);
    }
  }
  return wrong;
}

if (process.argv[1] === fileURLToPath(import.meta.url)) {
  const wrong = guideProblems(path.resolve(path.dirname(fileURLToPath(import.meta.url)), '../..'));
  if (wrong.length) {
    console.error(`The guides name what is not there:\n- ${wrong.join('\n- ')}`);
    process.exit(1);
  }
}
