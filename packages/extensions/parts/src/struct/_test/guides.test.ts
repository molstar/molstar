/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { atomRows, residueRows } from '@molstar/struct-plugin/extension';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import * as api from '../index.js';
import { isPartNode, type Part } from '../parts.js';
import { Page } from './page.js';

// Every line of code of the README and of the docs page's part about parts, run as it is written: an agent copies them.

const Root = new URL('../../../../../../', import.meta.url);
const read = (path: string) => readFileSync(new URL(path, Root), 'utf8');
const Docs = read('apps/docs/src/content/docs/v6/viewers/embedding-struct.mdx');
const Guides = {
  README: read('packages/extensions/parts/README.md'),
  'the docs page': Docs.slice(
    Docs.indexOf('\n## A picture in parts'),
    Docs.indexOf('\n## ', Docs.indexOf('\n## A picture in parts') + 1),
  ),
};
/** Names in the text that are no code to run: options, fields, packages, commands. */
const isCode = (text: string) => /[({'[]/.test(text) && !/^(?:https?:|@|npm )/.test(text);

function codeOf(guide: string): string[] {
  const blocks = [...guide.matchAll(/```js\n([^]*?)```/g)].map((m) => m[1]);
  const spans = [...guide.replace(/```[^]*?```/g, '').matchAll(/(?<!`)`([^`]+)`(?!`)/g)].map((m) => m[1]);
  return [...blocks, ...spans.map((s) => s.replaceAll('\\|', '|')).filter(isCode)];
}

let page: Page;
beforeAll(async () => {
  const context = {
    measureText: () => ({ width: 8 }),
    clearRect() {},
    fillText() {},
    getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
  };
  setCanvasModule({ createCanvas: () => ({ getContext: () => context }) } as never);
  page = await Page.open();
});
afterAll(async () => {
  await page.close();
  setCanvasModule(undefined as never);
  clearFontAtlasCache();
});

/** Rows of what is shown: read, and nothing to show by themselves. */
const Rows = new WeakSet<object>();
function partless<T extends object>(rows: T): T {
  Rows.add(rows);
  return rows;
}

/** Runs `code`; the scenes it shows, and what it is. */
async function run(code: string): Promise<Part[]> {
  const shown: Part[] = [];
  const view = {
    update: (parts: Part) => void shown.push(parts),
    on: (_: string, f: (e: object) => unknown) => {
      f({ at: { chain: 'A', residue: 45, structure: '1CBS' } });
      f({});
    },
    describe: () => undefined,
    residues: async (where?: api.Where) => partless(residueRows(page.plugin, where)),
    atoms: async (where?: api.Where) => partless(atomRows(page.plugin, where)),
    ready: Promise.resolve({ ok: true, issues: [] }),
    plugin: Promise.resolve(page.plugin),
  };
  const mount = (_: string, ...parts: Part[]) => {
    const options = parts.at(-1) as { readAs?: string } | undefined;
    shown.push(options?.readAs ? parts.slice(0, -1) : parts);
    return view;
  };
  const scope: Record<string, unknown> = {
    ...api,
    mount,
    view,
    MolViewSpec: {},
    url: 'https://files.test/crn.cif',
    data: '',
    format: 'pdb',
    entry: '1cbs',
    parts: [api.structure('1cbs')],
    where: 'resi 45-60',
    at: { chain: 'A', residue: 45 },
    rows: [{ residue: 45, color: 'red' }],
    radius: 4,
    matrix: [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 5, 0, 0, 1],
    rotation: [0, 1, 0, -1, 0, 0, 0, 0, 1],
    translation: [5, 0, 0],
  };
  // the page's own names, no import: each is in the package
  const own = code.replace(/^import \{([^}]*)\} from '([^']+)';$/gm, (_, names: string, from: string) => {
    expect(from).toBe('@molstar/parts-extension');
    return names
      .split(',')
      .map((n) => n.trim().split(' as '))
      .map(([name, as]) => {
        expect(api, name).toHaveProperty(name);
        return as ? `const ${as} = ${name};` : '';
      })
      .join('');
  });
  const isStatement = /;\s*$/.test(own) || /^\s*const /.test(own);
  // (what a block names itself is not given)
  const names = Object.keys(scope).filter((n) => !new RegExp(`\\bconst (?:${n}\\b|\\{[^}]*\\b${n}\\b)`).test(own));
  // biome-ignore lint/nursery/noImpliedEval: a guide's code, run as it is written
  const f = new Function(...names, `return (async () => { ${isStatement ? own : `return [${own}]`} })()`);
  const result = (await f(...names.map((n) => scope[n]))) as unknown[] | undefined;
  for (const v of result ?? []) {
    if (v === undefined || v === view || Rows.has(v as object)) continue;
    const isPart = isPartNode(v) || typeof v === 'function' || (Array.isArray(v) && v.every(isPartNode));
    const isSource = typeof v === 'string' ? /^(?:\d\w{3}$|pdb_|AF-|\.\/|https:)/.test(v) : 'url' in (v as object);
    // (a source or a place, as it stands in a text)
    shown.push(isPart ? (v as Part) : isSource ? api.structure(v as string) : api.show('sticks', v as api.Where));
  }
  return shown;
}

/** Lines of a page's own commands: run on the page's plugin, over what it shows (below). */
const Commands = /\bcommands\.(?:commands|run)\b/;

/** What only says a form: a `…` in it, a copy (`wrong.test.ts` has a dimer), or names the reader's own code has. */
const Forms = /…|^\[data-|\{ name, make \}\)$|\bcopy:|\batom\b(?!:)|createMount|\bfile &&/;

describe.each(Object.entries(Guides))('%s', (_, guide) => {
  const lines = codeOf(guide);
  it('has code', () => expect(lines.length).toBeGreaterThan(5));
  it.each(lines.filter((l) => !Forms.test(l) && !Commands.test(l)))('%s', async (code) => {
    // (a structure of a file the test has none of)
    const at = code
      .replace(/'(?:\.\/|https:\/\/…\/)[\w.]+'/g, "'https://files.test/crn.cif'")
      // (one it has, twice: what goes on another)
      .replace(/structure\('1cbr'/g, "structure({ entry: '1cbs', ref: 'b' }")
      .replace("{ url, format: 'pdb' }", "{ url, format: 'cif' }")
      .replace('{ data, format }', "{ url, format: 'cif' }");
    for (const parts of await run(at)) {
      const list = [parts].flat(9) as Part[];
      const has = list.some((p) => isPartNode(p) && p.kind === 'structure');
      const isOnAnother = code.includes('superpose(');
      const left = api.structure({ entry: '1cbs', ref: 'left' });
      const more = isOnAnother && !has ? [api.structure({ entry: '1cbs', ref: 'b' })] : [];
      const r = await page.show(...(has && !isOnAnother ? list : [left, ...more, ...list]));
      expect(r.issues, code).toEqual([]);
    }
  });
});

it('the README’s MolQL is the lesson’s own', () => {
  const lesson = read('examples/parts-in-page/src/lesson.ts');
  const own = lesson.slice(lesson.indexOf('const { generator'), lesson.indexOf('/** What of the protein'));
  expect(own.length).toBeGreaterThan(300);
  expect(Guides.README).toContain(own.trim());
});

describe("the README's lines of commands, on a page's plugin", () => {
  // (a block that has them in a part is run with the others: its `run` is the part's own)
  const lines = codeOf(Guides.README).filter((l) => Commands.test(l));
  it('there are some', () => expect(lines.length).toBeGreaterThan(1));
  it.each(lines)('%s', async (code) => {
    await page.shown(api.structure('1cbs', api.show('cartoon')));
    const { plugin } = page;
    const e = { at: { chain: 'A', residue: 45, structure: '1CBS' } };
    // biome-ignore lint/nursery/noImpliedEval: a guide's code, run as it is written
    const f = new Function('plugin', 'view', 'e', `return (async () => (${code}))()`);
    const r = (await f(plugin, { plugin: Promise.resolve(plugin) }, e)) as { ok?: boolean } | readonly string[];
    if (Array.isArray(r)) expect(r).toContain('focus.set');
    else expect(r).toMatchObject({ ok: true });
  });
});
