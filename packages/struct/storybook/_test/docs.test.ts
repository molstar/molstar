// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readdirSync, readFileSync, statSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { manualClock, recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { describe, expect, it } from 'vitest';
import { DocsCss } from '../src/_stories/docs/docs-style.js';
import { Hello } from '../src/_stories/docs/hello-extension.js';
import { HelloLazy } from '../src/_stories/docs/hello-lazy.js';
import { type LiveExample, LiveExamples, type LiveOpened } from '../src/_stories/docs/live.js';

// The Docs pages (Struct*/Viewer/Docs): every page they link exists (a docs page by its `<Meta title>`, a story by its
// title and export, as Storybook makes their ids), every spec section they cite is a heading of that spec, every live
// example a page embeds is a story of the live file, and every example opens headless: its viewer made, 1CBS loaded,
// what it does after run clean.

const here = dirname(fileURLToPath(import.meta.url));
const storybook = join(here, '..');
const docs = join(storybook, 'src', '_stories', 'docs');
const repo = join(storybook, '..', '..', '..');

/** The prefix the repository's Storybook gives Struct*'s titles (`storybook/packages.ts`). */
const TitlePrefix = 'Struct*';

/** Storybook's `sanitize`: lower case, every run of punctuation and spaces one `-`, none at the ends. */
function sanitize(s: string): string {
  return s
    .toLowerCase()
    .replace(/[ ’–—―′¿'`~!@#$%^&*()_|+\-=?;:'",.<>{}[\]\\/]/g, '-')
    .replace(/-+/g, '-')
    .replace(/^-+/, '')
    .replace(/-+$/, '');
}

/** An export's story name, as Storybook's `startCase` makes it (`AfterWork` is `After Work`). */
function storyName(key: string): string {
  return key
    .replace(/([a-z])([A-Z])/g, '$1 $2')
    .replace(/([A-Z]+)([A-Z][a-z])/g, '$1 $2')
    .replace(/([a-zA-Z])(\d)/g, '$1 $2')
    .replace(/(\d)([a-zA-Z])/g, '$1 $2')
    .replace(/[_-]+/g, ' ')
    .trim();
}

function files(dir: string, out: string[] = []): string[] {
  for (const name of readdirSync(dir)) {
    if (name === 'node_modules' || name === 'dist' || name === 'lib') continue;
    const p = join(dir, name);
    if (statSync(p).isDirectory()) files(p, out);
    else out.push(p);
  }
  return out;
}

const all = files(join(storybook, 'src'));
const pages = readdirSync(docs).filter((f) => f.endsWith('.mdx'));
const text = (f: string) => readFileSync(join(docs, f), 'utf8');

const read = new Map<string, { level: number; title: string }[]>();

/** A spec's headings, in order, with their levels (each spec read once). */
function headings(path: string): { level: number; title: string }[] {
  const known = read.get(path);
  if (known) return known;
  let fenced = false;
  const hs = readFileSync(join(repo, path), 'utf8')
    .split('\n')
    // a line in a code fence is never a heading (a shell comment, a Markdown sample)
    .filter((l) => {
      if (/^\s*(```|~~~)/.test(l)) fenced = !fenced;
      return !fenced;
    })
    .map((l) => /^(#{1,6}) (.+)$/.exec(l))
    .filter((m): m is RegExpExecArray => !!m)
    .map((m) => ({ level: m[1].length, title: m[2].trim() }));
  read.set(path, hs);
  return hs;
}

/** Whether `chain` is a path of headings: each one under the one before it (deeper, before the section ends). */
function hasChain(hs: readonly { level: number; title: string }[], chain: readonly string[]): boolean {
  const from = (start: number, end: number, rest: readonly string[], level: number): boolean => {
    if (rest.length === 0) return true;
    for (let i = start; i < end; i++) {
      if (hs[i].level <= level) return false;
      if (hs[i].title !== rest[0]) continue;
      let close = i + 1;
      while (close < end && hs[close].level > hs[i].level) close++;
      if (from(i + 1, close, rest.slice(1), hs[i].level)) return true;
    }
    return false;
  };
  return from(0, hs.length, chain, 0);
}

describe('the Docs pages', () => {
  it('are seven, numbered, each titled under Viewer/Docs/', () => {
    expect(pages.length).toBe(7);
    pages.forEach((f, i) => expect(f.startsWith(`${i + 1}-`), f).toBe(true));
    for (const f of pages) expect(/<Meta title="([^"]+)"/.exec(text(f))?.[1], f).toMatch(/^Viewer\/Docs\//);
  });

  it('every ?path=/docs/struct-… in the package names a page that exists', () => {
    const ids = new Set<string>();
    for (const f of all.filter((x) => x.endsWith('.mdx'))) {
      const title = /<Meta title="([^"]+)"/.exec(readFileSync(f, 'utf8'))?.[1];
      if (title) ids.add(`${sanitize(`${TitlePrefix}/${title}`)}--docs`);
    }
    expect(ids.has('struct-viewer-docs-introduction--docs')).toBe(true);
    const dead: string[] = [];
    let found = 0;
    for (const f of pages)
      for (const m of text(f).matchAll(/\?path=\/docs\/(struct-[a-z0-9-]+--docs)/g)) {
        found++;
        if (!ids.has(m[1])) dead.push(`${f}: ${m[1]}`);
      }
    expect(found).toBeGreaterThan(15);
    expect(dead).toEqual([]);
  });

  it('every ?path=/story/struct-… on a page names a story that exists', () => {
    const ids = new Set<string>();
    const unread: string[] = [];
    for (const f of all.filter((x) => /\.stories\.tsx?$/.test(x))) {
      const src = readFileSync(f, 'utf8');
      const title = /const meta: Meta = \{\s*title:\s*'([^']+)'/.exec(src)?.[1];
      // a story file whose meta this reader misses would make its links read as dead (or hide a dead one): said
      if (!title) {
        unread.push(f.slice(storybook.length));
        continue;
      }
      for (const m of src.matchAll(/^export const (\w+)\s*(?::[^=]+)?=/gm))
        ids.add(`${sanitize(`${TitlePrefix}/${title}`)}--${sanitize(storyName(m[1]))}`);
    }
    expect(unread).toEqual([]);
    expect(ids.has('struct-viewer-home--empty')).toBe(true);
    const dead: string[] = [];
    let found = 0;
    for (const f of pages)
      for (const m of text(f).matchAll(/\?path=\/story\/(struct-[a-z0-9-]+)/g)) {
        found++;
        if (!ids.has(m[1])) dead.push(`${f}: ${m[1]}`);
      }
    expect(found).toBeGreaterThan(40);
    expect(dead).toEqual([]);
  });

  it('cite only sections their specs have (`<spec path> › <heading> › …`)', () => {
    const bad: string[] = [];
    let found = 0;
    for (const f of pages)
      for (const m of text(f).matchAll(/`([\w/.-]+\/_spec\/README\.md) › ([^`]+)`/g)) {
        found++;
        const chain = m[2].split(' › ');
        if (!hasChain(headings(m[1]), chain)) bad.push(`${f}: ${m[1]} › ${m[2]}`);
      }
    expect(found).toBeGreaterThan(30);
    expect(bad).toEqual([]);
    // every mention of a spec file is a citation the pattern reads: none skipped silently
    const unparsed: string[] = [];
    for (const f of pages) {
      const t = text(f);
      const mentions = t.match(/_spec\/README\.md/g)?.length ?? 0;
      const cites = [...t.matchAll(/`([\w/.-]+\/_spec\/README\.md) › ([^`]+)`/g)].length;
      if (mentions !== cites) unparsed.push(`${f}: ${mentions} mentions, ${cites} citations read`);
    }
    expect(unparsed).toEqual([]);
  });

  it('every Struct* docs page draws the one docs style (code in prose wraps in the page’s width)', () => {
    const pages = all.filter((f) => f.endsWith('.mdx'));
    expect(pages.length).toBeGreaterThanOrEqual(10);
    for (const page of pages) {
      const text = readFileSync(page, 'utf8');
      expect(text, page).toMatch(/import \{ DocsCss \} from '(\.\/|\.\.\/docs\/)docs-style';/);
      expect(text, page).toContain('<style>{DocsCss}</style>');
      // every table in its scroll wrapper: a wide one scrolls itself, never the page
      const lines = text.split('\n');
      lines.forEach((l, i) => {
        if (l.startsWith('|') && !lines[i - 1]?.startsWith('|'))
          expect(lines[i - 2], `${page}:${i + 1}`).toBe('<div className="docs-scroll">');
      });
    }
    expect(DocsCss).toMatch(/:not\(pre\) > code \{[^}]*white-space: normal;[^}]*overflow-wrap: anywhere;/);
  });

  it('embed only stories the live file exports', () => {
    const live = readFileSync(join(docs, 'live.stories.tsx'), 'utf8');
    const exported = new Set([...live.matchAll(/^export const (\w+)/gm)].map((m) => m[1]));
    const embedded: string[] = [];
    const missing: string[] = [];
    for (const f of pages)
      for (const m of text(f).matchAll(/<Canvas of=\{Live\.(\w+)\}/g)) {
        embedded.push(m[1]);
        if (!exported.has(m[1])) missing.push(`${f}: ${m[1]}`);
      }
    expect(missing).toEqual([]);
    expect(new Set(embedded)).toEqual(exported);
  });
});

/** `run` by an id the typed table does not know (an extension's). */
interface UntypedRun {
  run(id: string, args: object): Promise<unknown>;
}

// The quick lane's representative: the Extending page's extension, eager and lazy, composed headless (no viewer).
describe("the Extending page's extension", () => {
  it.each([
    ['eager', Hello],
    ['lazy', HelloLazy],
  ] as const)('%s: composes, and its command says what is loaded', async (_, extension) => {
    const plugin = await testStructPlugin({ extensions: [extension] });
    try {
      expect(await (plugin.commands as unknown as UntypedRun).run('hello.count', {})).toMatchObject({
        ok: true,
        message: 'Nothing is loaded',
      });
    } finally {
      await plugin.dispose();
    }
  });
});

// Each opens a whole viewer (the first, the viewer's modules cold, over two seconds): the medium lane.
describe('the live examples', { tags: ['medium'] }, () => {
  // the file the stories read, served by its location (jsdom's `import.meta.url` is no file: the fixture port cannot)
  const bcif = new Uint8Array(readFileSync(join(repo, 'data', 'examples', '1cbs_full.bcif')));
  const assets = () => recordingAssets((url) => (url === 'fixture:1cbs_full.bcif' ? bcif : undefined));
  const open = async (example: LiveExample) => {
    const host = document.createElement('div');
    document.body.append(host);
    const opened = await example(host, { assets: assets(), clock: manualClock() });
    await opened.viewer.plugin.settle();
    return { host, opened };
  };

  /** Each example: it opens, 1CBS is its one root, nothing was logged as an error, then its own check. */
  const checks: Record<keyof typeof LiveExamples, (opened: LiveOpened, host: HTMLElement) => Promise<void>> = {
    viewer: async () => {},
    embedded: async (o) => {
      expect(o.viewer.spec.layout?.mode).toBe('embedded');
    },
    // two steps kept after the load, the third undone
    commandsAndUndo: async (o) => {
      const history = o.viewer.plugin.models.history;
      // newest first
      expect(history.steps.value.map((s) => s.label).slice(0, 2)).toEqual([
        'Color polymer by secondary structure',
        'Color all by chain ID',
      ]);
      expect(history.redoable.value.map((s) => s.label)).toEqual(['Show ligand as spacefill']);
    },
    // its command says what is loaded, its overlay counts it
    helloExtension: async (o, host) => {
      expect(await o.viewer.run('hello.count')).toMatchObject({ ok: true, message: '1 loaded: 1CBS' });
      expect(host.textContent).toContain('1 in the scene');
    },
  };

  it.each(Object.keys(LiveExamples) as (keyof typeof LiveExamples)[])('%s opens headless, 1CBS loaded', async (id) => {
    const { host, opened } = await open(LiveExamples[id]);
    try {
      const plugin = opened.viewer.plugin;
      expect(plugin.models.scene.roots.value.map((r) => r.label)).toEqual(['1CBS']);
      const errors = plugin.models.log.entries.value.filter((e) => e.kind === 'error');
      expect(errors.map((e) => e.text)).toEqual([]);
      await checks[id](opened, host);
    } finally {
      await opened.dispose();
      host.remove();
    }
  });
});
