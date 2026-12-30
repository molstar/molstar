/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { runInNewContext } from 'node:vm';
import { describe, expect, it } from 'vitest';
import { unzip } from '@molstar/core/util/zip/zip';
import { Task } from '@molstar/core/task';
import {
  DataFolder,
  dataTable,
  inlinePage,
  inlineScript,
  MolstarScript,
  readTable,
  sceneFiles,
  StoryScript,
  tagsOf,
  templateFiles,
  zipFiles,
} from '../index.js';

const bytes = (text: string) => new TextEncoder().encode(text);
const text = (b: Uint8Array | undefined) => new TextDecoder().decode(b);

/** Runs a table's script as a page does; the table it left. */
function run(script: string, at = 'https://lab.org/app/data/files.js') {
  const scope: { document: unknown; URL: unknown; molstarPacked?: Record<string, { base64?: string; file?: string }> } =
    {
      document: { currentScript: { src: at } },
      URL,
    };
  runInNewContext(script, scope);
  return scope.molstarPacked!;
}

describe('the table of files', () => {
  it('has the bytes by their addresses, and nothing in them ends the script it is in', () => {
    const { files } = dataTable([{ address: './</script><b>.cif', bytes: bytes('data_x') }], 'file');
    const script = text(files.get('files.js'));
    expect(script).not.toContain('</script');
    const [[address, file]] = Object.entries(run(script));
    expect(address).toBe('./</script><b>.cif');
    expect(atob(file.base64!)).toBe('data_x');
  });

  it('in modules, as files beside the script, each of a name of its own', () => {
    const made = dataTable(
      [
        { address: 'https://a.org/x/1abc.cif', bytes: bytes('a') },
        { address: 'https://b.org/1abc.cif?key=1', bytes: bytes('b') },
        { address: 'https://b.org/', bytes: bytes('c') },
      ],
      'modules',
    );
    expect([...made.files.keys()]).toEqual(['1abc.cif', '1abc-2.cif', 'b.org', 'files.js']);
    const table = run(text(made.files.get('files.js')));
    expect(table['https://b.org/1abc.cif?key=1'].file).toBe('https://lab.org/app/data/1abc-2.cif');
  });

  it.each(['file', 'modules'] as const)(
    'is read again, to add to (%s); a script of somebody else is none',
    (layout) => {
      const first = dataTable([{ address: './a.cif', bytes: bytes('a') }], layout);
      const known = readTable(text(first.files.get('files.js')))!;
      expect(known).toEqual(first.table);
      const second = dataTable([{ address: './sub/a.cif', bytes: bytes('b') }], layout, known);
      expect(Object.keys(run(text(second.files.get('files.js'))))).toEqual(['./a.cif', './sub/a.cif']);
      expect(second.files.has('a.cif')).toBe(false);
      expect(readTable('window.files = {}')).toBeUndefined();
    },
  );
});

describe('a page', () => {
  it('its tags, none of a comment or of a script’s text', () => {
    const html = `<!-- <img src="no"> --><script>const s = '<img src="no">'</script><IMG alt="a > b" src=yes.png>`;
    expect(tagsOf(html).map((t) => [t.name, t.attributes.src])).toEqual([
      ['script', undefined],
      ['img', 'yes.png'],
    ]);
  });

  it('with its files in it: what waited for the page is at its end, in order', async () => {
    const files: Record<string, string> = {
      'data/files.js': 'table()',
      'app.js': `run('</script></body><!--')`,
      's/a.css': 'p{background:url(../i/a.png)}',
      'i/a.png': 'PNG',
    };
    const page = `<!DOCTYPE html><head><script src="data/files.js"></script><link rel="stylesheet" href="./s/a.css"></head><body><script defer src="app.js"></script><img src='i/a.png' alt="$&"><p>end</p></body>`;
    const { html, left } = await inlinePage(page, async (p) => (p in files ? bytes(files[p]) : undefined));
    expect(left).toEqual([]);
    expect(html).toContain(
      '<head><script>table()</script><style>p{background:url("data:image/png;base64,UE5H")}</style>',
    );
    expect(html).toContain('<img src="data:image/png;base64,UE5H" alt="$&"><p>end</p>');
    expect(html.endsWith(`<script>run('\\x3c/script></body>\\x3c!--')</script>\n</body>`)).toBe(true);
  });

  it('says what is not in it', async () => {
    const page =
      '<script src="https://a.org/x.js"></script><script type="module" src="m.js"></script><img src="no.png">';
    const { html, left } = await inlinePage(page, async () => undefined);
    expect(html).toBe(page);
    expect(left.map((l) => l.why)).toEqual(['outside', 'module', 'missing']);
  });

  it('a script’s text means the same in the page', () => {
    const code = `['</script>', '<!--'].join('|')`;
    expect(runInNewContext(inlineScript(code))).toBe('</script>|<!--');
  });
});

it('zips files by their paths', async () => {
  const zipped = await zipFiles(new Map([['a/b.txt', bytes('x'.repeat(1000))], ['c.png', bytes('png')]])); // biome-ignore format: short
  expect(zipped.length).toBeLessThan(500);
  const back = (await Task.create('', (ctx) => unzip(ctx, zipped.buffer)).run()) as Record<string, Uint8Array>;
  expect(text(back['a/b.txt'])).toBe('x'.repeat(1000));
});

describe('the page of a story of one’s own', () => {
  it('says its words as words, and no source that nobody gave', () => {
    const story = { title: 'A <b> & "c"', scene: 'my%20story.mvsj' };
    const files = templateFiles('story', { version: '6.0.0', story });
    expect(Object.keys(files)).toEqual(['index.html', 'style.css', 'icon.svg']);
    expect(files['index.html']).toContain('<h1>A &lt;b&gt; &amp; &quot;c&quot;</h1>');
    expect(files['index.html']).toContain('mvs-stories@6.0.0/');
    expect(files['index.html']).not.toContain('1STP');
  });

  it('with its files beside it, plain scripts from its own folder, the data first', () => {
    const page = { title: 'T', scene: 'a "b".molsx' };
    for (const [files, script] of [
      [templateFiles('story', { version: '6.0.0', story: page, isPacked: true }), StoryScript],
      [sceneFiles(page, { version: '6.0.0', isPacked: true }), MolstarScript],
    ] as const) {
      const scripts = tagsOf(files['index.html']).flatMap((t) => (t.name === 'script' ? [t.attributes.src] : []));
      expect(scripts.slice(0, 2)).toEqual([`${DataFolder}/files.js`, script]);
      expect(files['index.html']).not.toMatch(/https:(?!\/\/molstar\.org)/);
    }
    expect(sceneFiles(page, { version: '6.0.0' })['app.js']).toContain('{ session: "a \\"b\\".molsx" }');
  });
});
