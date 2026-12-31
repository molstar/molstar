/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';
import { pageText, readmeFile } from '../page-text';

const root = path.resolve(import.meta.dirname, '../..');
const readme = (of: string) => fs.readFileSync(path.join(root, '../..', readmeFile(of)), 'utf8');
const read = (file: string) => fs.readFileSync(path.join(root, 'node_modules', file), 'utf8');
const pages = fs
  .globSync('src/content/docs/v[56]/**/*.{md,mdx}', { cwd: root })
  .map(
    (f) =>
      [
        f.split(path.sep).join('/'),
        fs.readFileSync(path.join(root, f), 'utf8').replace(/^---\n[^]*?^---\n/m, ''),
      ] as const,
  );

describe('a page as Markdown', () => {
  it('has the code it quotes, and nothing of the site’s own', () => {
    expect(pages.length).toBeGreaterThan(40);
    const texts = new Map(pages.map(([f, body]) => [f, pageText(body, read, readme)]));
    const page = texts.get('src/content/docs/v6/start/in-a-page.mdx')!;
    expect(page).toContain("mount('app', structure('1cbs',");
    expect(page).toContain('molstar-view.global.js');
    expect(page).toContain('export const lesson');
    expect(page).not.toMatch(/@author|ExampleCode|ReadmeCode|\?raw/);
    const story = texts.get('src/content/docs/v6/molviewspec/story-in-a-page.mdx')!;
    for (const quoted of ['<iframe src="https://molstar.org/stories-viewer/', '<mvs-story', 'Show me the pocket'])
      expect(story).toContain(quoted);
    expect(texts.get('src/content/docs/v6/selections/query-language.mdx')).toContain('const { generator');
  });

  it('refuses what it cannot say', () => {
    expect(() => pageText('<Tabs>\n', read, readme)).toThrow('Not plain Markdown: <Tabs>');
    expect(() => pageText('<ReadmeCode of="molstar" language="html" has="nothing" />', read, readme)).toThrow(
      'no html block',
    );
    // (a block another readme has is not this one's)
    expect(() => pageText('<ReadmeCode of="molstar" language="html" has="<iframe" />', read, readme)).toThrow(
      'no html',
    );
    expect(() => pageText('<ReadmeCode of="toString" language="html" has="a" />', read, readme)).toThrow(
      'No readme of',
    );
  });
});
