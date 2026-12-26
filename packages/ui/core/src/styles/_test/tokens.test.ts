/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readdirSync, readFileSync } from 'node:fs';
import path from 'node:path';
import { describe, expect, it } from 'vitest';

// The tokens the sheets read (styles §1): each is set somewhere, and what floats has one edge and shadow (§6).

const root = path.resolve(import.meta.dirname, '../..');
const sources = readdirSync(root, { recursive: true, encoding: 'utf8' })
  .filter((f) => /\.(css|tsx?)$/.test(f) && !/(^|[\\/])(_generated|_test|_stories)[\\/]/.test(f))
  .map((file) => ({ file, text: readFileSync(path.join(root, file), 'utf8').replace(/\/\*[\s\S]*?\*\//g, '') }));
const sheets = sources.filter((s) => s.file.endsWith('.css'));

describe('the tokens the sheets read', () => {
  it('each read without a fallback is set by a sheet or a component', () => {
    const set = new Set<string>();
    for (const { text } of sources)
      for (const m of text.matchAll(/(--msui-[\w-]+)(?=['"`]?\]?\s*[:,])/g)) if (!isRead(text, m.index)) set.add(m[1]);
    const unset = sheets.flatMap(({ file, text }) =>
      [...text.matchAll(/var\((--msui-[\w-]+)\s*\)/g)].filter((m) => !set.has(m[1])).map((m) => `${file}: ${m[1]}`),
    );
    expect(unset).toEqual([]);
  });

  it('what is the same in every theme is set at a root only: a theme inside it keeps what an app set (§6)', () => {
    const { text } = sheets.find((s) => s.file.endsWith('foundations.css'))!;
    const blocks = [...text.matchAll(/([^{}]*)\{([^{}]*)\}/g)].filter((m) =>
      /^\s*--msui-(font|radius|text-(xs|sm|md|lg)|unit|corner)\b/m.test(m[2]),
    );
    expect(blocks.length).toBe(2);
    for (const [, selector, body] of blocks) {
      expect(selector).toContain('[data-msui-theme]:not([data-msui-theme] *)');
      // no color there: an ink's own would not reach what derives from it
      expect(body).not.toMatch(/--msui-(bg|fg|accent|shade|line|surface)\)/);
    }
  });

  it('each layer of the z order is one a sheet or a component is on', () => {
    const layers = [...sheets.find((s) => s.file.endsWith('foundations.css'))!.text.matchAll(/(--msui-z-[\w-]+):/g)];
    const unread = layers.map((m) => m[1]).filter((n) => !sources.some((s) => s.text.includes(`var(${n}`)));
    expect(unread).toEqual([]);
  });

  it('an edge of the line’s color with a shadow is `--msui-float`, `--msui-overlay` or `--msui-edge`, never written out', () => {
    const own = sheets
      .filter((s) => !s.file.endsWith('foundations.css'))
      .filter((s) => /0 0 0 1px var\(--msui-line\),\s*var\(--msui-shadow-/.test(s.text))
      .map((s) => s.file);
    expect(own).toEqual([]);
  });
});

/** Whether the token at `at` is in a `var()`. */
function isRead(text: string, at: number) {
  return /var\(\s*$/.test(text.slice(Math.max(0, at - 8), at));
}
