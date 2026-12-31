// @vitest-environment jsdom
// @module-tag medium

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { start } from '../start.js';

// The example on its own page, with no graphics (jsdom).

const read = (path: string) => readFileSync(resolve(import.meta.dirname, path));
let made: readonly { dispose(): unknown }[] = [];
beforeEach(() => {
  document.body.innerHTML = /<body[^>]*>([\s\S]*)<script/.exec(read('../index.html').toString())![1];
  vi.stubGlobal('fetch', async (url: string | Request) => {
    const name = `${typeof url === 'string' ? url : url.url}`.split('/').pop();
    return new Response(read(`../../../../data/examples/${name}`));
  });
});
afterEach(async () => {
  for (const m of made) await m.dispose();
  document.body.innerHTML = '';
});

it('shows the structure and the ring, with no feature the page did not name', async () => {
  const at = (name: string) => `${location.origin}/${name}`;
  const files = { structure: at('1tup.bcif'), genes: at('p53-targets.tsv'), chromosomes: at('grch38.chrom.sizes') };
  const [page] = await start(files);
  made = [page];
  const { plugin } = page;
  await plugin.settle();
  expect(plugin.models.scene.resolveStructures().refs).toHaveLength(1);
  const sequence = (plugin.models as unknown as { sequence: { source: { value: string }; viewer(): Promise<any> } })
    .sequence;
  expect(sequence.source.value).toBe('svs');
  expect((await sequence.viewer()).context.layouts.rings).toBeDefined();
  expect(plugin.commands.get('data.load-svs')).toBeDefined();
  for (const gone of ['data.load-volume', 'data.load-mvs', 'animation.play']) {
    expect(plugin.commands.get(gone as never)).toBeUndefined();
  }
  // nothing went wrong on the way (a part left out, a file not read)
  // (jsdom has no graphics, and that is said)
  const wrong = plugin.log.entries.value.filter((e) => e.kind === 'warning' || e.kind === 'error');
  expect(wrong.filter((e) => e.code !== 'struct.view.create-failed')).toEqual([]);

  // the page's list, from the table the ring reads: a gene pressed is selected on the ring
  const buttons = [...document.querySelectorAll<HTMLButtonElement>('#genes button')];
  expect(buttons).toHaveLength(12);
  const gene = buttons.find((b) => b.textContent === 'CDKN1A')!;
  gene.click();
  expect(gene.getAttribute('aria-pressed')).toBe('true');
  expect(document.getElementById('about')!.textContent).toContain('stops the cell');
  // (the chromosomes are a file too: there is a place to select once it is read)
  const band = await sequence.viewer();
  await vi.waitFor(() => {
    gene.click();
    expect(band.selection.value.value.shown.parts[0]?.system).toContain('chr6');
  });
});
