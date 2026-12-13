/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @vitest-environment jsdom

import { describe, expect, it } from 'vitest';
import { parseCifText } from '../cif/text/parser.js';

const text = `data_test
_cell.length_a 10.5
_cell.length_b 20.25
`;

/** `text`'s UTF-8 bytes in a `Uint8Array` of another realm: an iframe's window */
function foreignBytes(text: string): Uint8Array {
  const iframe = document.createElement('iframe');
  document.body.appendChild(iframe);
  const realm = iframe.contentWindow as unknown as { Uint8Array: typeof Uint8Array };
  const bytes = new realm.Uint8Array(new TextEncoder().encode(text));
  iframe.remove();
  return bytes;
}

describe('text CIF from bytes of another realm', () => {
  it('reads them as bytes', async () => {
    const bytes = foreignBytes(text);
    expect(bytes instanceof Uint8Array).toBe(false);
    const result = await parseCifText(bytes).run();
    if (result.isError) throw new Error(result.toString());
    const [block] = result.result.blocks;
    expect(block.header).toBe('test');
    const cell = block.categories.cell;
    expect(cell.getField('length_a')?.float(0)).toBe(10.5);
    expect(cell.getField('length_b')?.float(0)).toBe(20.25);
  });
});
