/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A long script in a page, compressed: a third of its size. It is put back and run where it stands, before the next one,
// so a page's scripts run in the order and at the time they did. The browser's own decompressor answers later, which a
// script that waits for `DOMContentLoaded` or names the one before it would not survive: so the page brings a small one.

import { toBase64 } from '@molstar/core/util/base64';

/** Shorter ones stay as they are written, to be read. */
const Long = 64 * 1024;

/** `unpackScript(size, base64)`: inflates (RFC 1951) and runs the script in place. Plain text: it is put into pages. */
export const UnpackScript = `function unpackScript(size, packed) {
  const text = atob(packed);
  const data = new Uint8Array(text.length + 4);
  for (let i = 0; i < text.length; i++) data[i] = text.charCodeAt(i);
  const out = new Uint8Array(size);
  let at = 0, bits = 0, held = 0, to = 0;
  const need = (n) => { while (held < n) { bits |= data[at++] << held; held += 8; } };
  const take = (n) => { need(n); const v = bits & ((1 << n) - 1); bits >>>= n; held -= n; return v; };
  // codes as a table by their next bits: symbol * 16 + length
  const table = (lengths) => {
    const max = Math.max(1, ...lengths), t = new Uint16Array(1 << max);
    for (let length = 1, code = 0; length <= max; length++, code <<= 1)
      for (let s = 0; s < lengths.length; s++) {
        if (lengths[s] !== length) continue;
        let turned = 0;
        for (let i = 0; i < length; i++) turned |= ((code >> i) & 1) << (length - 1 - i);
        for (let i = turned; i < t.length; i += 1 << length) t[i] = s * 16 + length;
        code++;
      }
    return { t, max };
  };
  const next = ({ t, max }) => { need(max); const e = t[bits & ((1 << max) - 1)]; bits >>>= e & 15; held -= e & 15; return e >> 4; };
  const order = [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15];
  for (let last = 0; !last; ) {
    last = take(1);
    const type = take(2);
    if (type === 0) {
      at -= held >> 3;
      bits = held = 0;
      const n = data[at] | (data[at + 1] << 8);
      out.set(data.subarray(at + 4, at + 4 + n), to);
      at += 4 + n;
      to += n;
      continue;
    }
    let lengths = [], literals = 288;
    if (type === 1) for (let i = 0; i < 320; i++) lengths.push(i < 144 ? 8 : i < 256 ? 9 : i < 280 ? 7 : i < 288 ? 8 : 5);
    else {
      literals = take(5) + 257;
      const all = literals + take(5) + 1, first = new Array(19).fill(0);
      for (let i = 0, n = take(4) + 4; i < n; i++) first[order[i]] = take(3);
      const codes = table(first);
      while (lengths.length < all) {
        const s = next(codes);
        if (s < 16) lengths.push(s);
        else {
          const v = s === 16 ? lengths[lengths.length - 1] : 0;
          for (let n = s === 16 ? 3 + take(2) : s === 17 ? 3 + take(3) : 11 + take(7); n--; ) lengths.push(v);
        }
      }
    }
    const symbols = table(lengths.slice(0, literals)), distances = table(lengths.slice(literals));
    for (let s = next(symbols); s !== 256; s = next(symbols)) {
      if (s < 256) { out[to++] = s; continue; }
      const l = s - 257, le = l < 8 || l === 28 ? 0 : (l >> 2) - 1;
      let n = l === 28 ? 258 : l < 8 ? l + 3 : ((4 + (l & 3)) << le) + 3 + take(le);
      const d = next(distances), de = d < 4 ? 0 : (d >> 1) - 1;
      const back = d < 4 ? d + 1 : ((2 + (d & 1)) << de) + 1 + take(de);
      for (; n--; to++) out[to] = out[to - back];
    }
  }
  const script = document.createElement('script');
  script.text = new TextDecoder().decode(out);
  document.currentScript.after(script);
  script.remove();
}`;

/** The script's text that unpacks and runs `code`; undefined where the code is better as it is. */
export async function packedScript(code: string): Promise<string | undefined> {
  if (code.length < Long || typeof CompressionStream === 'undefined') return undefined;
  const bytes = new TextEncoder().encode(code);
  const stream = new Blob([bytes]).stream().pipeThrough(new CompressionStream('deflate-raw'));
  const packed = toBase64(new Uint8Array(await new Response(stream).arrayBuffer()));
  return packed.length < bytes.length * 0.8 ? `unpackScript(${bytes.length}, "${packed}")` : undefined;
}
