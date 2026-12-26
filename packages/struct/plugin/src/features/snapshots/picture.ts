/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A description's picture (plugin › Session › Snapshots), a chunk of its own: read, known by its bytes and never by what
// it says it is, its size asked before anything decodes it. Why one is not shown is said to who reads the text: no
// config path, no code (those are the cause's).

import { Task } from '@molstar/core/task';
import { drawingWeight, MaxDrawingWeight } from '@molstar/core/util/drawing-weight';
import { imageHeader } from '@molstar/core/util/image-header';
import { type HeldLocation, readDescribed } from '../../load/described.js';
import { isSecurityRefusal } from '../../security/codes.js';
import { bytesWord } from '../../security/text.js';
import type { StructFeatureContext } from '../../spec.js';
import type { DescribedPicture } from './model.js';

/** Why a picture is not shown, already in the reader's words. */
class NotShown extends Error {}

/** `src`'s picture; `held`: what the plugin has of it. Rejects with why not, in words. */
export async function readPicture(
  ctx: StructFeatureContext,
  src: string,
  held: HeldLocation | undefined,
  signal: AbortSignal | undefined,
): Promise<DescribedPicture> {
  const { maxImageBytes: maxBytes, maxImagePixels } = ctx.config.markdown;
  try {
    const { bytes } = await readDescribed(
      ctx,
      src,
      {
        maxBytes,
        ...(signal ? { signal } : {}),
        malformed: (cause) => new NotShown('It is malformed', { cause }),
      },
      held,
    );
    const { type, width, height } = kindOf(bytes);
    const isDrawing = type === 'image/svg+xml';
    const pixels = isDrawing ? judgeDrawing(bytes) : width * height;
    if (pixels > maxImagePixels)
      throw new NotShown(`Its ${isDrawing ? pixels : `${width} × ${height}`} pixels are more than this viewer shows`);
    return { blob: new Blob([bytes as BlobPart], { type }), pixels };
  } catch (e) {
    if (e instanceof NotShown || Task.isAbort(e)) throw e;
    if (held === 'missing') throw new NotShown('It is not in the story’s file', { cause: e });
    throw new NotShown(wordsOf(e, src, maxBytes), { cause: e });
  }
}

/** What the bytes are. Anything else is refused: under its own type, or none, a page's `blob:` could open as a page. */
function kindOf(bytes: Uint8Array) {
  const header = imageHeader(bytes) ?? (isSvg(bytes) ? { type: 'image/svg+xml', width: 0, height: 0 } : undefined);
  if (!header) throw new NotShown('It is not a picture this viewer shows');
  return header;
}

/** The pixels of a drawing's rasters; refused where it draws too much, or what it draws cannot be told before. */
function judgeDrawing(bytes: Uint8Array): number {
  const w = drawingWeight(new TextDecoder().decode(bytes));
  if (typeof w === 'string') throw new NotShown('It is not a drawing this viewer can judge', { cause: new Error(w) });
  if (w.weight > MaxDrawingWeight) throw new NotShown('It draws more than this viewer shows');
  return w.pixels;
}

/** How much of a drawing may come before its `<svg>` (a license, a document type). */
const MaxProlog = 1 << 16;

/** Whether the text is an SVG document: its element first, after an XML declaration, comments and a document type. */
function isSvg(bytes: Uint8Array): boolean {
  // (a byte order mark is the decoder's to drop)
  const text = new TextDecoder().decode(bytes.subarray(0, MaxProlog));
  let at = 0;
  const past = (end: string) => {
    const i = text.indexOf(end, at);
    at = i < 0 ? text.length : i + end.length;
  };
  for (;;) {
    while (at < text.length && !text[at].trim()) at++;
    if (text.startsWith('<?', at)) past('?>');
    else if (text.startsWith('<!--', at)) past('-->');
    else if (/^<!doctype$/i.test(text.slice(at, at + 9))) {
      const open = text.indexOf('[', at);
      const close = text.indexOf('>', at);
      past(open >= 0 && open < close ? ']>' : '>');
    } else return /^<svg[\s/>]/.test(text.slice(at, at + 5));
  }
}

function wordsOf(e: unknown, src: string, maxBytes: number): string {
  if (!isSecurityRefusal(e))
    return 'Its server did not give it: not there, sent on to another address, or not for this page to read';
  if (e.code === 'struct.security.bound-exceeded') {
    if (/^larger than/.test(e.reason)) return `It is ${e.reason}`;
    return /more than/.test(e.reason)
      ? `It is larger than the ${bytesWord(maxBytes)} this viewer reads`
      : 'It took too long to read';
  }
  if (e.code === 'struct.security.redirect-refused')
    return 'Its server sends on to an address this viewer does not read';
  const host = URL.canParse(src) ? new URL(src).hostname : '';
  return `This viewer does not read pictures from ${host || 'there'}`;
}
