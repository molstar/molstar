/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The view as a small picture (viewer › Export, Snapshots): v5's image of a saved session and of a story's step, through
// the one image path (`export.image`), a PNG data URL of 256 px on its long side.

import type { StructPlugin } from '@molstar/struct-plugin';

/** A PNG as a `data:` URL. */
export function pngDataUrl(png: Uint8Array): string {
  let bin = '';
  for (let i = 0; i < png.length; i += 0x8000) bin += String.fromCharCode(...png.subarray(i, i + 0x8000));
  return `data:image/png;base64,${btoa(bin)}`;
}

/** The view as a small PNG data URL (v5's image), through the one image path; none without a view. */
export async function viewThumbnail(plugin: StructPlugin): Promise<string | undefined> {
  const view = plugin.views.value[0];
  if (!view || !plugin.commands.get('export.image')) return undefined;
  const [w, h] = view.size.value;
  const k = 256 / Math.max(w, h, 1);
  const r = await plugin.commands.run(
    'export.image',
    {
      size: { width: Math.max(32, Math.round(w * k)), height: Math.max(32, Math.round(h * k)) },
      format: 'png',
    },
    { quiet: true },
  );
  if (!r.ok || !(r.value instanceof Uint8Array)) return undefined;
  return pngDataUrl(r.value);
}
