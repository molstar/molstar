/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page's ports for what a view writes (viewer › Export): a download, the clipboard where it takes images and text.
// Shared by the Export and Snapshots chunks.

import type { ExportPorts } from './export-model.js';

/** The page's ports: a download, the clipboard (where it takes images). */
export function browserPorts(): ExportPorts {
  const clip = typeof navigator !== 'undefined' ? navigator.clipboard : undefined;
  const ClipItem = (globalThis as { ClipboardItem?: typeof ClipboardItem }).ClipboardItem;
  return {
    save(file) {
      const url = URL.createObjectURL(
        new Blob([file.bytes as BlobPart], { type: file.type ?? 'application/octet-stream' }),
      );
      const a = document.createElement('a');
      a.href = url;
      a.download = file.name;
      a.click();
      setTimeout(() => URL.revokeObjectURL(url), 1000);
    },
    ...(clip && ClipItem
      ? {
          // the item made now, in the gesture; its data a promise (Safari)
          copyImage: (png: Promise<Blob>) => clip.write([new ClipItem({ 'image/png': png })]),
        }
      : {}),
    ...(clip ? { copyText: (text: string) => clip.writeText(text) } : {}),
  };
}
