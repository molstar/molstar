/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The the interaction design's code mocks: an extension's label line, hover from a host's list (the same pipeline as a
// pointer), the picking level for a measuring tool. Imports are the package's; `../api/index.js` holds only what it lacks (the viewer, `loci`, stock formats).

import { type LabelProvider, type ResolvedTarget, type StructPlugin } from '@molstar/struct-plugin';

declare function issuesAt(target: ResolvedTarget): number;
declare function chargeAt(target: ResolvedTarget): number | undefined;
declare const myList: { onHover(fn: (residue: string | undefined) => void): void };

// An extension's label line.
export const ValidationLabel: LabelProvider = {
  id: 'ext:pdbe.validation',
  priority: 10,
  group: 'Validation',
  line: (t) => {
    const n = issuesAt(t);
    return n ? { text: `${n} validation issue${n > 1 ? 's' : ''}`, tone: 'warning' } : undefined;
  },
};

// A line in inline markup: the provider escapes the data it puts in (a name from the file is text).
export const ChargeLabel: LabelProvider = {
  id: 'ext:sb-ncbr.charge',
  line: (t) => {
    const q = chargeAt(t);
    return q === undefined ? undefined : { text: `<b>Charge</b> ${q.toFixed(2)} <small>e</small>`, format: 'html' };
  },
};

export async function exampleInteraction(plugin: StructPlugin) {
  // Hover from a host's own list, lighting every surface; the same pipeline as a pointer.
  myList.onHover((residue) =>
    plugin.commands.run('hover.set', {
      target: residue ? { structures: ['structure-1'], select: { address: residue } } : null,
    }),
  );

  // Picking at element level for a measuring tool, and back.
  await plugin.commands.run('selection.set-granularity', { gesture: 'select', level: 'element' });
}
