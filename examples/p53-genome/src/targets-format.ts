/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { defineExtension } from '@molstar/seq-core/extension';
import { BedRuntime } from '@molstar/seq-core/runtimes/bed';

// #region translate
/** The table of targets as BEDPE, a line a link: from its first gene, the one that switches, to each of the others, then its effect. */
export function linksOf(table: string): string {
  const [head, ...rows] = table
    .trim()
    .split(/\r?\n/)
    .map((line) => line.split('\t'));
  const pick = (row: string[], ...names: string[]) => names.map((name) => row[head.indexOf(name)]);
  const place = (row: string[]) => pick(row, 'chromosome', 'start', 'end');
  const [from, ...to] = rows;
  return to.map((gene) => [...place(from), ...place(gene), ...pick(gene, 'effect')].join('\t')).join('\n');
}
// #endregion

/** A format of this page's own: Seq* asks it to open a source, it translates the file and lets Seq*'s reader go on. */
export const TargetsFormat = defineExtension({
  id: 'targets',
  version: '1.0.0',
  // the version of SeqViewSpec it is written for
  requires: '0.14',
  registry: [
    {
      kind: 'format-runtime',
      runtime: {
        name: 'targets:links',
        formats: ['target-links'],
        // #region format
        async open({ uri, ...source }, context) {
          const bytes = await context.assets.readBytes(uri!, context.signal);
          const value = linksOf(new TextDecoder().decode(bytes));
          return BedRuntime.open({ ...source, format: 'bedpe', value }, context);
        },
        // #endregion
      },
    },
  ],
});
