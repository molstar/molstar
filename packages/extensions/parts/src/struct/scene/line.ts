/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A part as the line that wrote it, for a message: short, a text cut, never what a label says or a value is.

import { locationName } from '@molstar/core/util/location-name';
import { formatMolScript } from '@molstar/struct-query-language/language/expression-formatter';
import { isMolQL, type MolQL, type PartNode, type Where } from '../parts.js';

const Long = 60;

const cut = (text: string) => (text.length > Long ? `${text.slice(0, Long)}…` : text);

/** (one that is broken deep inside has no text) */
function textOf(e: MolQL): string {
  try {
    return formatMolScript(e).replace(/\s+/g, ' ');
  } catch {
    return (e.head as { readonly name: string }).name;
  }
}

export function whereOf(where: Where | undefined): string {
  if (where === undefined) return 'undefined';
  if (typeof where === 'string') return `'${cut(where)}'`;
  if (isMolQL(where)) return `MolQL ${cut(textOf(where))}`;
  if (Array.isArray(where)) return where.length === 1 ? `[${whereOf(where[0])}]` : `[${where.length} places]`;
  if ('around' in where) return `{ around: ${whereOf(where.around)}, radius: ${where.radius} }`;
  const fields = Object.entries(where).filter(([, v]) => v !== undefined);
  return `{ ${fields.map(([k, v]) => `${k}: ${JSON.stringify(v)?.replaceAll('"', "'")}`).join(', ')} }`.slice(
    0,
    2 * Long,
  );
}

export function lineOf(p: PartNode): string {
  const place = 'isGiven' in p ? `, ${whereOf(p.where)}` : '';
  switch (p.kind) {
    case 'show':
      return `show('${p.type}'${place})`;
    case 'color':
      return `color(${typeof p.color === 'string' ? `'${p.color.slice(0, Long)}'` : `{ theme: '${String(p.color.theme).slice(0, Long)}' }`}${place})`;
    case 'label':
      return `label(…${place})`;
    case 'tooltip':
      return `tooltip(…${place})`;
    case 'tooltips':
      return 'tooltip(…)';
    case 'distance':
    case 'angle':
    case 'dihedral':
      return `${p.kind}(${p.ends.map(whereOf).join(', ')})`;
    case 'focus':
      return `focus(${place.slice(2)})`;
    case 'background':
      return `background('${p.color.slice(0, Long)}')`;
    case 'words':
      return `words(${p.words
        .map((w) => w.name)
        .join(', ')
        .slice(0, Long)})`;
    case 'superpose':
      return `superpose(${p.onto === undefined ? '' : `'${p.onto.slice(0, Long)}'`})`;
    case 'transform': {
      const { as } = p;
      if ('by' in as) return `translate([${as.by.join(', ')}])`;
      if ('axis' in as)
        return `rotate(${typeof as.axis === 'string' ? `'${as.axis}'` : `[${as.axis.join(', ')}]`}, ${as.angle})`;
      return `transform({ ${Object.keys(as).join(', ')} })`;
    }
    case 'spin':
      return 'spin()';
    case 'own':
      return `${p.of.name}(…)`;
    case 'structure':
      return `structure(${typeof p.source === 'string' ? `'${locationName(p.source).slice(0, Long)}'` : '…'})`;
  }
}
