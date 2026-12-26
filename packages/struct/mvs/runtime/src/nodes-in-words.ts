/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Area, AreaEntry } from '@molstar/core/util/areas-in-words';
import type { ParamsSchema } from '@molstar/mvs-builder/tree/generic/params-schema';
import { MVSTreeSchema } from '@molstar/mvs-builder/tree/mvs/mvs-tree';

// MolViewSpec's nodes in words, from the schema a document is checked with (`describe({ can })` of a view that takes one).

const short = (text: string, max: number) => (text.length > max ? `${text.slice(0, max - 1)}…` : text);

type Fields = Extract<ParamsSchema, { type: 'simple' }>['fields'];
const nameOf = ([name, f]: [string, Fields[string]]) => `${name}${f.required ? '' : '?'}`;
const lineOf = ([name, f]: [string, Fields[string]]) =>
  `${nameOf([name, f])}: ${short(f.type.name, 200)}${f.required ? '' : `, default ${short(JSON.stringify(f.default) ?? 'none', 60)}`}. ${short(f.description, 200)}`;

function paramsOf(params: ParamsSchema): Pick<AreaEntry, 'takes' | 'more'> {
  if (params.type === 'simple') {
    const all = Object.entries(params.fields);
    return all.length ? { takes: `{ ${all.map(nameOf).join(', ')} }`, more: all.map(lineOf) } : {};
  }
  const { discriminator: by, cases } = params;
  const each = Object.entries(cases);
  // (what every case has, once)
  const first = Object.entries(each[0][1].fields);
  const shared = first.filter(([name]) => each.every(([, c]) => name in c.fields));
  const own = (c: (typeof each)[number][1]) => Object.entries(c.fields).filter(([n]) => !shared.some(([s]) => s === n));
  return {
    takes: `{ ${[by, ...shared.map(nameOf)].join(', ')}, … }`,
    more: [
      ...shared.map(lineOf),
      ...each.map(([name, c]) => `${by} '${name}'${own(c).length ? `: ${own(c).map(nameOf).join(', ')}` : ''}`),
    ],
  };
}

export const nodesInWords = (): Area[] => [
  {
    name: 'MolViewSpec nodes',
    about: "a document's; a builder's methods in camel case, createMVSBuilder().download({ url })",
    isBrief: true,
    entries: Object.entries(MVSTreeSchema.nodes).map(([name, { description, parent, params }]) => {
      const { takes, more = [] } = paramsOf(params as ParamsSchema);
      return {
        name,
        ...(takes ? { takes } : {}),
        about: short((description ?? '').replace(/\s+/g, ' '), 300),
        more: [...(parent?.length ? [`Under ${parent.join(', ')}`] : []), ...more],
      };
    }),
  },
];
