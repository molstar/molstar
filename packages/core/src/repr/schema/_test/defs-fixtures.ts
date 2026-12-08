/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A small language with definitions, for the definitions' tests: a container of defs, groups and leaves (kinds a body
// root may be), typed slots a hole can sit in, and a slot of groups (a kind-typed slot a use may fill).

import { type Value, address, type Node } from '../../tree/index.js';
import { defineLanguage } from '../index.js';

const any = { type: 'any', doc: 'Anything.' } as const;

export const Lab = defineLanguage({
  id: 'lab',
  version: '0.0.0',
  root: 'doc',
  doc: 'A language with definitions.',
  kinds: {
    doc: { doc: 'The root.', parents: [], params: { any } },
    defs: { doc: 'Where definitions live.', parents: ['doc'], ids: 'required' },
    def: {
      doc: 'A definition.',
      parents: ['defs', 'group'],
      ids: 'required',
      params: { params: { type: 'map', of: any, doc: 'Its parameters.' } },
    },
    use: {
      doc: 'A use.',
      parents: [],
      params: {
        def: { type: 'ref', required: true, doc: 'The definition.' },
        with: { type: 'map', of: any, doc: 'The arguments.' },
        set: { type: 'node', language: 'lab.override', doc: 'The overrides.' },
      },
    },
    group: {
      doc: 'A group.',
      parents: ['doc', 'group'],
      ids: 'required',
      params: {
        color: { type: 'string', doc: 'A color.' },
        size: { type: 'number', min: 0, doc: 'A size.' },
        count: { type: 'integer', doc: 'A count.' },
        tags: { type: 'list', of: { type: 'string', doc: 'A tag.' }, doc: 'Tags.' },
        target: { type: 'ref', doc: 'A ref.' },
        look: { type: 'node', language: 'lab', kinds: ['group'], doc: 'A slot of groups.' },
        any,
      },
    },
    leaf: {
      doc: 'A leaf.',
      parents: ['group'],
      ids: 'required',
      params: {
        radius: { type: 'number', min: 0, required: true, doc: 'A radius.' },
        label: { type: 'string', doc: 'A label.' },
      },
    },
    arg: {
      doc: 'A hole: a parameter by name.',
      parents: [],
      data: { args: [{ name: 'name', type: 'string', required: true, doc: 'The parameter.' }] },
    },
  },
  definitions: {
    def: 'def',
    use: 'use',
    param: 'arg',
    exposed: 'exposed',
    keys: { parameters: 'params', exposes: 'exposes', def: 'def', with: 'with', set: 'set' },
  },
});

/** A node. */
export const n = (kind: string, id?: string, params?: Record<string, Value>, ...children: Node[]): Node => ({
  kind,
  ...(id !== undefined ? { id } : {}),
  ...(params ? { params } : {}),
  ...(children.length ? { children } : {}),
});

/** A hole. */
export const hole = (name: string): Node => ({ kind: 'arg', args: [name] });

/** A use of `/defs/<def>`. */
export const use = (id: string | undefined, def: string, extra: Record<string, Value> = {}): Node =>
  n('use', id, { def: address(def.startsWith('/') || def.startsWith('.') ? def : `/defs/${def}`), ...extra });

/** An override: a patch of ops as nodes, `at` and `parent` relative to the instance. */
export const set = (...ops: Node[]): Node => ({ kind: 'patch', children: ops });

/** A document of defs and the rest. */
export const doc = (defs: readonly Node[], ...rest: Node[]): Node =>
  n('doc', undefined, undefined, n('defs', 'defs', undefined, ...defs), ...rest);
