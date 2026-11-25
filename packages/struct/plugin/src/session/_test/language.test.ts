/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { checkLanguage } from '@molstar/core/repr/schema';
import type { Node } from '@molstar/core/repr/tree';
import { describe, expect, it } from 'vitest';
import { buildSessionLanguage, checkSession, kindOfTransformer, transformerOfKind } from '../language.js';
import { builtInTransformers } from '../transformers.js';

// The session language (plugin › Session): assembled at run time from the composition's transformers.
const lang = buildSessionLanguage(builtInTransformers(), [{ kind: 'anvil:membrane' }]);
const session = (...data: Node[]): Node => ({
  kind: 'session',
  params: { version: '1.0.0' },
  children: [{ kind: 'data', children: data }],
});

describe('the session language', () => {
  it('is one language built in code: a kind per listed transformer, the levels, the features kinds', () => {
    expect(checkLanguage(lang.language)).toEqual([]);
    expect(builtInTransformers().length).toBeGreaterThan(40);
    for (const t of builtInTransformers()) {
      const kind = kindOfTransformer(t.id)!;
      expect(lang.transformers.get(kind)).toBe(t);
      expect(transformerOfKind(kind)).toBe(t.id);
    }
    expect(Object.keys(lang.language.kinds)).toContain('anvil:membrane');
    expect(kindOfTransformer('ms-plugin.structure-component')).toBe('structure-component');
    expect(kindOfTransformer('anvil.membrane-orientation')).toBe('anvil:membrane-orientation');
    // no transformer is written as one of the levels
    expect(kindOfTransformer('ms-plugin.data')).toBeUndefined();
  });

  it("validates a session's cells: kinds, parents, ids and params by the transformer's definition", () => {
    expect(checkSession(lang, session({ kind: 'create-group', id: 'g', params: { label: 'A' } }))).toEqual([]);
    const codes = (n: Node) => checkSession(lang, session(n)).map((i) => i.code);
    expect(codes({ kind: 'create-group', id: 'g', params: { nope: 1 } })).toContain('repr.schema.param.unknown');
    expect(codes({ kind: 'create-group' })).toContain('repr.schema.id.missing');
    expect(codes({ kind: 'teleport', id: 't' })).toContain('repr.schema.kind.unknown');
    // a kind of an extension this composition lacks: a warning, its subtree kept
    expect(checkSession(lang, session({ kind: 'zz:thing', id: 'z' }))[0]).toMatchObject({
      code: 'repr.schema.kind.extension',
      severity: 'warning',
    });
  });

  it('checks what repr cannot: ids unique across the data level, and the cell namespace typed', () => {
    const dup = session({ kind: 'create-group', id: 'g', children: [{ kind: 'create-group', id: 'g' }] });
    expect(checkSession(lang, dup).map((i) => i.code)).toEqual(['repr.schema.id.duplicate']);
    const state = session({ kind: 'create-group', id: 'g', params: { 'cell:hidden': 'yes', 'cell:tags': [1] } });
    expect(checkSession(lang, state).map((i) => i.message)).toEqual([
      'cell:hidden is not true or false',
      'cell:tags is not a list of words',
    ]);
  });
});
