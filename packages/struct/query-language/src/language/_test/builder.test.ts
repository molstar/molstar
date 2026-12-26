/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { MolScriptBuilder as B } from '../builder.js';

describe('the properties by name', () => {
  it('a name that is none is said, with what was meant', () => {
    const says = (f: () => unknown) => {
      try {
        f();
      } catch (e) {
        return (e as Error).message;
      }
    };
    expect(says(() => B.ammp('nope' as any))).toBe("MS.ammp has no property 'nope'.");
    expect(says(() => B.ammp('auth_seqid' as any))).toBe(
      "MS.ammp has no property 'auth_seqid'. Did you mean 'auth_seq_id'?",
    );
    expect(says(() => B.acp('auth_seq_id' as any))).toBe(
      "MS.acp has no property 'auth_seq_id'. It is MS.ammp('auth_seq_id').",
    );
    expect(says(() => B.ammpSet('constructor' as any))).toBe("MS.ammp has no property 'constructor'.");
    expect(says(() => B.acp('@header' as any))).toContain("no property '@header'");
    expect(says(() => B.atp(undefined as any))).toContain("no property 'undefined'");
  });

  it('every one of its table is there', () => {
    const { core, macromolecular, topology } = B.struct.atomProperty;
    const names = (t: object) => Object.keys(t).filter((k) => k !== '@header') as any[];
    for (const n of names(core)) expect(B.acp(n).head).toEqual({ name: (core as any)[n].id });
    for (const n of names(macromolecular)) expect(B.ammp(n).head).toEqual({ name: (macromolecular as any)[n].id });
    for (const n of names(topology)) expect(B.atp(n).head).toEqual({ name: (topology as any)[n].id });
  });
});
