/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the state tree page's tests share (viewer › State tree): cells that fail on demand, and a fake tree of any size
// (a failed cell stays only from outside a command, and a long tree is the page's, not the engine's, to show).

import { Transactions } from '@molstar/ui/commands/transactions';
import { State as Reactive } from '@molstar/core/reactive';
import { StateObject, StateTransformer } from '@molstar/core/state';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { StateNode } from '@molstar/struct-plugin/default';

// A cell that fails on demand: `Fragile` under a `Holder`, failing while its input's `n` is past `fragile.max`.
interface Info {
  name: string;
  typeClass: 'Data';
}
const Create = StateObject.factory<Info>();
class Leaf extends Create<{ n: number }>({ name: 'Leaf', typeClass: 'Data' }) {}
export const fragile = { max: Number.POSITIVE_INFINITY };
export const Holder = StateTransformer.create<Leaf, Leaf, { n: number }>('struct-viewer-test', {
  name: 'holder',
  // from its tree parent, whatever it is (the plugin's root object, whose class is not the viewer's to import)
  from: [],
  to: [Leaf],
  display: { name: 'Holder' },
  params: () => ({ n: PD.Numeric(1, { min: 0, max: 10, step: 1 }) }),
  apply: ({ params }) => new Leaf({ n: params.n }, { label: `Holder ${params.n}` }),
});
export const Fragile = StateTransformer.create<Leaf, Leaf, { k: number }>('struct-viewer-test', {
  name: 'fragile',
  from: [Leaf],
  to: [Leaf],
  display: { name: 'Fragile' },
  params: () => ({ k: PD.Numeric(1, { min: 0, max: 10, step: 1 }) }),
  apply({ a, params }) {
    if (a.data.n > fragile.max || params.k > fragile.max) throw new Error('too big');
    return new Leaf({ n: a.data.n + params.k }, { label: 'Fragile' });
  },
});

/** A cell that fails while `broken.fail`: made outside a command, it stays failed. */
export const broken = { fail: true };
export const Broken = StateTransformer.create<Leaf, Leaf, { n: number }>('struct-viewer-test', {
  name: 'broken',
  from: [],
  to: [Leaf],
  display: { name: 'Broken' },
  params: () => ({ n: PD.Numeric(1, { min: 0, max: 10, step: 1 }) }),
  apply({ params }) {
    if (broken.fail) throw new Error('broken on purpose');
    return new Leaf({ n: params.n }, { label: 'Mended' });
  },
});

type Engine = {
  build(): {
    toRoot(): { apply(t: unknown, p: object): { ref: string } };
    delete(ref: string): unknown;
    commit(): Promise<void>;
  };
};

/** `n` cells at the root, made by the engine in one build; returned with what removes them. */
export async function manyCells(plugin: StructPlugin, n: number) {
  const { engine } = (plugin as unknown as { host: { engine: Engine } }).host;
  const add = engine.build();
  const refs = Array.from({ length: n }, (_, i) => add.toRoot().apply(Holder, { n: i }).ref);
  await add.commit();
  await plugin.settle();
  return {
    refs,
    async remove() {
      const b = engine.build();
      for (const ref of refs) b.delete(ref);
      await b.commit();
      await plugin.settle();
    },
  };
}

/**
 * A failed cell, as a run that completed leaves one: built by the engine outside a command (a command's failed apply
 * is put back), as the plugin's own tests make one.
 */
export async function failedCell(plugin: StructPlugin): Promise<string> {
  broken.fail = true;
  const b = (plugin as unknown as { host: { engine: Engine } }).host.engine.build();
  const made = b.toRoot().apply(Broken, { n: 1 });
  await b.commit().catch(() => {});
  await plugin.settle();
  return made.ref;
}

/** A fake state tree of `n` cells under one root, ten a level down (the long tree). */
export function longTree(n: number) {
  const out: StateNode[] = [];
  for (let i = 0; i < n; i++) {
    const parent = i === 0 ? undefined : `c${Math.floor((i - 1) / 10)}`;
    out.push({
      ref: `c${i}`,
      parent,
      depth: 0,
      kind: 'cell',
      label: `Cell ${i}`,
      transformer: 'test.cell',
      tags: [],
      hidden: false,
      failed: i === n - 1,
      decorator: false,
      status: i === n - 1 ? 'error' : 'ok',
      collapsed: false,
      ghost: false,
      children: [],
      typeClass: 'Data',
    });
  }
  const kids = new Map<string, string[]>();
  for (const c of out) if (c.parent) kids.set(c.parent, [...(kids.get(c.parent) ?? []), c.ref]);
  const byRef = new Map(out.map((c) => [c.ref, c]));
  for (const c of out) {
    (c as { children: string[] }).children = kids.get(c.ref) ?? [];
    let d = 0;
    for (let p = c.parent; p; p = byRef.get(p)!.parent) d++;
    (c as { depth: number }).depth = d;
  }
  return { out, byRef };
}

/** A host over a fake tree: what the page reads, and its commands recorded. */
export function fakeHost(n: number) {
  const { out, byRef } = longTree(n);
  const revision = new Reactive({ revision: 1, changed: [], removed: [] });
  const runs: { id: string; args: object }[] = [];
  const plugin = {
    models: {
      stateTree: {
        revision,
        get nodes() {
          return out;
        },
        get: (r: string) => byRef.get(r),
        has: (r: string) => byRef.has(r),
      },
    },
    commands: {
      offers: () => true,
      transactions: new Transactions({ endGesture: () => {} }),
      run: async (id: string) => ({
        ok: true,
        value:
          id === 'state.read-params'
            ? { definition: {}, values: {} }
            : { actions: [{ id: 'a', name: 'An action' }], transformers: [{ id: 't', name: 'A transformer' }] },
        result: {},
      }),
    },
  } as unknown as StructPlugin;
  return {
    plugin,
    runs,
    run: async (id: string, args: object = {}) => {
      runs.push({ id, args });
      return { ok: true, result: {} } as StructResult;
    },
  };
}
