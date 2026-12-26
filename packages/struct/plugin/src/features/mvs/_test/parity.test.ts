/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { DefaultEffects } from '@molstar/graphics/canvas3d/effects/default';
import type { PluginContext } from '@molstar/engine/context';
import type { StructPluginInternals } from '../../../plugin.js';
import { type CanvasLook, lookOf } from '../../canvas/look.js';
import { referenceOn, type StoryId, StoryIds, standInFonts, structOn } from './stories.js';

// A MolViewSpec story draws in Struct* as in Mol* (plugin › Loading › MolViewSpec): each step of each example
// story, on Struct*'s default spec through `data.load-mvs` and on a reference engine (the default one), compared by
// what draws it: each representation's type, its params and its color and size themes with theirs (by ref: the
// runtime's refs are the document's), and the canvas's look (background, postprocessing, renderer), both the view's and
// the look model's. A step with a transition is compared at its first and its last frame. Every difference fails.
// Quick: TATA's first step (a theme named by `molstar_color_theme_name`,
// the canvas's white); medium: every step of every story.

type Drawn = Record<string, unknown>;

/** What draws the scene: each representation's transform params that make its picture. */
function drawn(engine: PluginContext): Drawn {
  const out: Drawn = {};
  for (const [ref, cell] of engine.state.data.cells) {
    const p = cell.transform.params as
      | { type?: { name?: string }; colorTheme?: unknown; sizeTheme?: unknown }
      | undefined;
    if (!p?.type?.name || !p.colorTheme) continue;
    out[ref] = { type: p.type, colorTheme: p.colorTheme, sizeTheme: p.sizeTheme };
  }
  return out;
}

/** The paths where `a` and `b` differ, with both values. */
function differences(a: unknown, b: unknown, path = '', out: string[] = []): string[] {
  if (JSON.stringify(a) === JSON.stringify(b)) return out;
  if (a && b && typeof a === 'object' && typeof b === 'object') {
    for (const k of new Set([...Object.keys(a), ...Object.keys(b)]))
      differences((a as Record<string, unknown>)[k], (b as Record<string, unknown>)[k], `${path}.${k}`, out);
    return out;
  }
  out.push(`${path}: Mol* ${JSON.stringify(a)?.slice(0, 120)}, Struct* ${JSON.stringify(b)?.slice(0, 120)}`);
  return out;
}

/**
 * How many elements the representations draw from (each one's parent structure): every structure a story reads is the
 * fixture, so a step whose selectors name another entry's chains or residues could select nothing and compare nothing.
 */
function selected(engine: PluginContext): number {
  let n = 0;
  for (const cell of engine.state.data.cells.values()) {
    const p = cell.transform.params as { type?: { name?: string }; colorTheme?: unknown } | undefined;
    if (!p?.type?.name || !p.colorTheme) continue;
    const parent = engine.state.data.cells.get(cell.transform.parent);
    n += (parent?.obj?.data as { elementCount?: number } | undefined)?.elementCount ?? 0;
  }
  return n;
}

/**
 * A look with its effects' order as drawn: an entry at the effect's own order is no order (Mol*'s reset writes the own
 * order of each effect its engine lists; Struct*'s look keeps the order a person or a session set, none by default), and
 * without whose its background is (`background.own`, the model's alone: nothing draws it).
 */
function canonical(look: CanvasLook): CanvasLook {
  const order: Record<string, number> = {};
  for (const [id, v] of Object.entries(look.effectOrder ?? {}))
    if (DefaultEffects.find((e) => e.id === id)?.order !== v) order[id] = v;
  const { own: _, ...background } = look.background;
  return { ...look, background, effectOrder: order };
}

/** Every difference of what is shown now: the representations, the view's look and the look model's. */
function compare(ref: PluginContext, q: StructPluginInternals): string[] {
  const out: string[] = [];
  // the step draws something on the fixture (MolQL's selectors name 1IEP's residues: on 1CBS they select its own)
  if (!selected(q.host.engine)) out.push('selects nothing on the fixture: Mol* -, Struct* -');
  const a = drawn(ref);
  const b = drawn(q.host.engine);
  for (const k of new Set([...Object.keys(a), ...Object.keys(b)])) differences(a[k], b[k], k, out);
  const look = canonical(lookOf(ref.canvas3d!.props));
  differences(look, canonical(lookOf(q.host.engine.canvas3d!.props)), 'view', out);
  differences(look, canonical(q.models.canvas.look().value), 'look model', out);
  return out;
}

/** Each step shown on both (Struct* by its step's key, as `snapshot.apply`), compared; at both ends of a transition. */
async function steps(id: StoryId, only?: number) {
  const ref = await referenceOn(id);
  const q = await structOn(id);
  const found: Record<string, string[]> = {};
  try {
    const entries = ref.managers.snapshot.state.entries;
    for (let i = 0; i < (only === undefined ? entries.size : only + 1); i++) {
      if (i > 0) {
        await ref.managers.snapshot.applyId(entries.get(i)!.snapshot.id);
        const r = await q.commands.run('snapshot.apply', { key: q.models.snapshots.steps.value[i].key });
        expect(r.ok).toBe(true);
        await q.settle();
      }
      if (only !== undefined && i < only) continue;
      const snapshot = entries.get(i)!.snapshot;
      const frames = snapshot.transition?.frames.length ?? 0;
      const tag = `${id}#${i}`;
      const at = frames ? [0, frames - 1] : [undefined];
      for (const frame of at) {
        if (frame !== undefined) {
          // a frame as scrubbing shows it: the engine's own frame, the playing transition stopped
          const own = q.host.engine.managers.snapshot.state.entries.get(i)!.snapshot;
          await ref.managers.animation.stop();
          await q.host.engine.managers.animation.stop();
          await ref.state.setAnimationSnapshot(snapshot, frame);
          await q.host.engine.state.setAnimationSnapshot(own, frame);
          await q.settle();
        }
        const d = compare(ref, q);
        if (d.length)
          found[tag] = [...(found[tag] ?? []), ...d.map((x) => (frame === undefined ? x : `@${frame} ${x}`))];
      }
    }
  } finally {
    ref.dispose();
    await q.dispose();
  }
  return found;
}

let restoreFonts: () => void;
beforeAll(() => {
  restoreFonts = standInFonts();
});
afterAll(() => restoreFonts());

describe('a MolViewSpec story draws in Struct* as in Mol*', () => {
  it("TATA's first step: its theme by name (sequence id), the canvas's white in the view and the look", async () => {
    expect(await steps('tata', 0)).toEqual({});
  });

  for (const id of StoryIds) {
    it(`${id}: every step, every transition's ends`, { tags: ['medium'] }, async () => {
      expect(await steps(id)).toEqual({});
    });
  }

  it('two steps the story gives one key are each shown by a key of their own', { tags: ['medium'] }, async () => {
    const ref = await referenceOn('audio-example');
    const q = await structOn('audio-example');
    try {
      const { entries } = ref.managers.snapshot.state;
      const twins = entries.toArray().flatMap((e, i) => (e.key === 'interlude' ? [i] : []));
      const keys = twins.map((i) => q.models.snapshots.steps.value[i].key);
      expect(keys).toEqual(['interlude', 'interlude-2']);
      for (const [n, i] of twins.entries()) {
        await ref.managers.snapshot.applyId(entries.get(i)!.snapshot.id);
        await q.commands.run('snapshot.apply', { key: keys[n] });
        await q.settle();
        expect(compare(ref, q), keys[n]).toEqual([]);
      }
    } finally {
      ref.dispose();
      await q.dispose();
    }
  });
});
