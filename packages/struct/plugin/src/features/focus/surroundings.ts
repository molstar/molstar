/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The focus's surroundings (plugin › Focus › Surroundings): `focus.behavior.surroundings`, an optional behavior (the
// author: "it should be a configurable optional behavior again"), on in the default composition; its params are v5's
// focus representation's (from the engine: plugin › Behaviors › Composed). The behavior is the switch and its params;
// the drawing follows them and the focus (radius, interactions) as the feature's model keeping itself true, in a chunk
// of its own, its cells transient (plugin › Engine › Transient cells): never in Scene, history, a session or a step.

import { listen } from '@molstar/core/reactive';
import type { StructBehavior } from '../../behaviors/types.js';
import type { StructFeatureContext } from '../../spec.js';
import { codeMessage } from '../../reporting/codes.js';
import type { SurroundingsDrawing } from './surroundings-engine.js';

/** The drawing's chunk; a test swaps it (`surroundingsChunk`). */
let load = () => import('./surroundings-engine.js');
/** For tests: the chunk loader, the default back with `undefined`. */
export function surroundingsChunk(loader: (() => Promise<typeof import('./surroundings-engine.js')>) | undefined) {
  load = loader ?? (() => import('./surroundings-engine.js'));
}

export const SurroundingsBehaviorId = 'focus.behavior.surroundings';

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** On: the focus's target and surroundings drawn (v5's focus representation's params). */
    'focus.behavior.surroundings': Record<string, unknown>;
  }
}

/** `focus.behavior.surroundings`: on, the focused part and what is around it drawn as v5 drew them. */
export const FocusSurroundings: StructBehavior<Record<string, unknown>> = {
  id: SurroundingsBehaviorId,
  label: 'Draw the focus’s surroundings',
  description: 'The focused part and the residues around it as ball and stick, their interactions when asked',
  category: 'Focus',
  enabled: true,
  triggers: [],
  params: async ({ engine }) => (await import('./surroundings-engine.js')).surroundingsParams(engine) as never,
  // the switch and its params: the feature's drawing follows them (`followSurroundings`)
  register: () => ({ update: () => {}, unregister: () => {} }),
};

/**
 * The drawing following the behavior (on, its params) and the focus's options; each change one engine update queued
 * behind the last and counted by settle. Off: nothing drawn, the chunk loaded only once on. Its checkpoint level draws
 * again what a restore took away.
 */
export function followSurroundings(ctx: StructFeatureContext): () => Promise<void> {
  const { engine, models } = ctx;
  let drawing: SurroundingsDrawing | undefined;
  let queue: Promise<void> = Promise.resolve();
  let disposed = false;
  const wanted = () => {
    const info = models.behaviors.value.find((b) => b.id === SurroundingsBehaviorId);
    return info?.state === 'on' ? info.params : undefined;
  };
  let last: string | undefined;
  const sync = () => {
    // what is drawn depends on these only: the behaviors' list publishes on any behavior's run
    const params = wanted();
    const o = models.focus.current.value?.options;
    const key = params ? JSON.stringify([params, o?.surroundings, o?.showInteractions]) : 'off';
    if (key === last) return;
    last = key;
    // a failure is said and ends that draw only: the queue goes on (the next change draws again)
    queue = queue
      .then(async () => {
        if (disposed) return;
        const params = wanted();
        if (!params) {
          await drawing?.off();
          return;
        }
        const m = await load();
        // disposed while the chunk loaded: nothing made
        if (disposed) return;
        drawing ??= new m.SurroundingsDrawing(engine);
        await drawing.set(params, models.focus.current.value?.options);
      })
      .catch((e: unknown) => {
        last = undefined;
        const code = 'struct.focus.surroundings-failed';
        const message = e instanceof Error ? e.message : String(e);
        ctx.report({ code, severity: 'warning', message: codeMessage(code, { message }), source: 'focus' });
      });
    void engine.pendingWork.track('focus', 'focus surroundings', queue);
  };
  const offs = [
    listen(models.behaviors, sync),
    listen(models.focus.current, sync),
    ctx.checkpoint.add({
      id: 'focus-surroundings',
      revision: () => 0,
      checkpoint: () => undefined,
      restore: () => drawing?.redraw(),
    }),
  ];
  sync();
  // awaited by the plugin's disposal before the engine goes: the queue drained, the drawing undone
  return async () => {
    disposed = true;
    for (const off of offs) off();
    await queue;
    const d = drawing;
    drawing = undefined;
    try {
      await d?.dispose();
    } catch {
      // the engine is going with it
    }
  };
}
