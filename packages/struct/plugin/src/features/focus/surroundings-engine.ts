/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The focus's surroundings drawn (plugin › Focus › Surroundings), a chunk of its own: the engine's focus representation
// behavior (v5's), registered while `focus.behavior.surroundings` is on, its params the behavior's and the focus's
// options (radius, interactions); the engine's Interactions part with it once interactions are asked for.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PluginBehavior } from '@molstar/plugin/behavior/behavior';
import { Interactions } from '@molstar/plugin/behavior/dynamic/custom-props/computed/interactions';
import {
  StructureFocusRepresentation,
  StructureFocusRepresentationTags,
} from '@molstar/plugin/behavior/dynamic/selection/structure-focus-representation';
import type { PluginContext } from '@molstar/plugin/context';
import { addTransientTags } from '../../engine/transient-cells.js';
import type { FocusOptions } from './index.js';

/** The engine behavior's params the focus's options set: not the person's to set twice. */
const FromFocus = ['expandRadius', 'components'] as const;

/** v5's params of the focus representation, but those the focus's options give. */
export function surroundingsParams(engine: PluginContext): PD.Params {
  const all = StructureFocusRepresentation.definition.params!(undefined, engine) as PD.Params;
  const out: PD.Params = {};
  for (const [k, p] of Object.entries(all)) if (!(FromFocus as readonly string[]).includes(k)) out[k] = p;
  return out;
}

const Ref = 'struct-focus-surroundings';
const InteractionsRef = 'struct-focus-interactions';
/** Its engine behaviors' tag: transient in the behavior tree (a session's behaviors level never holds them). */
const DrawingTag = 'struct-focus-drawing';

/** The engine's side of the drawing: on with params, off (its cells gone). */
export class SurroundingsDrawing {
  readonly #untag: () => void;
  #interactions = false;

  constructor(private readonly engine: PluginContext) {
    const untag = [
      addTransientTags(engine.state.data, Object.values(StructureFocusRepresentationTags)),
      addTransientTags(engine.state.behaviors, [DrawingTag]),
    ];
    this.#untag = () => {
      for (const u of untag) u();
    };
  }

  get on() {
    return this.engine.state.behaviors.cells.has(Ref);
  }

  /** Draws with `params` and the focus's options; the same again changes nothing. */
  async set(params: object, options: Pick<FocusOptions, 'surroundings' | 'showInteractions'> | undefined) {
    const behaviors = this.engine.state.behaviors;
    if (options?.showInteractions && !this.#interactions) {
      // the interactions representation is the engine's Interactions part's: registered once asked for
      this.#interactions = true;
      if (!behaviors.cells.has(InteractionsRef)) {
        const b = behaviors.build();
        b.to(PluginBehavior.getCategoryId(Interactions)).apply(
          Interactions,
          { autoAttach: false, showTooltip: false },
          { ref: InteractionsRef, tags: DrawingTag },
        );
        await this.engine.runTask(behaviors.updateTree(b, { doNotUpdateCurrent: true, doNotLogTiming: true }));
      }
    }
    const props = {
      ...params,
      expandRadius: options?.surroundings ?? 5,
      components: ['target', 'surroundings', ...(options?.showInteractions ? ['interactions'] : [])],
    };
    const b = behaviors.build();
    if (behaviors.cells.has(Ref)) {
      const old = behaviors.cells.get(Ref)!.transform.params;
      if (JSON.stringify(old) === JSON.stringify(props)) return;
      b.to(Ref).update(props);
    } else {
      b.to(PluginBehavior.getCategoryId(StructureFocusRepresentation)).apply(StructureFocusRepresentation, props, {
        ref: Ref,
        tags: DrawingTag,
      });
    }
    await this.engine.runTask(behaviors.updateTree(b, { doNotUpdateCurrent: true, doNotLogTiming: true }));
    // a component the engine's update does not make (interactions turned on): drawn at the next focus, so now
    this.redraw();
  }

  /** The focused part drawn again (after a restore took the drawing away, a component added). */
  redraw() {
    const focus = this.engine.managers.structure.focus;
    if (this.on && focus.current) focus.behaviors.current.next(focus.current);
  }

  /** Off: the engine behavior gone, its cells removed. */
  async off() {
    const behaviors = this.engine.state.behaviors;
    if (behaviors.cells.has(Ref)) {
      await this.engine.runTask(behaviors.updateTree(behaviors.build().delete(Ref), { doNotLogTiming: true }));
    }
    const data = this.engine.state.data;
    // the selections: their representations go with them
    const roots = new Set<string>([
      StructureFocusRepresentationTags.TargetSel,
      StructureFocusRepresentationTags.SurrSel,
    ]);
    const b = data.build();
    for (const [ref, cell] of cellsOf(data)) if (cell.transform.tags?.some((t) => roots.has(t))) b.delete(ref);
    if (b.editInfo.count) await this.engine.runTask(data.updateTree(b, { doNotLogTiming: true }));
  }

  async dispose() {
    await this.off();
    const behaviors = this.engine.state.behaviors;
    if (behaviors.cells.has(InteractionsRef)) {
      await this.engine.runTask(
        behaviors.updateTree(behaviors.build().delete(InteractionsRef), { doNotLogTiming: true }),
      );
    }
    this.#untag();
  }
}

function cellsOf(state: PluginContext['state']['data']) {
  const out: [string, { transform: { tags?: string[] } }][] = [];
  state.cells.forEach((cell, ref) => {
    out.push([ref, cell]);
  });
  return out;
}
