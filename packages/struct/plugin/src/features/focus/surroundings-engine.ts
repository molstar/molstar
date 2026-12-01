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
import { InteractionsRepresentationProvider } from '@molstar/graphics/props/computed/representations/interactions';
import { InteractionTypeColorThemeProvider } from '@molstar/graphics/props/computed/themes/interaction-type';
import {
  StructureFocusRepresentation,
  StructureFocusRepresentationTags,
} from '@molstar/plugin/behavior/dynamic/selection/structure-focus-representation';
import type { PluginContext } from '@molstar/plugin/context';
import { setTransientCells } from '../../engine/transient-cells.js';
import { transientFilter } from '../../engine/transient-filter.js';
import type { FocusOptions } from './index.js';

/** The engine behavior's params the focus's options set: not the person's to set twice. */
const FromFocus = ['expandRadius', 'components'] as const;

/** The engines whose registries hold the interactions representation and its theme for the surroundings. */
const registered = new WeakSet<PluginContext>();

/**
 * v5's params of the focus representation, but those the focus's options give. Their `nciParams` default is the
 * interactions representation, an option only once registered: registered first (once per engine, counted by the
 * registries, so the Interactions part's own add and remove leave it), so the defaults pass their own check whatever
 * the composition registered (plugin › Focus › Surroundings).
 */
export function surroundingsParams(engine: PluginContext): PD.Params {
  if (!registered.has(engine)) {
    registered.add(engine);
    engine.representation.structure.registry.add(InteractionsRepresentationProvider);
    engine.representation.structure.themes.colorThemeRegistry.add(InteractionTypeColorThemeProvider);
  }
  const all = StructureFocusRepresentation.definition.params!(undefined, engine) as PD.Params;
  const out: PD.Params = {};
  for (const [k, p] of Object.entries(all)) if (!(FromFocus as readonly string[]).includes(k)) out[k] = p;
  return out;
}

const Ref = 'struct-focus-surroundings';
const InteractionsRef = 'struct-focus-interactions';
/** Its engine behaviors' tag: transient in the behavior tree (a session's behaviors level never holds them). */
const DrawingTag = 'struct-focus-drawing';
/** The selections the engine's focus representation makes: their representations go with them. */
const SelectionTags = new Set<string>([
  StructureFocusRepresentationTags.TargetSel,
  StructureFocusRepresentationTags.SurrSel,
]);

/**
 * The engine's side of the drawing: on with params, off (its cells gone). Owned, not by tag: an engine focus
 * representation someone else composed (an extension's, a host's spec) is theirs: the drawing refuses to stand beside it
 * and touches none of its cells; an Interactions behavior already there is reused.
 */
export class SurroundingsDrawing {
  /** Ours applied: what the transient filter and `off` act for. */
  #owned = false;

  constructor(private readonly engine: PluginContext) {}

  get on() {
    return this.#owned && this.engine.state.behaviors.cells.has(Ref);
  }

  /** Someone else's focus representation: the drawing stands aside. */
  get taken() {
    return !this.#owned && this.engine.state.hasBehavior(StructureFocusRepresentation);
  }

  /** Draws with `params` and the focus's options; the same again changes nothing. False: someone else's draws. */
  async set(params: object, options: Pick<FocusOptions, 'surroundings' | 'showInteractions'> | undefined) {
    if (this.taken) return false;
    // registered while a focus exists (plugin › Focus › Surroundings): nothing focused, its behaviors gone (`off`): v5
    // shows no interaction line without a focus, and the focus representation draws nothing without one; the next
    // focus registers them again.
    if (!options) {
      await this.off();
      return true;
    }
    const behaviors = this.engine.state.behaviors;
    const interactions = options?.showInteractions ?? true;
    if (interactions && !this.engine.state.hasBehavior(Interactions) && !behaviors.cells.has(InteractionsRef)) {
      // the interactions representation is the engine's Interactions part's (v5's defaults): registered once asked for
      const b = behaviors.build();
      b.to(PluginBehavior.getCategoryId(Interactions)).apply(
        Interactions,
        Interactions.createDefaultParams(undefined as never, this.engine),
        {
          ref: InteractionsRef,
          tags: DrawingTag,
        },
      );
      await this.engine.runTask(behaviors.updateTree(b, { doNotUpdateCurrent: true, doNotLogTiming: true }));
    }
    const props = {
      ...params,
      expandRadius: options?.surroundings ?? 5,
      components: ['target', 'surroundings', ...(interactions ? ['interactions'] : [])],
    };
    const b = behaviors.build();
    // a redraw only for components that changed: the engine's update does the rest (a radius) and the focus is not
    // emitted again
    let componentsChanged = false;
    if (this.on) {
      const old = behaviors.cells.get(Ref)!.transform.params;
      componentsChanged =
        JSON.stringify((old as { components?: unknown }).components) !== JSON.stringify(props.components);
      if (JSON.stringify(old) === JSON.stringify(props)) return true;
      b.to(Ref).update(props);
    } else {
      this.#own(true);
      b.to(PluginBehavior.getCategoryId(StructureFocusRepresentation)).apply(StructureFocusRepresentation, props, {
        ref: Ref,
        tags: DrawingTag,
      });
    }
    await this.engine.runTask(behaviors.updateTree(b, { doNotUpdateCurrent: true, doNotLogTiming: true }));
    // a component the engine's update does not make (interactions turned on): drawn at the next focus, so now. A
    // behavior just made draws the focus it is given when it subscribes: the same entry again would reach every other
    // listener twice (the density stream's box takes an entry twice as a click to clear it)
    if (componentsChanged) this.redraw();
    return true;
  }

  /** Its cells transient while it owns them (plugin › Engine › Transient cells). */
  #own(on: boolean) {
    this.#owned = on;
    const { data, behaviors } = this.engine.state;
    const redraw = () => this.redraw();
    setTransientCells(data, on ? transientFilter(Object.values(StructureFocusRepresentationTags), redraw) : undefined);
    setTransientCells(behaviors, on ? transientFilter([DrawingTag]) : undefined);
  }

  /** The focused part drawn again (after a restore took the drawing away, a component added). */
  redraw() {
    const focus = this.engine.managers.structure.focus;
    if (this.on && focus.current) focus.behaviors.current.next(focus.current);
  }

  /**
   * Off: its engine behaviors gone (the focus representation and the Interactions part it registered, before the
   * transient filter goes: a step never holds them), their cells removed; nothing when it owns none.
   */
  async off() {
    if (!this.#owned) return;
    const behaviors = this.engine.state.behaviors;
    const gone = behaviors.build();
    for (const ref of [Ref, InteractionsRef]) if (behaviors.cells.has(ref)) gone.delete(ref);
    if (gone.editInfo.count) await this.engine.runTask(behaviors.updateTree(gone, { doNotLogTiming: true }));
    const data = this.engine.state.data;
    const b = data.build();
    data.cells.forEach((cell, ref) => {
      if (cell.transform.tags?.some((t) => SelectionTags.has(t))) b.delete(ref);
    });
    if (b.editInfo.count) await this.engine.runTask(data.updateTree(b, { doNotLogTiming: true }));
    this.#own(false);
  }

  async dispose() {
    await this.off();
    const behaviors = this.engine.state.behaviors;
    if (behaviors.cells.has(InteractionsRef)) {
      await this.engine.runTask(
        behaviors.updateTree(behaviors.build().delete(InteractionsRef), { doNotLogTiming: true }),
      );
    }
  }
}
