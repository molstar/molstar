/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Debug helpers' Struct* plugin part, loaded (the package's `_spec`, Plugin part): v5's five canvas helpers (bounding
// spheres, clip objects, mesh normals, image and direct-volume edges) registered on the debug registry of each canvas
// attached, their eight options (all off) one model and one command. Imported only by the stub's `load`.

import { State, type ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructCommand, StructExtension } from '@molstar/struct-plugin';
import { DebugCommandIds as Ids, DebugHelpersId } from './ids.js';
import { DebugHelperNames, DebugOptionParams, type DebugOptions, makeHelpers } from './helpers.js';

export { DebugOptionParams, type DebugOptions };

/** `plugin.models.ext['debug-helpers'].debug`: what the helpers draw now. */
export interface DebugModel {
  readonly options: ReadonlyState<DebugOptions>;
}

/** The model of a plugin whose Debug helpers part is loaded; undefined before. */
export function debugModelOf(models: { readonly ext: Readonly<Record<string, object>> }): DebugModel | undefined {
  return (models.ext[DebugHelpersId] as { debug?: DebugModel } | undefined)?.debug;
}

/** Each plugin's options, by its models (the hook's and the model's alike). */
const Options = new WeakMap<object, State<DebugOptions>>();
const optionsOf = (models: object) => {
  let s = Options.get(models);
  if (!s) Options.set(models, (s = new State(PD.getDefaultValues(DebugOptionParams))));
  return s;
};

/** Debug helpers, loaded: what the stub (`DebugHelpers`) declares. */
export const DebugHelpersLoaded: StructExtension = {
  id: DebugHelpersId,
  title: 'Debug helpers',
  engineHook({ engine, models, registrar }) {
    const options = optionsOf(models);
    // the helpers of each canvas attached (a view's), their options following the model
    let registry: NonNullable<typeof engine.canvas3d>['debugRegistry'] | undefined;
    let canvas: typeof engine.canvas3d;
    const leave = () => {
      if (!registry) return;
      for (const name of DebugHelperNames) registry.unregister(name);
      registry = canvas = undefined;
    };
    const apply = (c: typeof engine.canvas3d) => {
      leave();
      if (!c?.debugRegistry) return;
      canvas = c;
      registry = c.debugRegistry;
      const props = options.value;
      for (const [name, helper] of makeHelpers(registry.ctx, registry.parent, props)) registry.register(name, helper);
      registry.setProps(props);
      c.requestDraw();
    };
    const attached = engine.behaviors.canvas3d.attached.subscribe(apply);
    const follow = options.subscribe((props) => {
      if (!registry || !canvas) return;
      registry.setProps(props);
      canvas.requestDraw();
    });
    registrar.add(() => {
      attached.unsubscribe();
      follow.unsubscribe();
      leave();
      Options.delete(models);
    });
  },
  models: (ctx) => {
    const options = optionsOf(ctx.models);
    return { debug: { options: options.asReadonly } satisfies DebugModel };
  },
  commands: (ctx) => {
    const set: StructCommand<Partial<DebugOptions>> = {
      id: Ids.set,
      title: 'Debug helpers',
      category: 'Debug',
      effect: 'view',
      // optional: absent keeps what is set (a command may set one option)
      params: () =>
        Object.fromEntries(
          Object.entries(DebugOptionParams).map(([k, v]) => [k, PD.Optional(v as PD.Base<unknown>)]),
        ) as unknown as DebugOptionParams,
      async run(args) {
        const options = optionsOf(ctx.models);
        const next = { ...options.value };
        for (const k of Object.keys(DebugOptionParams) as (keyof DebugOptions)[]) {
          const v = args[k];
          if (typeof v === 'boolean') next[k] = v;
        }
        const changed = (Object.keys(next) as (keyof DebugOptions)[]).some((k) => next[k] !== options.value[k]);
        if (changed) options.set(next);
        return { changed: false, message: changed ? 'Debug helpers set' : 'Debug helpers as they were' };
      },
    };
    return [set] as StructCommand[];
  },
};
