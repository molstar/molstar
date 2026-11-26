/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Tools (plugin › Tools › Tool mode): a tool claims the canvas's clicks while it is on. A part declares its tools
// (`StructFeature.tools`); `tool.set { tool?, args? }` turns one on (the one on before ends first; none named: the last
// one, with its last args), `tool.clear` ends it, Escape on the canvas runs `tool.clear` (`core.behavior.tool`). While
// one is on, a canvas click runs its `pick` with the click's target, made at its level
// (`config.interaction.granularity.<granularity>`: the pointer input reads it), every modifier included, never a double
// click; the pointer bindings yield the canvas to it, so a tool's clicks never change the selection (EC-345). Picks are
// commands (`tool.pick { target }`): a view, a host and a test pick the same way. A tool is view state: no step, no
// session. Not `safe`: a link never runs one (plugin › Security › Origins).

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';
import type { Cmd, StructCommandManager } from '../../commands/table.js';
import type { StructCommand, StructModels, StructRunOptions } from '../../commands/types.js';
import type { InteractionConfig } from '../../events/config.js';
import { optional, Unchanged } from '../../models/scene-edit.js';
import { codedError } from '../../reporting/errors.js';
import type { TargetInput } from '../../selection/types.js';

/** A command a tool runs, with its args. */
export interface ToolRun {
  readonly command: string;
  readonly args?: object;
}

/** A gesture whose level a tool's picks are made at (`config.interaction.granularity.*`). */
export type ToolLevel = keyof InteractionConfig['interaction']['granularity'] | 'select';

/** A tool a part declares (plugin › Tools › Tool mode): what `tool.set` names. */
export interface StructTool<A extends object = Record<string, unknown>> {
  /** What `tool.set` names: `measure`, an extension's own. */
  readonly id: string;
  readonly title: string;
  /** The line over the canvas while it is on (Escape ends it). */
  hint(args: A, models: StructModels): string;
  /** The level its picks are made at; the selection's when omitted. */
  readonly granularity?: ToolLevel;
  /** Run when it is turned on. */
  start?(args: A, models: StructModels): ToolRun | undefined;
  /** A canvas click on something: what it runs with the target (nothing: the click does nothing). */
  pick(target: TargetInput, args: A, models: StructModels): ToolRun | undefined;
  /** Run when it ends (`tool.clear`, Escape, another tool). */
  end?(args: A, models: StructModels): ToolRun | undefined;
}

/** The tool on: its id, title, level and args. */
export interface ActiveTool {
  readonly id: string;
  readonly title: string;
  /** The line over the canvas (the tool's `hint` when it was turned on). */
  readonly hint: string;
  readonly granularity?: ToolLevel;
  readonly args: Readonly<Record<string, unknown>>;
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** The tool that claims the canvas's clicks, or none (plugin › Tools › Tool mode). */
    readonly tool: ReadonlyState<ActiveTool | undefined>;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** Turns a tool on (the one on ends first): `measure` with `{ kind }`, an extension's own. */
    'tool.set': Cmd<{ tool?: 'measure' | (string & {}); args?: Readonly<Record<string, unknown>> }>;
    'tool.clear': Cmd<Record<never, never>>;
    /** The tool's pick: what a canvas click runs while it is on. */
    'tool.pick': Cmd<{ target: TargetInput }>;
  }
}

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** While a tool is on: a canvas click runs its pick, Escape on the canvas ends it. */
    'core.behavior.tool': Record<never, never>;
  }
}

/** The tools' state: the one on, and the composed tools by id. */
export class ToolModel {
  readonly state = new State<ActiveTool | undefined>(undefined);
  readonly #tools: ReadonlyMap<string, StructTool<any>>;
  /** Each tool's last args, and the last tool on: what `tool.set` with none named turns on (the M key). */
  readonly #last = new Map<string, Readonly<Record<string, unknown>>>();
  #lastTool: string | undefined;

  constructor(tools: readonly StructTool<any>[]) {
    this.#tools = new Map(tools.map((t) => [t.id, t]));
  }

  /** The tool and args `tool.set` takes when not given: the last on, else the first declared. */
  defaults(tool?: string): { tool: string | undefined; args: Readonly<Record<string, unknown>> } {
    const id = tool ?? this.#lastTool ?? this.#tools.keys().next().value;
    return { tool: id, args: (id && this.#last.get(id)) || {} };
  }

  remember(tool: string, args: Readonly<Record<string, unknown>>): void {
    this.#lastTool = tool;
    this.#last.set(tool, args);
  }

  get(id: string): StructTool<any> | undefined {
    return this.#tools.get(id);
  }

  get ids(): string[] {
    return [...this.#tools.keys()];
  }
}

/** `tool.set`, `tool.clear` and `tool.pick`: `view`, unrecorded, no step; each runs the tool's own command. */
export function toolCommands(model: ToolModel, commands: StructCommandManager): StructCommand[] {
  /** The tool's own command, run as this run is (its origin, its signal: a group's joins it); its failure the run's. */
  const runOf = async (r: ToolRun | undefined, signal: AbortSignal, options: StructRunOptions | undefined) => {
    if (!r) return undefined;
    const o = await commands.run(r.command, r.args ?? {}, {
      signal: options?.signal ?? signal,
      ...(options?.origin ? { origin: options.origin } : {}),
    });
    if (!o.ok) throw codedError(o.detail?.code ?? 'struct.tool.failed', o.message);
    return o;
  };

  const set: StructCommand<{ tool: string; args?: Record<string, unknown> }> = {
    id: 'tool.set',
    title: 'Use a tool',
    category: 'Tools',
    effect: 'view',
    record: false,
    // a tool's start may queue a commit (a measurement from a first pick)
    queues: true,
    params: () => ({ tool: optional(PD.Text('')), args: optional(PD.Value<Record<string, unknown>>({})) }),
    async run(given, ctx, signal, options) {
      const d = model.defaults(given.tool || undefined);
      const tool = d.tool ?? '';
      const args = given.args ?? d.args;
      const t = model.get(tool);
      if (!t) {
        throw codedError('struct.tool.unknown', `No tool "${tool}"`, undefined, undefined, { tool, tools: model.ids });
      }
      const was = model.state.value;
      // on already as asked: nothing to do (the M key again)
      if (was?.id === t.id && JSON.stringify(was.args) === JSON.stringify(args)) return Unchanged(`${t.title} is on`);
      model.remember(t.id, args);
      if (was) await runOf(model.get(was.id)?.end?.(was.args, ctx.models), signal, options);
      const hint = t.hint(args, ctx.models);
      model.state.set({
        id: t.id,
        title: t.title,
        hint,
        ...(t.granularity ? { granularity: t.granularity } : {}),
        args,
      });
      await runOf(t.start?.(args, ctx.models), signal, options);
      const ended = was && was.id !== t.id ? ` (${was.title} ended)` : '';
      return { changed: true, message: `${t.title}: ${hint}${ended}` };
    },
  };

  const clear: StructCommand<object> = {
    id: 'tool.clear',
    title: 'Stop the tool',
    category: 'Tools',
    effect: 'view',
    record: false,
    async run(_args, ctx, signal, options) {
      const was = model.state.value;
      if (!was) return Unchanged('No tool is on');
      model.state.set(undefined);
      await runOf(model.get(was.id)?.end?.(was.args, ctx.models), signal, options);
      return { changed: true, message: `${was.title} ended` };
    },
  };

  const pick: StructCommand<{ target: TargetInput }> = {
    id: 'tool.pick',
    title: 'Pick with the tool',
    category: 'Tools',
    effect: 'view',
    record: false,
    // a pick may finish what the tool makes (a measurement: its own step)
    queues: true,
    when: () => (model.state.value ? true : 'No tool is on'),
    params: () => ({ target: PD.Value<TargetInput>('') }),
    async run({ target }, ctx, signal, options) {
      const on = model.state.value;
      if (!on) return Unchanged('No tool is on');
      const o = await runOf(model.get(on.id)?.pick(target, on.args, ctx.models), signal, options);
      if (!o) return Unchanged(`${on.title}: nothing to pick here`);
      return { changed: true, message: o.message, ...(o.value !== undefined ? { data: o.value } : {}) };
    },
  };

  return [set, clear, pick];
}

/**
 * `core.behavior.tool`: while a tool is on, a canvas click on something runs its pick (the pointer bindings yield the
 * canvas, plugin › Events › Bindings) and Escape on the canvas runs `tool.clear`; otherwise both go on.
 */
export const ToolMode: StructBehavior<BehaviorParams<'core.behavior.tool'>> = {
  id: 'core.behavior.tool',
  label: 'Tools claim the canvas',
  description: 'While a tool is on, a click on the canvas is its pick and Escape ends it',
  params: {},
  triggers: [{ gesture: 'canvas.click' }, { key: 'canvas' }],
  explain: () => [
    { trigger: 'canvas.click', label: 'The tool’s pick, while one is on' },
    { trigger: 'escape', label: 'End the tool' },
  ],
  register(ctx) {
    const models = ctx.models;
    ctx.gesture('canvas.click', (g) => {
      if (!models.tool.value || g.target === undefined) return undefined;
      void ctx.run('tool.pick', { target: g.target as TargetInput });
      return 'tool.pick';
    });
    ctx.key('canvas', (k) => {
      if (k.key !== 'escape' || !models.tool.value) return undefined;
      void ctx.run('tool.clear');
      return 'tool.clear';
    });
    return { update() {}, unregister() {} };
  },
};
