/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Tools (plugin › Tools › Tool mode): a tool claims the canvas's clicks while it is on. A part declares its tools
// (`StructFeature.tools`); `tool.set { tool?, args? }` turns one on (the one on before ends first; none named: the last
// one, with its last args), `tool.clear` ends it, Escape on the canvas runs `tool.escape` (what the tool is doing cancelled first, else `tool.clear`) (`tools.behavior.canvas`). While
// one is on, a canvas click runs its `pick` with the click's target, made at its level
// (`config.interaction.granularity.<granularity>`: the pointer input reads it), every modifier included, never a double
// click; the pointer bindings yield the canvas to it, so a tool's clicks never change the selection (EC-345). Picks are
// commands (`tool.pick { target }`): a view, a host and a test pick the same way. A tool is view state: no step, no
// session. Not `safe`: a link never runs one (plugin › Security › Origins).

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';
import type { Cmd, StructCommandManager } from '../../commands/table.js';
import type { StructCommand, StructModels } from '../../commands/types.js';
import type { InteractionConfig } from '../../events/config.js';
import { lazyCommands } from '../../commands/lazy.js';
import { optional } from '../../models/scene-edit.js';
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
  /** Its modes, chosen on the active tool's chip: the arg they set and each value's name (the measure tool's kinds). */
  readonly modes?: ToolModes;
  /** What it has so far ("1 of 2 picked"), told live on the active tool's chip; none: nothing to tell. */
  status?(args: A, models: StructModels): ReadonlyState<string | undefined>;
  /** The level its picks are made at; the selection's when omitted. */
  readonly granularity?: ToolLevel;
  /** Run when it is turned on. */
  start?(args: A, models: StructModels): ToolRun | undefined;
  /** A canvas click on something: what it runs with the target (nothing: the click does nothing). */
  pick(target: TargetInput, args: A, models: StructModels): ToolRun | undefined;
  /** What Escape cancels first while it is on (a drag in progress); none: Escape ends it (`tool.escape`). */
  escape?(args: A, models: StructModels): ToolRun | undefined;
  /**
   * Run when it ends (`tool.clear`, Escape, another tool), and before it starts over in another mode (`again`: it stays
   * on, so nothing that turns it off).
   */
  end?(args: A, models: StructModels, again?: boolean): ToolRun | undefined;
}

/** A tool's modes: the arg a mode is, and each value with its name. */
export interface ToolModes {
  readonly arg: string;
  readonly options: readonly (readonly [value: string, label: string])[];
}

/** The tool on: its id, title, level and args. */
export interface ActiveTool {
  readonly id: string;
  readonly title: string;
  /** The line over the canvas (the tool's `hint` when it was turned on). */
  readonly hint: string;
  readonly granularity?: ToolLevel;
  readonly args: Readonly<Record<string, unknown>>;
  /** Its modes (the tool's), the one on its `args[modes.arg]`. */
  readonly modes?: ToolModes;
  /** What it has so far, live (the tool's `status`). */
  readonly status?: ReadonlyState<string | undefined>;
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
    /** Escape: what the tool is doing cancelled (a drag), else the tool ended. */
    'tool.escape': Cmd<Record<never, never>>;
    /** The tool's pick: what a canvas click runs while it is on. */
    'tool.pick': Cmd<{ target: TargetInput }>;
  }
}

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** While a tool is on: a canvas click runs its pick, Escape on the canvas ends it. */
    'tools.behavior.canvas': Record<never, never>;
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

/**
 * `tool.set`, `tool.clear` and `tool.pick`: `view`, unrecorded, no step; stubs here, their runs a chunk of their own
 * (`tool-runs.ts`, plugin › Commands › Lazy): the minimal plugin carries the definitions only.
 */
export function toolCommands(model: ToolModel, commands: StructCommandManager): StructCommand[] {
  const base = { category: 'Tools', effect: 'view' as const, record: false };
  return lazyCommands(
    [
      {
        ...base,
        id: 'tool.set',
        title: 'Use a tool',
        // a tool's start may queue a commit (a measurement from a first pick)
        queues: true,
        params: () => ({ tool: optional(PD.Text('')), args: optional(PD.Value<Record<string, unknown>>({})) }),
      },
      { ...base, id: 'tool.clear', title: 'Stop the tool' },
      { ...base, id: 'tool.escape', title: 'Escape the tool', queues: true },
      {
        ...base,
        id: 'tool.pick',
        title: 'Pick with the tool',
        // a pick may finish what the tool makes (a measurement: its own step)
        queues: true,
        when: () => (model.state.value ? true : 'No tool is on'),
        params: () => ({ target: PD.Value<TargetInput>('') }),
      },
    ],
    () => import('./tool-runs.js'),
    (m) => m.toolRuns(model, commands),
  );
}

/**
 * `tools.behavior.canvas`: while a tool is on, a canvas click on something runs its pick (the pointer bindings yield the
 * canvas, plugin › Events › Bindings) and Escape on the canvas runs `tool.escape`; otherwise both go on.
 */
export const ToolMode: StructBehavior<BehaviorParams<'tools.behavior.canvas'>> = {
  id: 'tools.behavior.canvas',
  label: 'Tools claim the canvas',
  description: 'While a tool is on, a click on the canvas is its pick and Escape ends it',
  params: {},
  triggers: [{ gesture: 'canvas.click' }, { key: 'canvas' }],
  explain: () => [
    { trigger: 'canvas.click', label: 'The tool’s pick, while one is on' },
    { trigger: 'escape', label: 'Cancel the drag, else end the tool' },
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
      void ctx.run('tool.escape');
      return 'tool.escape';
    });
    return { update() {}, unregister() {} };
  },
};
