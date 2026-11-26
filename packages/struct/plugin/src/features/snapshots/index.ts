/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `snapshots` feature (plugin › Session › Snapshots): `plugin.models.snapshots` and the `snapshot.*` commands. The
// list's edits (add, retake, remove, restore, move, rename, key, description, duration, transition, clear) are saved,
// not undone; apply, next, previous, play, stop, seek and a transition are viewing. Each is a `view` run.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginState } from '@molstar/plugin/state';
import type { Cmd, NoArgs } from '../../commands/table.js';
import type { BehaviorParams, StructBehavior } from '../../behaviors/types.js';
import type { StructCommand } from '../../commands/types.js';
import { optional, Unchanged } from '../../models/scene-edit.js';
import { SessionLevels, type SessionLevel } from '../../session/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import type { LinkCommand } from './links.js';
import { SnapshotsModel } from './model.js';

export { type LinkCommand, type LinkContext, type LinkReading, parseLinkArgs, readLink, readOnLoad } from './links.js';
export { SnapshotsModel, type SnapshotStep } from './model.js';

declare module '../../commands/types.js' {
  interface StructModels {
    /** The story's steps (plugin › Session › Snapshots). */
    readonly snapshots: SnapshotsModel;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'snapshot.add': Cmd<{ title?: string; description?: string; include?: readonly SessionLevel[] }, { key: string }>;
    'snapshot.retake': Cmd<{ key: string }>;
    'snapshot.remove': Cmd<{ key: string }>;
    'snapshot.restore-removed': Cmd<NoArgs>;
    'snapshot.move': Cmd<{ key: string; to: number }>;
    'snapshot.rename': Cmd<{ key: string; title: string }>;
    /** The `#key` links in other descriptions renamed with it. */
    'snapshot.set-key': Cmd<{ key: string; to: string }>;
    'snapshot.set-description': Cmd<{ key: string; description: string }>;
    /** No `key`: the list's delay; `ms: null` returns a step to it. */
    'snapshot.set-duration': Cmd<{ key?: string; ms: number | null }>;
    'snapshot.set-transition': Cmd<{ key: string; transition: object | null }>;
    'snapshot.clear': Cmd<{ confirm?: boolean }>;
    /** Its on-load commands, read through the link table, for the host to run as `link`. */
    'snapshot.apply': Cmd<{ key: string }, { onLoad: readonly LinkCommand[] }>;
    'snapshot.next': Cmd<NoArgs, { onLoad: readonly LinkCommand[] }>;
    'snapshot.previous': Cmd<NoArgs, { onLoad: readonly LinkCommand[] }>;
    'snapshot.play': Cmd<{ restart?: boolean; delayMs?: number }>;
    'snapshot.stop': Cmd<NoArgs>;
    'snapshot.seek': Cmd<{ key?: string; time?: number }>;
    'snapshot.play-transition': Cmd<{ key?: string }>;
    /** A visual's link commands (an engine action's arguments), read through the link table and run as `link`. */
    'snapshot.follow-link': Cmd<{ commands: Readonly<Record<string, unknown>> }, { ran: readonly LinkCommand[] }>;
  }
}

declare module '../../behaviors/types.js' {
  interface StructBehaviorTable {
    /** A click on a visual that links (a MolViewSpec label): its step, or its link commands. */
    'snapshots.behavior.click-links': Record<string, never>;
  }
}

const key = () => PD.Text('');

export function snapshotCommands(ctx: StructFeatureContext, model: SnapshotsModel): StructCommand[] {
  const view = { category: 'Snapshots', effect: 'view' as const };
  const steps = () => model.steps.value;
  const some = () => (steps().length ? true : { message: 'No steps in the story', code: 'struct.snapshot.none' });

  const add: StructCommand<
    { title?: string; description?: string; include?: readonly SessionLevel[] },
    { key: string }
  > = {
    ...view,
    id: 'snapshot.add',
    title: 'Add step',
    params: () => ({
      title: optional(PD.Text('')),
      description: optional(PD.Text('')),
      include: optional(PD.Value<readonly SessionLevel[]>([...ctx.config.snapshot.include])),
    }),
    check: (args: { include?: readonly SessionLevel[] }) => {
      const bad = args.include?.find((l) => !SessionLevels.includes(l));
      return bad === undefined
        ? undefined
        : { message: `No level "${bad}"`, code: 'struct.session.unknown-level', field: 'include' };
    },
    async run(args) {
      const k = model.add(args);
      return { data: { key: k }, message: `Added "${k}"` };
    },
  };
  const byKey = <A extends { key: string }>(
    id: string,
    title: string,
    extra: () => object,
    run: (args: A) => Promise<{ changed?: boolean; message?: string }> | { changed?: boolean; message?: string },
  ): StructCommand<A> => ({
    ...view,
    id,
    title,
    when: some,
    params: () => ({ key: key(), ...extra() }),
    async run(args) {
      return run(args);
    },
  });
  const retake = byKey<{ key: string }>(
    'snapshot.retake',
    'Retake step',
    () => ({}),
    ({ key }) => {
      model.retake(key);
      return { message: `Retook "${key}"` };
    },
  );
  const remove = byKey<{ key: string }>(
    'snapshot.remove',
    'Remove step',
    () => ({}),
    ({ key }) => {
      model.remove(key);
      return { message: `Removed "${key}"` };
    },
  );
  const restore: StructCommand = {
    ...view,
    id: 'snapshot.restore-removed',
    title: 'Restore step',
    when: () =>
      model.lastRemoved.value ? true : { message: 'Nothing to restore', code: 'struct.snapshot.nothing-removed' },
    async run() {
      if (!model.restoreRemoved()) return Unchanged('Too late to restore it');
      return { message: 'Restored' };
    },
  };
  const move = byKey<{ key: string; to: number }>(
    'snapshot.move',
    'Move step',
    () => ({ to: PD.Numeric(0, { min: 0 }) }),
    (a) => (model.move(a.key, a.to) ? { message: `Moved "${a.key}"` } : Unchanged(`"${a.key}" is there already`)),
  );
  const rename = byKey<{ key: string; title: string }>(
    'snapshot.rename',
    'Rename step',
    () => ({ title: PD.Text('') }),
    (a) => {
      model.rename(a.key, a.title);
      return { message: `Renamed "${a.key}"` };
    },
  );
  const setKey = byKey<{ key: string; to: string }>(
    'snapshot.set-key',
    'Set step key',
    () => ({ to: PD.Text('') }),
    (a) => {
      if (a.key === a.to) return Unchanged(`The key is "${a.to}" already`);
      model.setKey(a.key, a.to);
      return { message: `"${a.key}" is "${a.to}"` };
    },
  );
  const setDescription = byKey<{ key: string; description: string }>(
    'snapshot.set-description',
    'Set step description',
    () => ({ description: PD.Text('') }),
    (a) => {
      model.setDescription(a.key, a.description);
      return { message: `Described "${a.key}"` };
    },
  );
  const setDuration: StructCommand<{ key?: string; ms: number | null }> = {
    ...view,
    id: 'snapshot.set-duration',
    title: 'Set step duration',
    params: () => ({ key: optional(key()), ms: PD.Value<number | null>(null) }),
    check: (args: { ms?: number | null }) =>
      args.ms === null || args.ms === undefined || (typeof args.ms === 'number' && args.ms >= 0)
        ? undefined
        : {
            message: 'A duration is a number of milliseconds, or null',
            code: 'struct.snapshot.invalid-duration',
            field: 'ms',
          },
    async run(args) {
      model.setDuration(args.key, args.ms ?? null);
      return { message: 'Duration set' };
    },
  };
  const setTransition = byKey<{ key: string; transition: object | null }>(
    'snapshot.set-transition',
    'Set step transition',
    () => ({ transition: PD.Value<object | null>(null) }),
    (a) => {
      model.setTransition(a.key, a.transition as PluginState.StateTransition | null);
      return { message: `Transition of "${a.key}" set` };
    },
  );
  const clear: StructCommand<{ confirm?: boolean }> = {
    ...view,
    id: 'snapshot.clear',
    title: 'Clear the story',
    params: () => ({ confirm: optional(PD.Boolean(false)) }),
    check: (args: { confirm?: boolean }) =>
      args.confirm || !steps().length
        ? undefined
        : {
            message: 'Clearing the story removes every step: run it with confirm',
            code: 'struct.snapshot.confirm-required',
            field: 'confirm',
          },
    async run() {
      if (!steps().length) return Unchanged('No steps');
      model.clear();
      return { message: 'Cleared the story' };
    },
  };
  const apply: StructCommand<{ key: string }, { onLoad: readonly LinkCommand[] }> = {
    ...view,
    id: 'snapshot.apply',
    title: 'Show step',
    safe: true,
    replacesData: true,
    when: some,
    params: () => ({ key: key() }),
    async run(args) {
      return { data: { onLoad: await model.apply(args.key) }, message: `Showing "${args.key}"` };
    },
  };
  // not `safe`: a link never runs another link's commands; what it runs is checked as the link's
  const followLink: StructCommand<{ commands: Readonly<Record<string, unknown>> }, { ran: readonly LinkCommand[] }> = {
    ...view,
    id: 'snapshot.follow-link',
    title: 'Follow a link',
    params: () => ({ commands: PD.Value<Readonly<Record<string, unknown>>>({}) }),
    async run(args) {
      const ran = await model.runLinks(args.commands, 'struct.snapshot.link-failed', 'a visual');
      const changed = ran.length > 0;
      return { changed, data: { ran }, message: changed ? 'Followed the link' : 'The link runs nothing' };
    },
  };
  const step = (
    id: 'snapshot.next' | 'snapshot.previous',
    dir: 1 | -1,
  ): StructCommand<NoArgs, { onLoad: readonly LinkCommand[] }> => ({
    ...view,
    id,
    title: dir === 1 ? 'Next step' : 'Previous step',
    safe: true,
    replacesData: true,
    when: some,
    async run() {
      const k = model.neighbor(dir)!;
      return { data: { onLoad: await model.apply(k) }, message: `Showing "${k}"` };
    },
  });
  const play: StructCommand<{ restart?: boolean; delayMs?: number }> = {
    ...view,
    id: 'snapshot.play',
    title: 'Play the story',
    safe: true,
    when: some,
    params: () => ({
      restart: optional(PD.Boolean(false)),
      delayMs: optional(PD.Numeric(ctx.config.snapshot.playDelayMs, { min: 0 })),
    }),
    async run(args) {
      return (await model.play(args)) ? { message: 'Playing' } : Unchanged('Playing already');
    },
  };
  const stop: StructCommand = {
    ...view,
    id: 'snapshot.stop',
    title: 'Stop',
    safe: true,
    async run() {
      return model.stop() ? { message: 'Stopped' } : Unchanged('Nothing plays');
    },
  };
  const seek: StructCommand<{ key?: string; time?: number }> = {
    ...view,
    id: 'snapshot.seek',
    title: 'Seek',
    safe: true,
    replacesData: true,
    when: some,
    params: () => ({ key: optional(key()), time: optional(PD.Numeric(0, { min: 0 })) }),
    async run(args) {
      if (args.key !== undefined) await model.apply(args.key);
      if (args.time !== undefined) model.seek(args.time);
      return { message: 'Seeked' };
    },
  };
  const playTransition: StructCommand<{ key?: string }> = {
    ...view,
    id: 'snapshot.play-transition',
    title: 'Play the transition',
    safe: true,
    when: some,
    params: () => ({ key: optional(key()) }),
    async run(args) {
      return (await model.playTransition(args.key))
        ? { message: 'Playing the transition' }
        : Unchanged('No transition');
    },
  };
  return [
    add,
    retake,
    remove,
    restore,
    move,
    rename,
    setKey,
    setDescription,
    setDuration,
    setTransition,
    clear,
    apply,
    followLink,
    step('snapshot.next', 1),
    step('snapshot.previous', -1),
    play,
    stop,
    seek,
    playTransition,
  ];
}

const Models = new WeakMap<object, SnapshotsModel>();

/**
 * `snapshots.behavior.click-links` (on; plugin › Events › Bindings): a plain click on a visual that links (the pointer
 * input's `click-link`: a representation whose props carry `snapshotKey` or `markdownCommands`, a MolViewSpec label)
 * shows its step (`snapshot.apply`), else follows its link commands (`snapshot.follow-link`, each run as `link`); not
 * in the Select mode, nor with a modifier. The gesture is its own: the bindings' `click` (focus) never also takes it.
 */
export const ClickLinks: StructBehavior<BehaviorParams<'snapshots.behavior.click-links'>> = {
  id: 'snapshots.behavior.click-links',
  label: 'Click a link in the scene',
  description: "A click on a label that links shows its step or runs its link's commands",
  params: {},
  triggers: [{ gesture: 'canvas.click-link' }],
  explain: () => [{ trigger: 'canvas.click-link', label: 'Show its step' }],
  register(ctx) {
    ctx.gesture('canvas.click-link', (g) => {
      const m = g.modifiers;
      // any button, as the bindings take a click (the engine's primary is 1, a surface's 0)
      if (m.shift || m.alt || m.control || m.meta || !g.link) return undefined;
      const selection = (ctx.models as { selection?: { mode: { value: string } } }).selection;
      if ((selection?.mode.value ?? 'interact') !== 'interact') return undefined;
      if (g.link.snapshotKey) {
        void ctx.run('snapshot.apply', { key: g.link.snapshotKey });
        return 'snapshot.apply';
      }
      if (!g.link.commands) return undefined;
      void ctx.run('snapshot.follow-link', { commands: g.link.commands });
      return 'snapshot.follow-link';
    });
    return { update: () => {}, unregister: () => {} };
  },
};

/**
 * The list follows the engine's (its owner for now): read again after each engine update, where the MolViewSpec
 * runtime writes it with its cells. The reaction, named: a data change (trigger) reads the list again (effect).
 */
export function followEngineList(ctx: StructFeatureContext, model: SnapshotsModel): () => void {
  const sub = ctx.engineData.subscribe(() => model.sync());
  return () => sub.unsubscribe();
}

export const Snapshots: StructFeature = {
  id: 'snapshots',
  title: 'Snapshots',
  models(ctx) {
    const model = new SnapshotsModel(ctx.engine, ctx.config, ctx.clock, {
      links: () => ({ commands: ctx.commands, linkCommands: ctx.config.security.linkCommands }),
      runLink: async (c) => {
        const r = await ctx.commands.run(c.id, c.args, { origin: 'link' });
        return r.ok ? { ok: true } : { ok: false, message: r.message };
      },
      report: (issue) => ctx.report(issue),
    });
    Models.set(ctx.config, model);
    return { snapshots: model };
  },
  commands(ctx) {
    return snapshotCommands(ctx, Models.get(ctx.config)!);
  },
  behaviors: [ClickLinks],
  init(ctx) {
    const model = Models.get(ctx.config)!;
    const off = followEngineList(ctx, model);
    const offSettle = ctx.settle.add(model.settleSource);
    return () => {
      off();
      offSettle();
      model.dispose();
      Models.delete(ctx.config);
    };
  },
};
