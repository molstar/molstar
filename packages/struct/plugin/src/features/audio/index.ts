/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `audio` feature (plugin › Models › Audio): `plugin.models.audio` and `audio.play`, `toggle`, `pause`, `stop`,
// `seek`, `close`, `open` (transient, `safe`: the descriptions' audio links run them). One player per plugin, on the host's media port
// (plugin › Ports); with none (headless) every `audio.*` is blocked as `struct.audio.unsupported` (EC-366). The player
// is a lazy chunk, loaded at the first run. Its behavior: `audio.behavior.stop-on-step` (off).

import { derive } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Cmd, NoArgs } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import { optional } from '../../models/scene-edit.js';
import { codeMessage } from '../../reporting/codes.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { AudioModel } from './model.js';
import type { AudioPlayer } from './player.js';
import { StopOnStep } from './stop-on-step.js';

export { AudioModel, type AudioModelPatch, type AudioPlayState } from './model.js';

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'audio.play': Cmd<{ src: string }>;
    /** Read and ready at its start, paused: a story's first step's (nobody has pressed anything yet). */
    'audio.open': Cmd<{ src: string }>;
    'audio.toggle': Cmd<{ src?: string }>;
    'audio.pause': Cmd<NoArgs>;
    'audio.stop': Cmd<NoArgs>;
    'audio.seek': Cmd<{ time: number }>;
    'audio.close': Cmd<NoArgs>;
  }
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** The one audio player of descriptions: source, state, position, length (plugin › Models › Audio). */
    readonly audio: AudioModel;
  }
}

interface Part {
  readonly model: AudioModel;
  player?: Promise<AudioPlayer>;
  disposed?: boolean;
}

const Parts = new WeakMap<object, Part>();

export function audioCommands(ctx: StructFeatureContext): StructCommand[] {
  const part = Parts.get(ctx.config)!;
  const port = ctx.media;
  const when = () => {
    if (port) return true as const;
    const code = 'struct.audio.unsupported';
    return { message: codeMessage(code), code };
  };
  const player = () =>
    (part.player ??= import('./player.js').then((m) => {
      const p = new m.AudioPlayer(ctx, part.model, port!);
      if (part.disposed) p.dispose();
      return p;
    }));
  const base = {
    category: 'Audio',
    effect: 'transient',
    safe: true,
    needs: ['security'],
    when,
  } as const;

  const play: StructCommand<{ src: string }> = {
    ...base,
    id: 'audio.play',
    title: 'Play audio',
    params: () => ({ src: PD.Text('') }),
    run: async (args, _ctx, signal) => (await player()).play(args.src, signal),
  };
  const open: StructCommand<{ src: string }> = {
    ...base,
    id: 'audio.open',
    title: 'Open audio',
    params: () => ({ src: PD.Text('') }),
    run: async (args, _ctx, signal) => (await player()).open(args.src, signal),
  };
  const playing = derive(part.model.state, (s) => s === 'playing');
  const toggle: StructCommand<{ src?: string }> = {
    ...base,
    id: 'audio.toggle',
    title: 'Play or pause audio',
    on: () => playing,
    params: () => ({ src: optional(PD.Text('')) }),
    run: async (args, _ctx, signal) => (await player()).toggle(args.src, signal),
  };
  const pause: StructCommand<NoArgs> = {
    ...base,
    id: 'audio.pause',
    title: 'Pause audio',
    run: async () => (await player()).pause(),
  };
  const stop: StructCommand<NoArgs> = {
    ...base,
    id: 'audio.stop',
    title: 'Stop audio',
    run: async () => (await player()).stop(),
  };
  const close: StructCommand<NoArgs> = {
    ...base,
    id: 'audio.close',
    title: 'Close audio',
    run: async () => (await player()).close(),
  };
  const seek: StructCommand<{ time: number }> = {
    ...base,
    id: 'audio.seek',
    title: 'Move in the audio',
    params: () => ({ time: PD.Numeric(0, { min: 0 }) }),
    run: async (args) => (await player()).seek(args.time),
  };
  return [play, open, toggle, pause, stop, seek, close];
}

export const AudioFeature: StructFeature = {
  id: 'audio',
  title: 'Audio',
  depends: ['security'],
  models(ctx) {
    const model = new AudioModel();
    Parts.set(ctx.config, { model });
    return { audio: model };
  },
  commands: audioCommands,
  init(ctx) {
    return () => {
      const part = Parts.get(ctx.config);
      Parts.delete(ctx.config);
      if (!part) return;
      part.disposed = true;
      void part.player?.then((p) => p.dispose());
    };
  },
  behaviors: [StopOnStep],
};

export { AudioFeature as Audio };
