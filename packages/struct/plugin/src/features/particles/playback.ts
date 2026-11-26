/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A particle list's frames (plugin › Particles, Frames): the list cell's frame written with one update in flight, the
// latest asked winning (EC-111's rule); playback on the clock port, outside a command, skipping a tick while a lane run
// or group is open (its frame would join that step). One player at a time: a list's playback stops a structure's.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { PluginContext } from '@molstar/plugin/context';
import type { StructClock } from '../../engine/ports.js';
import type { SettleSource } from '../../engine/settle.js';
import type { Ref } from '../../models/scene-types.js';
import { nextFrame, type PlaybackMode } from '../trajectory/index.js';
import { framesOf } from './model.js';

export interface ParticlePlaybackState {
  /** The list whose frames play, if any. */
  readonly playing?: Ref;
  readonly mode: PlaybackMode;
  readonly secondsPerPass: number;
}

export class ParticlePlayback {
  readonly #state: State<ParticlePlaybackState>;
  #cancel: (() => void) | undefined;
  #shownAt: number | undefined;
  #dir: 1 | -1 = 1;
  #inFlight: Promise<void> | undefined;
  readonly #wanted = new Map<Ref, number>();

  constructor(
    private readonly engine: PluginContext,
    private readonly clock: StructClock,
    defaults: { mode: PlaybackMode; secondsPerPass: number },
    private readonly laneOpen: () => boolean,
  ) {
    this.#state = new State<ParticlePlaybackState>({ ...defaults });
  }

  get state(): ReadonlyState<ParticlePlaybackState> {
    return this.#state.asReadonly;
  }

  setOptions(o: { mode?: PlaybackMode; secondsPerPass?: number }) {
    const next = { ...this.#state.value };
    if (o.mode !== undefined) next.mode = o.mode;
    if (o.secondsPerPass !== undefined) next.secondsPerPass = o.secondsPerPass;
    this.#state.set(next);
  }

  /** The list shows `frame`: the latest asked wins while one update is in flight. */
  setFrame(list: Ref, frame: number): Promise<void> {
    this.#wanted.set(list, frame);
    if (this.#inFlight) return this.#inFlight;
    const flight: Promise<void> = (async () => {
      while (this.#wanted.size) {
        for (const [ref, f] of this.#wanted) {
          this.#wanted.delete(ref);
          const cell = this.engine.state.data.cells.get(ref);
          if (!cell) continue;
          const params = cell.transform.params as { frameIndex?: number };
          if (params.frameIndex === f) continue;
          await this.engine
            .build()
            .to(ref)
            .update({ ...params, frameIndex: f })
            .commit();
        }
      }
    })().finally(() => {
      if (this.#inFlight === flight) this.#inFlight = undefined;
    });
    this.#inFlight = flight;
    return flight;
  }

  play(list: Ref) {
    this.stop();
    this.#state.set({ ...this.#state.value, playing: list });
    this.#dir = 1;
    this.#shownAt = undefined;
    this.#cancel = this.clock.requestFrame((t) => this.tick(t));
  }

  stop() {
    this.#cancel?.();
    this.#cancel = undefined;
    if (this.#state.value.playing !== undefined) {
      const { playing: _, ...rest } = this.#state.value;
      this.#state.set(rest);
    }
  }

  /** One clock frame: the next frame once the current one has shown for its share of a pass. */
  tick(time: number) {
    this.#cancel = undefined;
    const { playing, mode, secondsPerPass } = this.#state.value;
    if (playing === undefined) return;
    const f = framesOf(this.engine, playing);
    if (!f) return this.stop();
    this.#shownAt ??= time;
    if (!this.#inFlight && !this.laneOpen() && time - this.#shownAt >= (secondsPerPass * 1000) / f.count) {
      const next = nextFrame(f.index, f.count, mode, this.#dir);
      if (!next) return this.stop();
      this.#dir = next[1];
      this.#shownAt = time;
      void this.setFrame(playing, next[0]);
    }
    this.#cancel = this.clock.requestFrame((t) => this.tick(t));
  }

  /** A frame update in flight: what settle waits for. */
  readonly settleSource: SettleSource = {
    collect: (out) => {
      if (this.#inFlight) out.push({ kind: 'command', label: 'particle frame' });
    },
  };

  dispose() {
    this.stop();
  }
}
