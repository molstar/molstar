/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The one player of descriptions (plugin › Models › Audio), loaded at the first `audio.*` run: a link's `src`
// found like a picture (a file of the story's `.mvsx`; `load/described.ts`), else read through the policy as origin
// `file` within `config.markdown.maxAudioBytes`; the bytes handed to the media port. The engine's audio element
// is not used.

import type { CommandResult } from '@molstar/ui/commands/types';
import type { StructMediaPlayer, StructMediaPort, StructMediaSource } from '../../engine/ports.js';
import { addressOf, readDescribed } from '../../load/described.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeatureContext } from '../../spec.js';
import type { AudioModel } from './model.js';

const changed = (message: string): CommandResult => ({ changed: true, message });
const unchanged = (message: string): CommandResult => ({ changed: false, message });

export class AudioPlayer {
  #player: StructMediaPlayer | undefined;
  /** What `model.src` names: the same link in another story is another file. */
  #address: string | undefined;
  #unlisten: (() => void) | undefined;
  /** Each open or stop moves it on: a read that finishes after is dropped. */
  #epoch = 0;
  /** Whether a source being read plays once open (a pause while loading clears it). */
  #autoplay = true;
  /** Whether a source is being read (one opened paused says `paused` meanwhile, not `loading`). */
  #reading = false;

  constructor(
    private readonly ctx: StructFeatureContext,
    private readonly model: AudioModel,
    private readonly port: StructMediaPort,
  ) {}

  #isOpen(src: string) {
    return src === this.model.src.value && addressOf(this.ctx, src) === this.#address;
  }

  async play(src: string, signal: AbortSignal): Promise<CommandResult> {
    if (!this.#isOpen(src) || this.model.state.value === 'failed') return this.#openThen(src, signal, true);
    return (await this.#resume()) ?? this.#openThen(src, signal, true);
  }

  /** Plays what is open, or once it is read; undefined where nothing is. */
  async #resume(): Promise<CommandResult | undefined> {
    const m = this.model;
    if (m.state.value === 'playing') return unchanged('Already playing');
    if (m.state.value === 'loading' || this.#reading) {
      this.#autoplay = true;
      m.set({ state: 'loading' });
      return unchanged('Already loading');
    }
    return this.#player && this.#start(this.#player);
  }

  /** Reads `src` and stands ready at its start, paused; a play asked meanwhile plays it. */
  async open(src: string, signal: AbortSignal): Promise<CommandResult> {
    const m = this.model;
    if (this.#isOpen(src) && m.state.value !== 'failed') return unchanged('Already open');
    return this.#openThen(src, signal, false);
  }

  async #openThen(src: string, signal: AbortSignal, plays: boolean): Promise<CommandResult> {
    const m = this.model;
    const player = await this.#open(src, signal, plays);
    if (!player) return unchanged('Another source was asked for');
    if (!this.#autoplay) {
      m.set({ state: 'paused' });
      return changed('Opened, paused');
    }
    return this.#start(player);
  }

  async toggle(src: string | undefined, signal: AbortSignal): Promise<CommandResult> {
    const m = this.model;
    if (src !== undefined && !this.#isOpen(src)) return this.play(src, signal);
    const state = m.state.value;
    if (state === 'playing' || state === 'loading') return this.pause();
    const current = m.src.value;
    if (current === undefined) {
      const code = 'struct.audio.no-source';
      throw codedError(code, codeMessage(code));
    }
    return (state === 'failed' ? undefined : await this.#resume()) ?? this.#openThen(current, signal, true);
  }

  pause(): CommandResult {
    const m = this.model;
    if (m.state.value === 'loading' && this.#autoplay) {
      this.#autoplay = false;
      return changed('Paused');
    }
    if (m.state.value !== 'playing' || !this.#player) return unchanged('Not playing');
    this.#player.pause();
    m.set({ state: 'paused' });
    return changed('Paused');
  }

  stop(): CommandResult {
    const m = this.model;
    if (m.state.value === 'loading') {
      this.#epoch++;
      this.#reading = false;
      m.set({ state: 'idle', time: 0 });
      return changed('Stopped');
    }
    if (!this.#player || m.state.value === 'idle' || m.state.value === 'failed') return unchanged('Not playing');
    this.#player.pause();
    this.#player.seek?.(0);
    m.set({ state: 'idle', time: 0 });
    return changed('Stopped');
  }

  /** Moves to `time` (s), within the length once it is known; what plays goes on from there. */
  seek(time: number): CommandResult {
    const m = this.model;
    const player = this.#player;
    if (!player || m.src.value === undefined) {
      const code = 'struct.audio.no-source';
      throw codedError(code, codeMessage(code));
    }
    if (!player.seek) return unchanged('This player cannot seek');
    const length = m.duration.value;
    const to = Math.max(0, length > 0 ? Math.min(time, length) : time);
    player.seek(to);
    m.set({ time: to, ...(m.state.value === 'idle' ? { state: 'paused' as const } : {}) });
    return changed('Moved');
  }

  close(): CommandResult {
    const m = this.model;
    const had = m.src.value !== undefined || !!this.#player;
    this.#epoch++;
    this.#reading = false;
    this.#drop();
    m.set({ src: undefined, state: 'idle', time: 0, duration: 0 });
    return had ? changed('Closed') : unchanged('No audio is open');
  }

  dispose() {
    this.#epoch++;
    this.#drop();
  }

  #drop() {
    this.#unlisten?.();
    this.#unlisten = undefined;
    this.#player?.dispose();
    this.#player = undefined;
  }

  /** Reads `src` and opens it; undefined when another open or a stop came first. */
  async #open(src: string, signal: AbortSignal, plays: boolean): Promise<StructMediaPlayer | undefined> {
    const epoch = ++this.#epoch;
    this.#drop();
    this.#autoplay = plays;
    this.#reading = true;
    this.#address = addressOf(this.ctx, src);
    const m = this.model;
    m.set({ src, state: plays ? 'loading' : 'paused', time: 0, duration: 0 });
    try {
      const source = await this.#read(src, signal);
      if (epoch !== this.#epoch) return undefined;
      this.#reading = false;
      const player = this.port.open(source);
      this.#player = player;
      this.#unlisten = player.onState((s) => {
        if (this.#player !== player) return;
        if (s.error !== undefined) return m.set({ state: 'failed', time: s.time, duration: s.duration });
        if (s.ended) {
          player.seek?.(0);
          return m.set({ state: 'idle', time: 0, duration: s.duration });
        }
        m.set({ time: s.time, duration: s.duration });
      });
      return player;
    } catch (e) {
      if (epoch === this.#epoch) {
        this.#reading = false;
        this.#drop();
        m.set({ state: 'failed' });
      }
      throw e;
    }
  }

  /**
   * Plays the open player: `loading` while the port starts it (a browser's `play()` resolves later), then what was asked
   * meanwhile wins: a pause leaves it paused, a stop at the start, a close or another source drops it.
   */
  async #start(player: StructMediaPlayer): Promise<CommandResult> {
    const epoch = this.#epoch;
    this.#autoplay = true;
    this.model.set({ state: 'loading' });
    const superseded = () => this.#player !== player || epoch !== this.#epoch;
    try {
      await player.play();
    } catch (e) {
      if (superseded()) return unchanged('Stopped while starting');
      // a browser plays no sound before the person's first press: open, and waiting for it
      if (e instanceof Error && e.name === 'NotAllowedError') {
        this.model.set({ state: 'paused' });
        return unchanged('Ready: this browser plays sound after a press');
      }
      this.model.set({ state: 'failed' });
      const code = 'struct.audio.failed';
      const message = e instanceof Error ? e.message : String(e);
      throw codedError(code, codeMessage(code, { message }), message, e);
    }
    if (this.#player !== player) return unchanged('Another source was asked for');
    if (epoch !== this.#epoch) {
      player.pause();
      player.seek?.(0);
      return unchanged('Stopped while starting');
    }
    if (!this.#autoplay) {
      player.pause();
      this.model.set({ state: 'paused' });
      return changed('Paused while starting');
    }
    this.model.set({ state: 'playing' });
    return changed('Playing');
  }

  #read(src: string, signal: AbortSignal): Promise<StructMediaSource> {
    // a malformed escape or base64: the source cannot be played, said with its code
    const malformed = (e: unknown) => {
      const code = 'struct.audio.failed';
      const message = `the data URI of ${src} is malformed`;
      return codedError(code, codeMessage(code, { message }), message, e);
    };
    return readDescribed(this.ctx, src, { maxBytes: this.ctx.config.markdown.maxAudioBytes, signal, malformed });
  }
}
