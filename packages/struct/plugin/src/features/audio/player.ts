/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The one player of descriptions (plugin › Models › Audio), loaded at the first `audio.*` run: a link's `src`
// resolved like an image (the engine's URI resolvers: an `.mvsx` entry as a data URI), else read through the policy as
// origin `file` within `config.markdown.maxAudioBytes`; the bytes handed to the media port. The engine's audio element
// is not used.

import { Asset } from '@molstar/core/util/assets';
import type { CommandResult } from '@molstar/ui/commands/types';
import type { StructMediaPlayer, StructMediaPort, StructMediaSource } from '../../engine/ports.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import { checkBound } from '../../security/bounds.js';
import type { StructFeatureContext } from '../../spec.js';
import { securityPartOf } from '../security/index.js';
import type { AudioModel } from './model.js';

const changed = (message: string): CommandResult => ({ changed: true, message });
const unchanged = (message: string): CommandResult => ({ changed: false, message });

/** A data URI's bytes and type, its size bounded before it is decoded. */
function fromDataUri(name: string, uri: string, maxBytes: number): StructMediaSource {
  const comma = uri.indexOf(',');
  const head = uri.slice(5, comma < 0 ? 5 : comma);
  const body = comma < 0 ? '' : uri.slice(comma + 1);
  const base64 = /;base64$/i.test(head);
  const refused = checkBound(name, base64 ? Math.floor((body.length * 3) / 4) : body.length, maxBytes);
  if (refused) throw refused;
  const type = head.replace(/;base64$/i, '').split(';')[0] || undefined;
  let bytes: Uint8Array;
  try {
    if (base64) {
      const text = atob(body);
      bytes = new Uint8Array(text.length);
      for (let i = 0; i < text.length; i++) bytes[i] = text.charCodeAt(i);
    } else bytes = new TextEncoder().encode(decodeURIComponent(body));
  } catch (e) {
    // a malformed escape or base64: the source cannot be played, said with its code
    const code = 'struct.audio.failed';
    const message = `the data URI of ${name} is malformed`;
    throw codedError(code, codeMessage(code, { message }), message, e);
  }
  return { name, bytes, ...(type ? { type } : {}) };
}

export class AudioPlayer {
  #player: StructMediaPlayer | undefined;
  #unlisten: (() => void) | undefined;
  /** Each open or stop moves it on: a read that finishes after is dropped. */
  #epoch = 0;
  /** Whether a source being read plays once open (a pause while loading clears it). */
  #autoplay = true;

  constructor(
    private readonly ctx: StructFeatureContext,
    private readonly model: AudioModel,
    private readonly port: StructMediaPort,
  ) {}

  async play(src: string, signal: AbortSignal): Promise<CommandResult> {
    const m = this.model;
    if (src === m.src.value && m.state.value !== 'failed') {
      if (m.state.value === 'playing') return unchanged('Already playing');
      if (m.state.value === 'loading') {
        this.#autoplay = true;
        return unchanged('Already loading');
      }
      if (this.#player) return this.#start(this.#player);
    }
    const player = await this.#open(src, signal);
    if (!player) return unchanged('Another source was asked for');
    if (!this.#autoplay) {
      m.set({ state: 'paused' });
      return changed('Opened, paused');
    }
    return this.#start(player);
  }

  async toggle(src: string | undefined, signal: AbortSignal): Promise<CommandResult> {
    const m = this.model;
    if (src !== undefined && src !== m.src.value) return this.play(src, signal);
    const state = m.state.value;
    if (state === 'playing' || state === 'loading') return this.pause();
    const current = m.src.value;
    if (current === undefined) {
      const code = 'struct.audio.no-source';
      throw codedError(code, codeMessage(code));
    }
    return this.play(current, signal);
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
      m.set({ state: 'idle', time: 0 });
      return changed('Stopped');
    }
    if (!this.#player || m.state.value === 'idle' || m.state.value === 'failed') return unchanged('Not playing');
    this.#player.pause();
    this.#player.seek?.(0);
    m.set({ state: 'idle', time: 0 });
    return changed('Stopped');
  }

  close(): CommandResult {
    const m = this.model;
    const had = m.src.value !== undefined || !!this.#player;
    this.#epoch++;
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
  async #open(src: string, signal: AbortSignal): Promise<StructMediaPlayer | undefined> {
    const epoch = ++this.#epoch;
    this.#drop();
    this.#autoplay = true;
    const m = this.model;
    m.set({ src, state: 'loading', time: 0, duration: 0 });
    try {
      const source = await this.#read(src, signal);
      if (epoch !== this.#epoch) return undefined;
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

  /**
   * The source's bytes: an archive's entry (the engine's resolvers), else a read judged as origin `file`. A resolver's
   * output is trusted, not judged: resolvers are the composition's (the MolViewSpec archive's), never a file's.
   */
  async #read(src: string, signal: AbortSignal): Promise<StructMediaSource> {
    const { engine, config } = this.ctx;
    const max = config.markdown.maxAudioBytes;
    const resolved = await engine.managers.markdownExtensions.tryResolveUri(src);
    if (typeof resolved === 'string' && /^data:/i.test(resolved)) return fromDataUri(src, resolved, max);
    const location = typeof resolved === 'string' ? resolved : src;
    // the security feature is composed (`needs`): its policy-checking manager, judged as a file's read
    const assets = securityPartOf(config)!.assets!.forScope({ origin: 'file' });
    const read = assets.resolve(Asset.Url(location), 'binary', { store: false, maxBytes: max, signal });
    const w = await engine.runTask(read);
    const bytes = w.data;
    w.dispose();
    // a host's manager that does not bound the read: checked whole
    const refused = checkBound(src, bytes.length, max);
    if (refused) throw refused;
    return { name: src, bytes };
  }
}
