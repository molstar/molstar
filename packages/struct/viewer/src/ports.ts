/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The plugin's ports for a browser page (viewer › Ports; plugin › Ports): a clock on animation
// frames, the media port on `HTMLAudioElement` and the page's paint. `domPorts()` gives them as `createStructPlugin`'s options; a host
// adds its own storage and persistence key (the app's `browserStorage()`).

import type { StructMediaPort, StructPluginOptions } from '@molstar/struct-plugin';
import { packedAssets } from '@molstar/struct-plugin/packed-files';
import { pagePainted } from '@molstar/ui/dom/painted';

/** A clock on animation frames (the DOM clock port). */
export function frameClock(): NonNullable<StructPluginOptions['clock']> {
  return {
    now: () => performance.now(),
    // a hidden page draws no animation frames
    get paused() {
      return typeof document !== 'undefined' && document.hidden;
    },
    requestFrame(fn) {
      const id = requestAnimationFrame(fn);
      return () => cancelAnimationFrame(id);
    },
  };
}

/**
 * The media port on the DOM: each source an `HTMLAudioElement` on a Blob URL of the bytes the plugin read through its
 * policy, its time, length, end and errors reported as they change; disposed with its URL revoked.
 */
export function domMediaPort(): StructMediaPort {
  return {
    open(source) {
      const blob = new Blob([source.bytes as Uint8Array<ArrayBuffer>], source.type ? { type: source.type } : {});
      const url = URL.createObjectURL(blob);
      const el = document.createElement('audio');
      el.preload = 'auto';
      el.src = url;
      const listeners = new Set<Parameters<ReturnType<StructMediaPort['open']>['onState']>[0]>();
      const emit = (error?: string) => {
        const state = {
          time: el.currentTime,
          duration: Number.isFinite(el.duration) ? el.duration : 0,
          ended: el.ended,
          ...(error !== undefined ? { error } : {}),
        };
        for (const l of listeners) l(state);
      };
      const onChange = () => emit();
      const onError = () => emit(el.error?.message || 'The audio could not be decoded');
      const events = ['timeupdate', 'durationchange', 'loadedmetadata', 'ended'] as const;
      for (const e of events) el.addEventListener(e, onChange);
      el.addEventListener('error', onError);
      return {
        play: () => el.play(),
        pause: () => el.pause(),
        seek: (time) => {
          el.currentTime = time;
        },
        onState(listener) {
          listeners.add(listener);
          return () => listeners.delete(listener);
        },
        dispose() {
          listeners.clear();
          for (const e of events) el.removeEventListener(e, onChange);
          el.removeEventListener('error', onError);
          el.pause();
          el.removeAttribute('src');
          el.load();
          URL.revokeObjectURL(url);
        },
      };
    },
  };
}

/**
 * The ports a browser page gives the plugin: the frame clock, the DOM's media, when what shows is painted, and the files
 * packed with the page where it has some.
 */
export function domPorts(): Pick<StructPluginOptions, 'assets' | 'clock' | 'media' | 'painted'> {
  const assets = packedAssets();
  return { clock: frameClock(), media: domMediaPort(), painted: pagePainted, ...(assets ? { assets } : {}) };
}
