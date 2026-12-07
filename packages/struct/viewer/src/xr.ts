/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// XR (viewer › Stage › The toolbar, XR): the immersive session of the canvas the viewer made. The device's `xr` setting
// and the session are the viewer's to apply (plugin › Canvas › Look and device): the viewer wraps its canvas host and
// follows the engine's XR manager of the canvas it made; `view.xr` enters and leaves.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { CanvasHost } from '@molstar/struct-plugin';

/** The engine's XR of a canvas (`Canvas3D.xr`), what the viewer reads of it. */
export interface EngineXr {
  request(): Promise<void>;
  end(): Promise<void>;
  readonly isSupported: { readonly value: boolean; subscribe(fn: (v: boolean) => void): { unsubscribe(): void } };
  readonly isPresenting: { readonly value: boolean; subscribe(fn: (v: boolean) => void): { unsubscribe(): void } };
}

/** The viewer's XR (`viewer.xr`): whether the browser offers a session for its canvas, whether one runs. */
export interface ViewerXr {
  /** The browser offers an immersive session (VR or AR) here; false with no canvas. */
  readonly supported: ReadonlyState<boolean>;
  /** A session runs. */
  readonly presenting: ReadonlyState<boolean>;
  /** Enters (`true`), leaves (`false`) or toggles the session; rejects with the browser's refusal. */
  set(on?: boolean): Promise<void>;
}

/** The viewer's XR over the canvas it made (`bind` as the canvas is made; nothing before). */
export class XrPort implements ViewerXr {
  readonly #supported = new State(false);
  readonly #presenting = new State(false);
  #engine: EngineXr | undefined;
  #stop: (() => void) | undefined;

  get supported(): ReadonlyState<boolean> {
    return this.#supported.asReadonly;
  }

  get presenting(): ReadonlyState<boolean> {
    return this.#presenting.asReadonly;
  }

  /** Follows a canvas's XR (a new canvas replaces the last). */
  bind(engine: EngineXr): void {
    this.unbind();
    this.#engine = engine;
    const a = engine.isSupported.subscribe((v) => this.#supported.set(v));
    const b = engine.isPresenting.subscribe((v) => this.#presenting.set(v));
    this.#stop = () => {
      a.unsubscribe();
      b.unsubscribe();
    };
  }

  unbind(): void {
    this.#stop?.();
    this.#stop = undefined;
    this.#engine = undefined;
    this.#supported.set(false);
    this.#presenting.set(false);
  }

  async set(on = !this.#presenting.value): Promise<void> {
    const e = this.#engine;
    if (!e || on === this.#presenting.value) return;
    if (on) await e.request();
    else await e.end();
  }
}

/** The host's canvases, each one's XR followed by `xr` (and let go when it goes). */
export function withXr(host: CanvasHost, xr: XrPort): CanvasHost {
  return {
    kind: host.kind,
    size: host.size,
    async create(options) {
      const made = await host.create(options);
      const engine = (made.canvas3d as { xr?: EngineXr }).xr;
      if (!engine?.isSupported) return made;
      xr.bind(engine);
      return {
        ...made,
        dispose() {
          xr.unbind();
          made.dispose();
        },
      };
    },
  };
}
