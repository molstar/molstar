/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { PluginContext } from '@molstar/engine/context';
import type { EngineBridge } from './bridge.js';
import type { CanvasHost, CanvasHostCreateOptions, HostedCanvas } from '@molstar/engine-headless/canvas-host';
import { type CoreConfig, CoreConfigDefaults } from '../config.js';
import type { PolicyAssetManager } from '../security/assets.js';
import { abortedError, type CodedError, codedError, wrapEngineError } from './errors.js';
import type { EngineLoop } from './loop.js';
import type { SettleSource } from './settle.js';

/**
 * The engine side of views (plugin › Lifetime, Views): a view is the engine's canvas on a host's canvas, attached
 * before or after a load (the engine adds the scene's representations) and detached keeping the scene. The API is
 * plural; the engine has one canvas, so `config.views.max` is 1 and a second attach fails `struct.view.unsupported`.
 */
export interface EngineView {
  readonly id: string;
  readonly host: CanvasHost;
  readonly canvas: HostedCanvas;
  readonly size: ReadonlyState<readonly [w: number, h: number]>;
  dispose(): void;
}

/**
 * The canvas now (plugin › Lifetime, The canvas's making): none asked for, one being made, one attached, or the last one
 * asked for not made (`error` why). A view attached keeps it `ready`.
 */
export interface CanvasStatus {
  readonly status: 'none' | 'making' | 'ready' | 'failed';
  readonly error?: CodedError;
}

const NoCanvas: CanvasStatus = { status: 'none' };
const Making: CanvasStatus = { status: 'making' };
const Ready: CanvasStatus = { status: 'ready' };

/** `config.views`'s defaults: the plugin's configuration holds them (plugin › Configuration). */
export const DefaultViewsConfig: ViewsConfig = CoreConfigDefaults().views;

export type ViewsConfig = CoreConfig['views'];

export class EngineViews {
  private readonly _views = new State<readonly EngineView[]>([]);
  private readonly _status = new State<CanvasStatus>(NoCanvas);
  /** The views being attached: they count against the limit, their ids are taken; one detached meanwhile is abandoned. */
  private readonly attaching = new Map<string, { abandoned: boolean }>();
  private disposed = false;

  /** The attached views. */
  readonly views: ReadonlyState<readonly EngineView[]> = this._views.asReadonly;
  /** The canvas now: being made, attached, not made (plugin › Lifetime, The canvas's making). */
  readonly status: ReadonlyState<CanvasStatus> = this._status.asReadonly;

  /** The canvas's making as settle's source (plugin › Settle). */
  readonly settleSource: SettleSource = {
    collect: (out) => {
      if (this._status.value.status === 'making') out.push({ kind: 'canvas', label: 'the canvas being made' });
    },
    onChange: (fn) => this._status.listen(fn),
  };

  constructor(
    private readonly engine: PluginContext,
    private readonly bridge: EngineBridge,
    private readonly loop: EngineLoop,
    private readonly config: ViewsConfig = DefaultViewsConfig,
  ) {}

  /** Makes the host's canvas and attaches it to the engine, which draws what is loaded. */
  async attach(
    host: CanvasHost,
    options?: { id?: string } & Pick<CanvasHostCreateOptions, 'backends' | 'warn'>,
  ): Promise<EngineView> {
    if (this.disposed) throw codedError('struct.plugin.disposed', 'The plugin is disposed');
    const id = options?.id ?? this.config.defaultId;
    if (this._views.value.length + this.attaching.size >= this.config.max) {
      throw codedError(
        'struct.view.unsupported',
        `At most ${this.config.max} view${this.config.max === 1 ? '' : 's'} can be attached`,
      );
    }
    if (this.attaching.has(id) || this._views.value.some((v) => v.id === id)) {
      throw codedError('struct.view.unsupported', `A view '${id}' is attached already`);
    }

    // the id reserved while the canvas is made: an attach started meanwhile sees it taken
    const making = { abandoned: false };
    this.attaching.set(id, making);
    this.tell();
    let canvas: HostedCanvas;
    try {
      canvas = await this.bridge.run(
        'struct.view.create-failed',
        () =>
          host.create({
            effects: this.engine.canvas3dEffects,
            passes: this.engine.canvas3dPasses,
            backends: options?.backends,
            // (the policy's, where there is one: each image read as who named it)
            assets:
              (this.engine.managers.asset as Partial<PolicyAssetManager>).forCanvas?.() ?? this.engine.managers.asset,
            warn: options?.warn,
          }),
        'The canvas could not be made',
      );
    } catch (e) {
      // one abandoned meanwhile says nothing of the canvas asked for since
      if (making.abandoned) throw this.gone();
      this.attaching.delete(id);
      this.tell(e as CodedError);
      throw e;
    }
    // detached or disposed while it was made: nothing of it stays
    if (making.abandoned) {
      canvas.dispose();
      throw this.gone();
    }

    // (no wait from here to the view listed: nothing sees a canvas half attached)
    this.attaching.delete(id);
    try {
      // (plugin › Canvas › Camera, A placed camera; a stand-in may take none)
      canvas.canvas3d.setAttribs?.({ keepPlacedCamera: true });
      this.engine.attachCanvas3d(canvas.canvas3d, canvas.context);
    } catch (e) {
      // the engine rolled its side back; the canvas made for it is freed
      canvas.dispose();
      const error = wrapEngineError(e, 'struct.view.attach-failed', 'The canvas could not be attached');
      this.tell(error);
      throw error;
    }
    this.bridge.followCanvas();
    this.loop.requestFrame();

    const view: EngineView = {
      id,
      host,
      canvas,
      size: host.size,
      dispose: () => this.detach(view),
    };
    this._views.set([...this._views.value, view]);
    this.tell();
    return view;
  }

  /** Detaches `view` (by itself or its id), else every view; the scene stays. One still being made is abandoned. */
  detach(view?: EngineView | string) {
    const id = typeof view === 'string' ? view : view?.id;
    for (const [k, making] of this.attaching) {
      // a view held is attached already: only an id, or everything, names one being made
      if (id !== undefined && view !== k) continue;
      making.abandoned = true;
      this.attaching.delete(k);
    }
    const detached = this._views.value.filter((v) => id === undefined || v.id === id);
    for (const v of detached) {
      this.bridge.unfollowCanvas();
      this.engine.detachCanvas3d();
      v.canvas.dispose();
    }
    if (detached.length) this._views.set(this._views.value.filter((v) => !detached.includes(v)));
    this.tell();
  }

  /** Resolves once no canvas is being made (attached, failed or none); rejects with `aborted` when `signal` aborts. */
  made(signal?: AbortSignal): Promise<void> {
    if (signal?.aborted) return Promise.reject(abortedError(signal.reason));
    if (this._status.value.status !== 'making') return Promise.resolve();
    return new Promise((resolve, reject) => {
      const off = this._status.listen((s) => s.status !== 'making' && end(resolve));
      const aborted = () => end(() => reject(abortedError(signal!.reason)));
      const end = (then: () => void) => {
        off();
        signal?.removeEventListener('abort', aborted);
        then();
      };
      signal?.addEventListener('abort', aborted);
    });
  }

  /** What an attach abandoned meanwhile rejects with. */
  private gone(): CodedError {
    return this.disposed ? codedError('struct.plugin.disposed', 'The plugin is disposed') : abortedError();
  }

  /** The status after a change: a view attached, one being made, else `error` or none. */
  private tell(error?: CodedError) {
    const next: CanvasStatus = this._views.value.length
      ? Ready
      : this.attaching.size
        ? Making
        : error
          ? { status: 'failed', error }
          : NoCanvas;
    if (next !== this._status.value) this._status.set(next);
  }

  dispose() {
    this.disposed = true;
    this.detach();
  }
}
