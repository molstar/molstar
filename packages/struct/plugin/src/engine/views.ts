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
import { codedError } from './errors.js';
import type { EngineLoop } from './loop.js';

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

/** `config.views`'s defaults: the plugin's configuration holds them (plugin › Configuration). */
export const DefaultViewsConfig: ViewsConfig = CoreConfigDefaults().views;

export type ViewsConfig = CoreConfig['views'];

export class EngineViews {
  private readonly _views = new State<readonly EngineView[]>([]);
  /** The ids of the views being attached: they count against the limit and their ids are taken. */
  private readonly attaching = new Set<string>();
  private disposed = false;

  /** The attached views. */
  readonly views: ReadonlyState<readonly EngineView[]> = this._views.asReadonly;

  constructor(
    private readonly engine: PluginContext,
    private readonly bridge: EngineBridge,
    private readonly loop: EngineLoop,
    private readonly config: ViewsConfig = DefaultViewsConfig,
  ) {}

  /** Makes the host's canvas and attaches it to the engine, which draws what is loaded. */
  async attach(
    host: CanvasHost,
    options?: { id?: string; backends?: CanvasHostCreateOptions['backends'] },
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
    this.attaching.add(id);
    let canvas: HostedCanvas;
    try {
      canvas = await this.bridge.run(
        'struct.view.create-failed',
        () =>
          host.create({
            effects: this.engine.canvas3dEffects,
            passes: this.engine.canvas3dPasses,
            backends: options?.backends,
          }),
        'The canvas could not be made',
      );
    } finally {
      this.attaching.delete(id);
    }
    if (this.disposed) {
      canvas.dispose();
      throw codedError('struct.plugin.disposed', 'The plugin is disposed');
    }

    try {
      await this.bridge.run(
        'struct.view.attach-failed',
        () => this.engine.attachCanvas3d(canvas.canvas3d, canvas.context),
        'The canvas could not be attached',
      );
    } catch (e) {
      // the engine rolled its side back; the canvas made for it is freed
      canvas.dispose();
      throw e;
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
    return view;
  }

  /** Detaches `view` (by itself or its id), else every view; the scene stays. */
  detach(view?: EngineView | string) {
    const id = typeof view === 'string' ? view : view?.id;
    const detached = this._views.value.filter((v) => id === undefined || v.id === id);
    if (detached.length === 0) return;
    for (const v of detached) {
      this.bridge.unfollowCanvas();
      this.engine.detachCanvas3d();
      v.canvas.dispose();
    }
    this._views.set(this._views.value.filter((v) => !detached.includes(v)));
  }

  dispose() {
    this.detach();
    this.disposed = true;
  }
}
