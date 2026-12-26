/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The engine bridge (plugin › Engine bridge): the only module of the plugin that touches rxjs. It subscribes to the
// engine's streams and feeds the plugin's own reactive states and streams (`@molstar/core/reactive`); everything else
// of the plugin reads those, never the engine's streams.

import { type Observable, type ReadonlyState, State, Subject } from '@molstar/core/reactive';
import type { KeyInput } from '@molstar/core/util/input/input-observer';
import type { PluginContext } from '@molstar/engine/context';
import type { PluginState } from '@molstar/engine/state';
import type { InteractivityManager } from '@molstar/engine/state/manager/interactivity';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { from, skip, type Subscription } from 'rxjs';
import { codeMessage } from '../reporting/codes.js';
import { type CodedError, codedError, withoutClass, wrapEngineError } from './errors.js';

/** core's `State.transaction` (`state/state.ts`), as it takes a failed one back. */
const Reverting = 'Error during state transaction, reverting';

/** What one engine state update changed in the data tree: written once per update. */
export interface EngineDataChange {
  /** Counts the writes, from 0 (nothing yet). */
  readonly revision: number;
  /** Refs of cells made or changed (their object, params or state). */
  readonly changed: readonly string[];
  /** Refs of cells removed. */
  readonly removed: readonly string[];
}

export interface EngineTask {
  readonly id: number;
  /** The `Task`'s own id: what the one who made it knows it by. */
  readonly task: number;
  readonly label: string;
  readonly message: string;
  readonly progress: { readonly current: number; readonly max: number } | 'indeterminate';
}

export interface EngineLogEntry {
  readonly level: 'error' | 'warning' | 'info' | 'message';
  readonly message: string;
  readonly timestamp: number;
}

export type EngineCanvasEvent =
  | { readonly kind: 'wake' }
  | { readonly kind: 'drew' }
  | { readonly kind: 'backend' }
  /** The engine set the canvas's props itself (a snapshot step's, a runtime's reset): what the look model follows. */
  | { readonly kind: 'settings' }
  /** The canvas's drawing buffer took a new size (`Canvas3D.resized`). */
  | { readonly kind: 'resized' }
  /** The canvas's GL context was lost, or restored (`Canvas3DContext.contextLost`, `contextRestored`). */
  | { readonly kind: 'context-lost' }
  | { readonly kind: 'context-restored' };

/** The events, made once: a frame's `drew` allocates nothing (plugin › Performance). */
const Wake: EngineCanvasEvent = { kind: 'wake' };
const Drew: EngineCanvasEvent = { kind: 'drew' };
const Backend: EngineCanvasEvent = { kind: 'backend' };
const Settings: EngineCanvasEvent = { kind: 'settings' };
const Resized: EngineCanvasEvent = { kind: 'resized' };
const ContextLost: EngineCanvasEvent = { kind: 'context-lost' };
const ContextRestored: EngineCanvasEvent = { kind: 'context-restored' };
/**
 * Where the engine's pointer and key input goes (plugin › Events › Pointer): its own event objects, passed as they
 * are (the hover path makes nothing of its own here).
 */
export interface EngineInputSink {
  hover(e: InteractivityManager.HoverEvent): void;
  click(e: InteractivityManager.ClickEvent): void;
  drag(e: InteractivityManager.DragEvent): void;
  key(e: KeyInput): void;
}

const NoChange: EngineDataChange = { revision: 0, changed: [], removed: [] };

export interface EngineBridgeOptions {
  /**
   * The canvas's click slop (`config.interaction.clickSlopPx`): set on each attached canvas's input, so its clicks and
   * the forwarded gestures use one value (plugin › Events › Pointer); XR keeps the engine's.
   */
  readonly clickSlopPx?: { readonly pointer: number; readonly touch: number };
}

export class EngineBridge {
  private readonly subs: Subscription[] = [];
  private canvasSubs: Subscription[] = [];
  /**
   * The engine's highlight and select marks drawn on the attached canvas (plugin › Engine bridge):
   * its own canvas behaviors that would (highlight and select on the canvas) are not composed.
   */
  private readonly markProvider: InteractivityManager.LociMarkProvider = (loci, action) =>
    this.engine.canvas3d?.mark(loci, action);
  private readonly listeners = new Set<() => void>();
  private disposed = false;

  private readonly _data = new State<EngineDataChange>(NoChange);
  private readonly _updating = new State(false);
  private readonly _tasks = new State<readonly EngineTask[]>([]);
  private readonly _log = new Subject<EngineLogEntry>();
  private readonly _errors = new Subject<CodedError>();
  private readonly _canvas = new Subject<EngineCanvasEvent>();
  private readonly _transitions = new Subject<void>();
  private readonly _animation = new State<string | undefined>(undefined);
  private readonly _snapshotApplied = new Subject<PluginState.Snapshot>();
  private readonly _representations = new Subject<string>();

  /** Collected while the data tree updates; written as one change when it is done. */
  private changed = new Set<string>();
  private removed = new Set<string>();
  private inUpdate = false;

  /** One write per engine state update (a transaction is one update). */
  readonly data: ReadonlyState<EngineDataChange> = this._data.asReadonly;
  /** The engine's data or behavior tree is updating. */
  readonly updating: ReadonlyState<boolean> = this._updating.asReadonly;
  /** The engine's tasks reporting progress, by id. */
  readonly tasks: ReadonlyState<readonly EngineTask[]> = this._tasks.asReadonly;
  /** Each engine log line. */
  readonly log: Observable<EngineLogEntry> = this._log.asObservable();
  /** Engine errors, coded: an error log line (`struct.engine.error`), a cell that failed (`struct.engine.cell-failed`). */
  readonly errors: Observable<CodedError> = this._errors.asObservable();
  /**
   * The attached canvas: woken (given work while idle, or a state animation started), drew, its backend changed, its
   * props set by the engine, resized, its context lost or restored.
   */
  readonly canvas: Observable<EngineCanvasEvent> = this._canvas.asObservable();
  /**
   * The engine started a snapshot's transition on its own animation manager (a snapshot it applied that autoplays):
   * once per start, for the story to take over on the plugin's clock (plugin › Session › Snapshots).
   */
  readonly transitions: Observable<void> = this._transitions.asObservable();
  /** The name of the engine's state animation playing now (its own manager's: a snapshot's transition too), else none. */
  readonly animation: ReadonlyState<string | undefined> = this._animation.asReadonly;
  /** Each snapshot the engine applied (`state.setSnapshot`): what tells a story's step shown from an edit of its list. */
  readonly snapshotApplied: Observable<PluginState.Snapshot> = this._snapshotApplied.asObservable();
  /**
   * The ref of each representation the engine made, recreated or updated in place (a geometry rebuilt): what marks it
   * carries are the plugin's to write again (the selection's, plugin › Selection › Marks).
   */
  readonly representations: Observable<string> = this._representations.asObservable();

  constructor(
    private readonly engine: PluginContext,
    private readonly options: EngineBridgeOptions = {},
  ) {
    const data = engine.state.data;

    this.subs.push(
      data.behaviors.isUpdating.subscribe((updating) => {
        this.inUpdate = updating;
        if (!updating) this.flush();
      }),
    );
    this.subs.push(
      engine.behaviors.state.isUpdating.subscribe((updating) => {
        this._updating.set(updating);
        this.notify();
      }),
    );
    this.subs.push(data.events.cell.created.subscribe((e) => this.touch(e.ref)));
    this.subs.push(data.events.cell.stateUpdated.subscribe((e) => this.touch(e.ref)));
    this.subs.push(
      data.events.cell.removed.subscribe((e) => {
        this.changed.delete(e.ref);
        this.removed.add(e.ref);
        if (!this.inUpdate) this.flush();
      }),
    );
    this.subs.push(data.events.object.updated.subscribe((e) => this.touch(e.ref)));
    // made, recreated (an update the transformer cannot apply in place) or rebuilt in place: its marks are gone or stale
    const representation = (e: { ref: string; obj: unknown }) => {
      if (SO.isRepresentation3D(e.obj as never)) this._representations.next(e.ref);
    };
    this.subs.push(data.events.object.created.subscribe(representation));
    this.subs.push(data.events.object.updated.subscribe(representation));

    this.subs.push(
      engine.events.log.subscribe((e) => {
        const entry: EngineLogEntry = { level: e.type, message: e.message, timestamp: +e.timestamp };
        this._log.next(entry);
        // the note that a transaction is taken back names no cause: its run fails with it, a cell's error is its own line
        if (e.type === 'error' && e.message !== Reverting)
          this._errors.next(
            codedError(
              'struct.engine.error',
              codeMessage('struct.engine.error', { error: withoutClass(e.message) }),
              e.message,
            ),
          );
      }),
    );

    this.subs.push(engine.state.snapshotApplied.subscribe((s) => this._snapshotApplied.next(s)));

    const animation = engine.managers.animation;
    let transitionOn = false;
    this.subs.push(
      animation.events.updated.subscribe(() => {
        const on = animation.isAnimating && animation.isAnimatingStateTransition;
        if (on && !transitionOn) this._transitions.next();
        transitionOn = on;
        this._animation.set(animation.isAnimating ? animation.current?.anim.name : undefined);
      }),
    );

    const tasks = new Map<number, EngineTask>();
    this.subs.push(
      engine.events.task.progress.subscribe((e) => {
        const p = e.progress.root.progress;
        tasks.set(e.id, {
          id: e.id,
          task: p.taskId,
          label: p.taskName,
          message: p.message,
          progress: p.isIndeterminate ? 'indeterminate' : { current: p.current, max: p.max },
        });
        this._tasks.set([...tasks.values()]);
      }),
    );
    this.subs.push(
      engine.events.task.finished.subscribe((e) => {
        if (tasks.delete(e.id)) this._tasks.set([...tasks.values()]);
        this.notify();
      }),
    );
  }

  /** The engine subscriptions this bridge holds open: 0 after `dispose`. */
  get liveSubscriptions() {
    let n = 0;
    for (const s of this.subs) if (!s.closed) n++;
    for (const s of this.canvasSubs) if (!s.closed) n++;
    return n;
  }

  /** Changes collected and not yet written (the data tree is updating). */
  get pendingWrites() {
    return this.changed.size + this.removed.size;
  }

  /** Told after anything settle waits on may have changed (an update ended, a task finished, the canvas drew). */
  onChange(fn: () => void): () => void {
    this.listeners.add(fn);
    return () => this.listeners.delete(fn);
  }

  /**
   * Follows the engine's attached canvas (`PluginContext.attachCanvas3d`) until `unfollowCanvas`; gives its input the
   * click slop.
   */
  followCanvas() {
    this.unfollowCanvas();
    const canvas3d = this.engine.canvas3d;
    if (!canvas3d || this.disposed) return;
    const input = this.engine.canvas3dContext?.input;
    const slop = this.options.clickSlopPx;
    if (input && slop) input.clickSlop = { ...input.clickSlop, pointer: slop.pointer, touch: slop.touch };
    this.canvasSubs.push(
      canvas3d.wake.subscribe(() => {
        this._canvas.next(Wake);
        this.notify();
      }),
    );
    this.canvasSubs.push(
      canvas3d.didDraw.subscribe(() => {
        this._canvas.next(Drew);
        this.notify();
      }),
    );
    // a state animation's frames draw on the canvas: its start wakes the loop as the canvas's own work does
    this.canvasSubs.push(
      this.engine.behaviors.state.isAnimating.pipe(skip(1)).subscribe((animating) => {
        if (!animating) return;
        this._canvas.next(Wake);
        this.notify();
      }),
    );
    const interactivity = this.engine.managers.interactivity;
    if (interactivity) {
      interactivity.lociHighlights.addProvider(this.markProvider);
      interactivity.lociSelects.addProvider(this.markProvider);
    }
    this.canvasSubs.push(this.engine.events.canvas3d.backendChanged.subscribe(() => this._canvas.next(Backend)));
    this.canvasSubs.push(this.engine.events.canvas3d.settingsUpdated.subscribe(() => this._canvas.next(Settings)));
    // a resize (the current value replayed on subscribe skipped, as `followInput`'s: a resize is an occurrence; `from`
    // takes a stand-in's subject too); the context's loss and restore, where the context reports them (a released
    // view's too)
    if (canvas3d.resized)
      this.canvasSubs.push(
        from(canvas3d.resized)
          .pipe(skip(1))
          .subscribe(() => this._canvas.next(Resized)),
      );
    const context = this.engine.canvas3dContext;
    const lost = context?.contextLost?.subscribe(() => this._canvas.next(ContextLost));
    if (lost) this.canvasSubs.push(lost);
    const restored = context?.contextRestored?.subscribe(() => this._canvas.next(ContextRestored));
    if (restored) this.canvasSubs.push(restored);
  }

  /**
   * Forwards the engine's interaction (what its attached canvas reports: hover, click, drag, key) to `to` until
   * `dispose`; the current values the engine's behaviors replay on subscribe are skipped (a click is an occurrence).
   */
  followInput(to: EngineInputSink) {
    if (this.disposed) return;
    const i = this.engine.behaviors.interaction;
    this.subs.push(i.hover.pipe(skip(1)).subscribe((e) => to.hover(e)));
    this.subs.push(i.click.pipe(skip(1)).subscribe((e) => to.click(e)));
    this.subs.push(i.drag.pipe(skip(1)).subscribe((e) => to.drag(e)));
    this.subs.push(i.key.pipe(skip(1)).subscribe((e) => to.key(e)));
  }

  unfollowCanvas() {
    for (const s of this.canvasSubs) s.unsubscribe();
    this.canvasSubs = [];
    const interactivity = this.engine.managers.interactivity;
    interactivity?.lociHighlights.removeProvider(this.markProvider);
    interactivity?.lociSelects.removeProvider(this.markProvider);
  }

  /**
   * Runs engine work, wrapping what it throws (plugin › Errors): a coded error with `code`, the engine's message as
   * detail. Errors the plugin coded itself pass through.
   */
  async run<T>(code: string, work: () => Promise<T> | T, message?: string): Promise<T> {
    try {
      return await work();
    } catch (e) {
      throw wrapEngineError(e, code, message);
    }
  }

  dispose() {
    if (this.disposed) return;
    this.disposed = true;
    for (const s of this.subs) s.unsubscribe();
    this.subs.length = 0;
    this.unfollowCanvas();
    this.listeners.clear();
    this._log.complete();
    this._errors.complete();
    this._canvas.complete();
    this._transitions.complete();
    this._snapshotApplied.complete();
    this._representations.complete();
  }

  private touch(ref: string) {
    this.changed.add(ref);
    if (!this.inUpdate) this.flush();
  }

  private flush() {
    if (this.changed.size === 0 && this.removed.size === 0) return;
    const cells = this.engine.state.data.cells;
    for (const ref of this.changed) {
      const cell = cells.get(ref);
      // (a read stopped is no failure: who stopped it knows)
      if (cell?.status === 'error' && !/^Aborted\b/.test(cell.errorText ?? '')) {
        this._errors.next(
          codedError(
            'struct.engine.cell-failed',
            `'${cell.obj?.label ?? cell.transform.transformer.definition.display.name}' failed`,
            cell.errorText,
          ),
        );
      }
    }
    const change: EngineDataChange = {
      revision: this._data.value.revision + 1,
      changed: [...this.changed],
      removed: [...this.removed],
    };
    this.changed = new Set();
    this.removed = new Set();
    this._data.set(change);
    this.notify();
  }

  private notify() {
    for (const fn of this.listeners) fn();
  }
}
