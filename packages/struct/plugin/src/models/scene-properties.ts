/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The custom-property lifecycle (plugin › Properties): the engine's providers compute or fetch a property; the plugin
// attaches one on demand, keeps a status per structure, cancels, and drops it when the structure goes or changes.

import type { AssetManager } from '@molstar/core/util/assets';
import { derive, KeyedState, type ReadonlyState } from '@molstar/core/reactive';
import { Task } from '@molstar/core/task';
import type { PluginContext } from '@molstar/engine/context';
import type { StructSceneModel } from './scene.js';
import type { PropertiesModel, PropertyStatus, Ref, SceneIssue } from './scene-types.js';
import { stoppedBy } from '../security/stopped-by.js';
import type { PendingWork, SettleSource } from '../engine/settle.js';

const Absent: PropertyStatus = { state: 'absent' };
const Computing: PropertyStatus = { state: 'computing' };
const Ready: PropertyStatus = { state: 'ready' };

interface Attach {
  /** The structure node's version it was attached for. */
  readonly version: number;
  readonly promise: Promise<PropertyStatus>;
  readonly taskId: number;
  /** Ends what it reads, which its task's abort does not (`stoppedBy`). */
  readonly reads: AbortController;
  cancelled: boolean;
}

export class StructPropertiesModel implements PropertiesModel {
  private readonly statuses = new KeyedState<string, PropertyStatus>(sameStatus);
  /** Each attached (or attaching) property's structure version: a new version drops it. */
  private readonly versions = new Map<string, number>();
  private readonly running = new Map<string, Attach>();
  private readonly listeners = new Set<() => void>();
  private readonly unlisten: () => void;
  private disposed = false;

  /** Attaches in flight, for settle (`property`). */
  readonly settleSource: SettleSource = {
    collect: (out: PendingWork[]) => {
      for (const k of this.running.keys()) out.push({ kind: 'property', label: k.replace('\0', ' ') });
    },
    onChange: (fn) => {
      this.listeners.add(fn);
      return () => this.listeners.delete(fn);
    },
  };

  constructor(
    private readonly engine: PluginContext,
    private readonly scene: StructSceneModel,
  ) {
    this.unlisten = scene.roots.listen(() => this.follow());
    this.follow();
  }

  status(structure: Ref, property: string): ReadonlyState<PropertyStatus> {
    return derive(this.statuses.key(key(structure, property)), (s) => s ?? Absent);
  }

  ensure(
    structure: Ref,
    property: string,
    options?: { signal?: AbortSignal; assets?: AssetManager; props?: object },
  ): Promise<PropertyStatus> {
    const k = key(structure, property);
    const node = this.scene.get(structure);
    const signal = options?.signal;
    if (signal?.aborted) return Promise.resolve(this.statuses.get(k) ?? Absent);

    const running = this.running.get(k);
    if (running && node && running.version === node.version)
      return this.withSignal(running, structure, property, signal);
    const current = this.statuses.get(k);
    // given params (v5's per-property params) compute it again with them: the provider's attach keeps equal ones
    const props = options?.props;
    if (!props && current?.state === 'ready' && node && this.versions.get(k) === node.version)
      return Promise.resolve(current);

    const data = node?.kind === 'structure' ? this.scene.structureData(structure) : undefined;
    if (!node || !data)
      return Promise.resolve(this.fail(k, 'struct.properties.no-structure', `No structure '${structure}'`));
    const provider = this.provider(property);
    if (!provider) return Promise.resolve(this.fail(k, 'struct.properties.unknown', `No property '${property}'`));
    if (!provider.isApplicable(data))
      return Promise.resolve(
        this.fail(k, 'struct.properties.not-applicable', `'${provider.label}' does not apply to '${node.label}'`),
      );

    this.versions.set(k, node.version);
    if (!props && provider.get(data).value !== undefined) {
      this.statuses.set(k, Ready);
      return Promise.resolve(Ready);
    }

    this.statuses.set(k, Computing);
    // a fetching provider reads through the run's own assets (judged by its scope); none: the engine's, judged by the
    // lane run's scope, else as `file` (plugin › Security › Origins)
    const reads = new AbortController();
    const assetManager = stoppedBy(options?.assets ?? this.engine.managers.asset, reads.signal);
    const ctx = { assetManager, errorContext: this.engine.errorContext };
    const task = Task.create(`Computing ${provider.label}`, (runtime) =>
      provider.attach({ ...ctx, runtime }, data, props as never, true),
    );
    const attach: Attach = { version: node.version, taskId: task.id, reads, cancelled: false, promise: undefined! };
    (attach as { promise: Promise<PropertyStatus> }).promise = this.engine.runTask(task).then(
      () => this.settle(k, attach, Ready),
      (e) =>
        this.settle(
          k,
          attach,
          Task.isAbort(e)
            ? Absent
            : failed('struct.properties.failed', `'${provider.label}' failed: ${message(e)}`, structure),
        ),
    );
    this.running.set(k, attach);
    this.changed();
    return this.withSignal(attach, structure, property, signal);
  }

  /** Cancels an attach in flight (EC-263): its status goes back to absent. */
  cancel(structure: Ref, property: string): void {
    const k = key(structure, property);
    const attach = this.running.get(k);
    if (!attach) return;
    attach.cancelled = true;
    this.running.delete(k);
    this.versions.delete(k);
    this.statuses.set(k, Absent);
    this.engine.managers.task.requestAbort(attach.taskId, 'Cancelled');
    attach.reads.abort();
    this.changed();
  }

  dispose() {
    if (this.disposed) return;
    this.disposed = true;
    this.unlisten();
    for (const k of [...this.running.keys()]) {
      const [structure, property] = k.split('\0');
      this.cancel(structure, property);
    }
    this.listeners.clear();
  }

  private provider(id: string) {
    try {
      return this.engine.customStructureProperties.get(id);
    } catch {
      return undefined;
    }
  }

  private withSignal(attach: Attach, structure: Ref, property: string, signal?: AbortSignal) {
    if (!signal) return attach.promise;
    const onAbort = () => this.cancel(structure, property);
    signal.addEventListener('abort', onAbort, { once: true });
    return attach.promise.finally(() => signal.removeEventListener('abort', onAbort));
  }

  private settle(k: string, attach: Attach, status: PropertyStatus): PropertyStatus {
    if (attach.cancelled) return Absent;
    this.running.delete(k);
    if (status.state !== 'ready') this.versions.delete(k);
    this.statuses.set(k, status);
    this.changed();
    return status;
  }

  private fail(k: string, code: SceneIssue['code'], text: string): PropertyStatus {
    const status = failed(code, text, k.split('\0')[0]);
    this.statuses.set(k, status);
    return status;
  }

  /**
   * A structure gone drops its properties; a structure changed (a switch, a new object) drops them and attaches again
   * those that were on or attaching (their consumers still want them). Attaching to a new one is
   * `scene.behavior.properties-on-load`'s.
   */
  private follow() {
    if (this.disposed) return;
    const roots = this.scene.roots.value;
    const live = new Map<Ref, number>();
    for (const n of roots) if (n.kind === 'structure') live.set(n.id, n.version);
    for (const [k, version] of [...this.versions]) {
      const [structure, property] = k.split('\0');
      const now = live.get(structure);
      if (now === version) continue;
      const wasOn = this.statuses.get(k)?.state !== 'absent';
      this.cancel(structure, property);
      this.versions.delete(k);
      this.statuses.delete(k);
      if (now !== undefined && wasOn) void this.ensure(structure, property);
    }
    for (const k of [...this.statuses.values.keys()]) {
      if (!live.has(k.split('\0')[0]) && !this.versions.has(k)) this.statuses.delete(k);
    }
  }

  private changed() {
    for (const fn of this.listeners) fn();
  }
}

function key(structure: Ref, property: string) {
  return `${structure}\0${property}`;
}

function failed(code: SceneIssue['code'], text: string, source: string): PropertyStatus {
  return { state: 'failed', issue: { code, severity: 'error', message: text, source } };
}

function message(e: unknown) {
  return e instanceof Error ? e.message : String(e);
}

function sameStatus(a: PropertyStatus, b: PropertyStatus) {
  if (a === b) return true;
  if (a.state !== b.state) return false;
  if (a.state === 'computing') return a.progress === (b as typeof a).progress;
  if (a.state === 'failed') return a.issue.message === (b as typeof a).issue.message;
  return true;
}
