/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Who a density stream reads as (plugin › Volumes › Streaming): the origin that set it up (the run that turned it on),
// bound to its server's entry locations on the read seam (`bindScope`), never whichever run holds the lane when the
// behavior queries. Kept by the stream's info cell: its removal (off, an undo, its structure removed) unbinds it; the
// same cell back (a redo, a step that was listed with it) binds it again before it reads. A cell a file says under its
// ref is not the stream: the binding holds for the stream's own params only, asked at each read, before the file's cell
// has read anything. What it reads is recorded for its cells' params (Security › Reads again).

import type { StateObjectCell } from '@molstar/core/state';
import { Asset } from '@molstar/core/util/assets';
import type { PluginContext } from '@molstar/engine/context';
import type { VolumeStreaming } from '@molstar/engine/behavior/dynamic/volume-streaming/behavior';
import type { EngineDataChange } from '../../engine/bridge.js';
import type { Ref } from '../../models/scene-types.js';
import type { ReadScope } from '../../security/policy.js';
import type { SecurityPart } from '../security/index.js';

interface Stream {
  readonly scope: ReadScope;
  readonly prefixes: readonly string[];
  /** The info cell's params, each time it was the stream's own: a cell a file says under this ref is another's. */
  readonly params: WeakSet<object>;
  unbind?: () => void;
}

type Security = Pick<SecurityPart, 'assets' | 'grants'>;

export class StreamingScopes {
  readonly #streams = new Map<Ref, Stream>();
  readonly #subs: readonly { unsubscribe(): void }[];

  constructor(
    private readonly engine: PluginContext,
    private readonly security: () => Security | undefined,
    /** The scope of the run in flight. */
    private readonly run: () => ReadScope | undefined,
  ) {
    const { cell, changed } = engine.state.data.events;
    this.#subs = [
      // a cell back is evaluated right after it is made: bound here, not with the change that ends it
      cell.created.subscribe(({ ref, cell }) => this.#rebind(ref, cell)),
      // whose the params are is told while who says them is there: the bridge tells a change after its run
      changed.subscribe(() => {
        for (const [ref, s] of this.#streams) if (s.unbind && !this.#isOwn(ref, s)) this.end(ref);
      }),
    ];
  }

  /** Whether the info cell is the stream's: its params known, or a run's edit of them (an open is its file's). */
  #isOwn(ref: Ref, s: Stream): boolean {
    const { transforms } = this.engine.state.data.tree;
    const transform = transforms.has(ref) ? transforms.get(ref) : undefined;
    const params = transform?.params as object | undefined;
    // (gone: `update` unbinds it)
    if (!transform || !params || s.params.has(params)) return true;
    const kept = this.security()?.grants.keptOf(transform.version);
    const origin = this.run()?.origin;
    if (kept ? !s.params.has(kept) : !origin || origin === 'file') return false;
    s.params.add(params);
    return true;
  }

  /** Binds `prefixes` to `scope`, for as long as it `holds`; returns the removal. */
  bind(prefixes: readonly string[], scope: ReadScope, holds?: () => boolean): () => void {
    const assets = this.security()?.assets;
    if (!assets) return () => {};
    const offs = prefixes.map((p) => assets.bindScope(p, scope, holds));
    return () => {
      for (const off of offs) off();
    };
  }

  /** The stream of info cell `ref`: its reads bound to `scope` while the cell is there; each prefix its header too. */
  adopt(ref: Ref, prefixes: readonly string[], scope: ReadScope) {
    this.#streams.get(ref)?.unbind?.();
    const stream: Stream = { scope, prefixes, params: new WeakSet() };
    const params = this.engine.state.data.cells.get(ref)?.transform.params as object | undefined;
    if (params) stream.params.add(params);
    stream.unbind = this.bind(prefixes, scope, () => this.#isOwn(ref, stream));
    this.#streams.set(ref, stream);
    this.record(ref);
  }

  /** What the stream reads now, recorded for the params that say it: its headers and its region. */
  record(ref: Ref) {
    const s = this.#streams.get(ref);
    const { cells, tree } = this.engine.state.data;
    const params = cells.get(ref)?.transform.params as object | undefined;
    const grants = this.security()?.grants;
    if (!s?.unbind || !params || !grants || !this.#isOwn(ref, s)) return;
    for (const header of s.prefixes) grants.record(params, Asset.Url(header), s.scope);
    tree.children.get(ref)?.forEach((child) => {
      const cell = cells.get(child);
      const region = (cell?.obj?.data as VolumeStreaming.Behavior | undefined)?.region;
      if (region && cell?.transform.params) grants.record(cell.transform.params as object, Asset.Url(region), s.scope);
    });
  }

  /** Unbinds a stream's reads now (off, before its cells go); bound again if its cell comes back. */
  end(ref: Ref) {
    const s = this.#streams.get(ref);
    if (s?.unbind) {
      s.unbind();
      s.unbind = undefined;
    }
  }

  /** The origin a stream reads as; none while it is bound to nobody. */
  scopeOf(ref: Ref): ReadScope | undefined {
    const s = this.#streams.get(ref);
    return s?.unbind && s.scope;
  }

  #rebind(ref: Ref, { transform }: StateObjectCell) {
    const s = this.#streams.get(ref);
    const params = transform.params as object | undefined;
    if (!s || s.unbind || !params) return;
    const kept = this.security()?.grants.keptOf(transform.version);
    if (!s.params.has(params) && !(kept && s.params.has(kept))) return;
    s.params.add(params);
    s.unbind = this.bind(s.prefixes, s.scope, () => this.#isOwn(ref, s));
  }

  /** An engine update: a stream's cell gone unbinds it; what the others read is recorded. */
  update(change: EngineDataChange) {
    if (!this.#streams.size) return;
    const { cells } = this.engine.state.data;
    for (const ref of change.removed) if (!cells.has(ref)) this.end(ref);
    for (const ref of this.#streams.keys()) this.record(ref);
  }

  dispose() {
    for (const sub of this.#subs) sub.unsubscribe();
    for (const s of this.#streams.values()) s.unbind?.();
    this.#streams.clear();
  }
}
