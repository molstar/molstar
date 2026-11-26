/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Who a density stream reads as (plugin › Volumes › Streaming): the origin that set it up (the run that turned it on),
// bound to its server's entry locations on the read seam (`bindScope`), never whichever run holds the lane when the
// behavior queries. Kept by the stream's info cell: its removal (off, an undo, its structure removed) unbinds it; the
// cell back (a redo) binds it again. A query in flight or queued at removal is the engine's to drop (an engine change
// the plugin does not make).

import type { PluginContext } from '@molstar/plugin/context';
import type { EngineDataChange } from '../../engine/bridge.js';
import type { Ref } from '../../models/scene-types.js';
import type { PolicyAssetManager } from '../../security/assets.js';
import type { ReadScope } from '../../security/policy.js';

interface Stream {
  readonly scope: ReadScope;
  readonly prefixes: readonly string[];
  unbind?: () => void;
}

export class StreamingScopes {
  readonly #streams = new Map<Ref, Stream>();

  constructor(
    private readonly engine: PluginContext,
    private readonly assets: () => PolicyAssetManager | undefined,
  ) {}

  /** Binds `prefixes` to `scope`; returns the removal. */
  bind(prefixes: readonly string[], scope: ReadScope): () => void {
    const assets = this.assets();
    if (!assets) return () => {};
    const offs = prefixes.map((p) => assets.bindScope(p, scope));
    return () => {
      for (const off of offs) off();
    };
  }

  /** The stream of info cell `ref`: its reads bound to `scope` while the cell is there. */
  adopt(ref: Ref, prefixes: readonly string[], scope: ReadScope) {
    this.#streams.get(ref)?.unbind?.();
    const stream: Stream = { scope, prefixes };
    stream.unbind = this.bind(prefixes, scope);
    this.#streams.set(ref, stream);
  }

  /** Unbinds a stream's reads now (off, before its cells go); bound again if its cell comes back. */
  end(ref: Ref) {
    const s = this.#streams.get(ref);
    if (s?.unbind) {
      s.unbind();
      s.unbind = undefined;
    }
  }

  /** The origin a stream reads as, for a run that changes it. */
  scopeOf(ref: Ref): ReadScope | undefined {
    return this.#streams.get(ref)?.scope;
  }

  /** An engine update: a stream's cell gone unbinds it, back binds it again. */
  update(change: EngineDataChange) {
    if (!this.#streams.size) return;
    for (const ref of change.removed) this.end(ref);
    for (const ref of change.changed) {
      const s = this.#streams.get(ref);
      if (s && !s.unbind && this.engine.state.data.cells.has(ref)) s.unbind = this.bind(s.prefixes, s.scope);
    }
  }

  dispose() {
    for (const s of this.#streams.values()) s.unbind?.();
    this.#streams.clear();
  }
}
