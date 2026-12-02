/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What Scene's inspector draws of a particle node (viewer › Particles › Inspector): a list's or a cell's own section,
// from the particle inspectors' chunk, loaded at the first open. A representation's is Scene's `NodeInspector`.

import { derive, State } from '@molstar/core/reactive';
import { type Child, Show } from '@molstar/ui/dom';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { NodeInspector } from '../scene/scene-inspector.js';

type Run = (id: string, args?: object, options?: { gesture?: string }) => Promise<StructResult>;

const loadParticleViews = () => import('./particle-view.js');
type ParticleViews = Awaited<ReturnType<typeof loadParticleViews>>;

/** What the chunk draws, once it is loaded (made in the region's scope: an element after an await has none). */
function LazyParticles(props: { draw(v: ParticleViews): Child }) {
  const loaded = new State<ParticleViews | undefined>(undefined);
  void loadParticleViews().then((v) => loaded.set(v));
  return <Show when={loaded}>{(v) => props.draw(v)}</Show>;
}

/** A particle list's or a cell's own section in its inspector; none for another node. */
export function ParticleSection(props: { i: NodeInspector; plugin: StructPlugin; run: Run }): Child {
  const { i } = props;
  const n = i.node.value;
  const host = { plugin: props.plugin, run: props.run };
  if (n.kind === 'particles') {
    return <LazyParticles draw={(v) => <v.ParticleListBody host={host} id={n.id} run={props.run} />} />;
  }
  if (n.kind === 'particles-cell' && n.parent) {
    const values = derive(i.values, (v) => {
      const p = v as { cellColor?: number; alpha?: number } | undefined;
      return { color: p?.cellColor ?? 0xffa500, opacity: p?.alpha ?? 1 };
    });
    return <LazyParticles draw={(v) => <v.ParticleCellBody host={host} list={n.parent!} values={values} />} />;
  }
  return null;
}
