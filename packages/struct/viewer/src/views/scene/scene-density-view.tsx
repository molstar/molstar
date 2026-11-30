/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What Scene's view draws of its volume rows (viewer › Volume): a row's color mark, a volume's, a representation's or
// a channel's own section in its inspector, and a Density's inspector, the last three from the volume inspectors'
// chunk, loaded at the first open.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ColorTile } from '@molstar/ui/components/swatches/swatches';
import { type Child, For, Show } from '@molstar/ui/dom';
import type { StructResult } from '@molstar/struct-plugin';
import type { NodeInspector } from './scene-inspector.js';
import type { SceneTreeModel } from './scene-tree.js';
import { densityKey, densityOf } from '../volume/volume-words.js';

export { VolumeTypeIcons } from '../volume/volume-words.js';

type Run = (id: string, args?: object, options?: { gesture?: string }) => Promise<StructResult>;

/** The volume inspectors' chunk (viewer › Volume › Inspector). */
const loadVolumeViews = () => import('../volume/volume-view.js');
type VolumeViews = Awaited<ReturnType<typeof loadVolumeViews>>;

/** The chunk once loaded: read synchronously by every later draw (viewer › Scene › Inspector: no empty frame). */
let volumeViews: VolumeViews | undefined;

/**
 * What the chunk draws, once it is loaded (made in the region's scope: an element after an await has none); at once
 * when it is.
 */
function LazyVolume(props: { draw(v: VolumeViews): Child }) {
  const loaded = new State<VolumeViews | undefined>(volumeViews);
  if (!volumeViews)
    void loadVolumeViews().then((v) => {
      volumeViews = v;
      loaded.set(v);
    });
  return <Show when={loaded}>{(v) => props.draw(v)}</Show>;
}

/** A row's color mark (a volume representation's, a channel's), on the trailing column. */
export function RowColor(props: { color?: ReadonlyState<string | undefined>; label: ReadonlyState<string> }) {
  if (!props.color) return null;
  return (
    <Show when={props.color}>
      {(c) => <ColorTile colors={[c]} label={derive(props.label, (l) => `Color of ${l}`)} />}
    </Show>
  );
}

/** A volume's own section in its inspector: a representation's plane, level or curve; a map's facts; a channel's source. */
export function VolumeSection(props: { i: NodeInspector; tree: SceneTreeModel; run: Run }): Child {
  const { i, tree } = props;
  const n = i.node.value;
  const volumes = tree.volumes;
  if (n.kind === 'volume-representation' && volumes.rows) {
    const rows = volumes.rows;
    return <LazyVolume draw={(v) => <v.VolumeReprBody i={i} rows={rows} run={props.run} />} />;
  }
  if (n.kind === 'volume' && volumes.rows) {
    const rows = volumes.rows;
    return <LazyVolume draw={(v) => <v.VolumeFacts id={n.id} rows={rows} />} />;
  }
  if (n.kind === 'density-channel' && volumes.density) {
    const density = volumes.density;
    const structure = tree.host.plugin.models.scene.structureOf(n.id);
    const open = () => structure && tree.pickNode(densityKey(structure));
    return <LazyVolume draw={(v) => <v.ChannelFacts structure={structure} rows={density} openDensity={open} />} />;
  }
  return null;
}

/** The inspector of a picked Density row, else `fallback`'s; one view a picked key (another structure's is another). */
export function DensityOr(props: { tree: SceneTreeModel; fallback(): Child }) {
  const { tree } = props;
  const picked = derive(tree.picked, (p) => (densityOf(p) !== undefined && tree.volumes.density ? p : undefined));
  return (
    <Show when={picked} fallback={props.fallback}>
      {() => (
        <For each={derive(picked, (p) => (p ? [p] : []))} by={(p) => p}>
          {(p) => {
            const density = tree.volumes.density!;
            return <LazyVolume draw={(v) => <v.DensityView structure={densityOf(p)!} rows={density} />} />;
          }}
        </For>
      )}
    </Show>
  );
}
