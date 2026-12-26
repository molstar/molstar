/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What Scene's view draws of its volume rows (viewer › Volume): a row's color mark, a volume's, a representation's or
// a channel's own section in its inspector, and a Density's inspector, the last three from the volume inspectors'
// chunk, loaded at the first open.

import { derive } from '@molstar/core/reactive';
import { PinnedHeader } from '@molstar/ui/components/view/pinned-header';
import { LazyPart } from '@molstar/ui/components/content/lazy-part';
import { ColorButton } from '@molstar/ui/components/swatches/color-button';
import { type Child, For, Show } from '@molstar/ui/dom';
import { LoadOnce } from '@molstar/ui/load-once';
import type { StructResult } from '@molstar/struct-plugin';
import type { NodeInspector } from './scene-inspector.js';
import { RowHeader } from './scene-header.js';
import type { SceneRow } from './scene-row.js';
import type { SceneTreeModel } from './scene-tree.js';
import { densityKey, densityOf } from '../volume/volume-words.js';
import type { EditRunOptions } from '../run-options.js';

export { VolumeTypeIcons } from '../volume/volume-words.js';

type Run = (id: string, args?: object, options?: EditRunOptions) => Promise<StructResult>;

/** The volume inspectors' chunk (viewer › Volume › Inspector): once in, every later draw has it at once. */
const VolumeCode = new LoadOnce(() => import('../volume/volume-view.js'));
type VolumeViews = Awaited<ReturnType<(typeof VolumeCode)['load']>>;

const LazyVolume = (props: { draw(v: VolumeViews): Child }) => (
  <LazyPart code={VolumeCode} what="The volume’s settings">
    {(v) => props.draw(v)}
  </LazyPart>
);

/**
 * A row's color, set where it stands (a volume or particle representation's uniform color, a channel's): ui's
 * `ColorButton`, a pick one step; the row is not picked. None for a color by a theme.
 */
export function RowColor(props: { tree: SceneTreeModel; row: SceneRow }) {
  const { tree, row } = props;
  const color = tree.color(row);
  if (!color) return null;
  return (
    <Show when={derive(color, (c) => c !== undefined)}>
      {() => {
        const field = tree.colorField(row);
        return field ? <ColorButton label={derive(tree.label(row), (l) => `Color of ${l}`)} {...field} /> : null;
      }}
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
    if (!structure) return null;
    const open = () => tree.pickNode(densityKey(structure));
    return (
      <LazyVolume draw={(v) => <v.ChannelView structure={structure} id={n.id} rows={density} openDensity={open} />} />
    );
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
            const structure = densityOf(p)!;
            const row: SceneRow = tree.rowOf(p) ?? { type: 'density', key: p, level: 1, expandable: false, structure };
            const rows = tree.volumes.density!;
            return (
              <PinnedHeader header={<RowHeader tree={tree} row={row} said={rows.why(structure)} />}>
                <LazyVolume draw={(v) => <v.DensityBody structure={structure} rows={rows} />} />
              </PinnedHeader>
            );
          }}
        </For>
      )}
    </Show>
  );
}
