/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Model Archive's Scene other row, loaded (the package's `_spec`, Viewer part; viewer › Places, Scene other row): "PAE"
// with its line ("149 residues · 2 chains", "Not loaded · AlphaFold DB", "Fetching from AlphaFold DB…"), Open
// (`pae.show`: fetch, then open the pane), the primary action "Fetch PAE (AlphaFold DB)" before a fetch and "Open the
// PAE plot" after, both disabled with the policy's reason when it refuses the read; the body: what the PAE is and where
// it comes from, busy, the failure naming the service with Retry (EC-223).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { domView, Match, Switch } from '@molstar/ui/dom';
import { ViewEmpty, ViewError } from '@molstar/ui/shell/view-frame';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { SceneOtherRowContext, SceneOtherRowOn, SceneOtherRowPart } from '@molstar/struct-viewer';
import {
  ModelArchiveId,
  PaeCommandIds as Ids,
  type PaeModel,
  type PaeRow,
  PaePlaceIds,
  paeModelOf,
  rowLine,
} from './types.js';

/** The plugin part's model (the viewer part loads after it). */
export function modelOf(plugin: StructPlugin): PaeModel {
  const m = paeModelOf(plugin.models);
  if (!m) throw new Error('Model Archive is not loaded');
  return m;
}

type Phase = 'has' | 'before' | 'fetching' | 'error';
const phaseOf = (r: PaeRow): Phase => (r.fetching ? 'fetching' : r.has ? 'has' : r.error ? 'error' : 'before');

/** The primary action's label: a fetch first, then the plot. */
export const openLabel = (r: PaeRow) => (r.has ? 'Open the PAE plot' : `Fetch PAE (${r.service ?? 'AlphaFold DB'})`);

/** The row's body, in the inspector's fold while the row is picked. */
const Body = domView<SceneOtherRowContext>(({ ctx }) => {
  const structure = ctx.structure;
  const row = modelOf(ctx.plugin).row(structure);
  const is = (p: Phase) => derive(row, (r) => phaseOf(r) === p);
  const fetch = (text: string) => (
    <Button
      size="sm"
      disabled={derive(row, (r) => r.refused !== undefined)}
      title={derive(row, (r) => r.refused)}
      onClick={() => void ctx.viewer.run(Ids.fetch, { structure })}
    >
      {text}
    </Button>
  );
  const service = row.value.service ?? 'the service';
  return (
    <div data-model-archive-pae="">
      <Switch>
        <Match when={is('before')}>
          {() => (
            <ViewEmpty action={fetch('Fetch')}>
              {derive(row, (r) =>
                r.refused
                  ? r.refused
                  : `The predicted aligned error comes from ${service}: fetch it, or open the plot.`,
              )}
            </ViewEmpty>
          )}
        </Match>
        <Match when={is('fetching')}>{() => <ViewEmpty>{`Fetching the PAE from ${service}…`}</ViewEmpty>}</Match>
        <Match when={is('error')}>
          {() => <ViewError action={fetch('Retry')}>{derive(row, (r) => r.error ?? '')}</ViewError>}
        </Match>
        <Match when={is('has')}>
          {() => <ViewEmpty>{derive(row, (r) => [rowLine(r), r.note].filter(Boolean).join('. '))}</ViewEmpty>}
        </Match>
      </Switch>
    </div>
  );
});

/** One derived state a plugin, structure and kind: a view asking again follows the same state. */
const Derived = new WeakMap<object, Map<string, ReadonlyState<unknown>>>();
function once<T>(on: SceneOtherRowOn, kind: string, make: () => ReadonlyState<T>): ReadonlyState<T> {
  let m = Derived.get(on.plugin);
  if (!m) Derived.set(on.plugin, (m = new Map()));
  const key = `${kind}\0${on.structure}`;
  let s = m.get(key) as ReadonlyState<T> | undefined;
  if (!s) m.set(key, (s = make()));
  return s;
}
const rowOf = (on: SceneOtherRowOn) => modelOf(on.plugin).row(on.structure);

/** The Scene other row (viewer › Places, Scene other row). */
export const PaeOtherRow: SceneOtherRowPart = {
  place: 'scene-other-row',
  id: PaePlaceIds.row,
  label: 'PAE',
  icon: 'layout-grid',
  when: (on) => modelOf(on.plugin).applies(on.structure),
  line: (on) => once(on, 'line', () => derive(rowOf(on), rowLine)),
  opens: {
    command: Ids.show,
    title: 'Open the PAE plot',
    label: (on) => once(on, 'label', () => derive(rowOf(on), openLabel)),
    refused: (on) => once(on, 'refused', () => derive(rowOf(on), (r) => (r.has ? undefined : r.refused))),
  },
  view: Body,
};

/** Model Archive's viewer part, loaded: what the stub (`ModelArchiveViews`) declares as rows. */
export const ModelArchiveViewsLoaded = { id: ModelArchiveId, places: [PaeOtherRow] };
