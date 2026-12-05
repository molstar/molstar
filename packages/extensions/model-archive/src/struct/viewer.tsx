/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Model Archive's Scene other row, loaded (the package's `_spec`, Viewer part; viewer › Places, Scene other row): "PAE"
// with its line ("149 residues · 2 chains", "Not loaded · AlphaFold DB", "Fetching from AlphaFold DB…"), Open
// (`pae.show`: fetch, then open the pane), the primary action "Fetch PAE (AlphaFold DB)" before a fetch and "Open the
// PAE plot" after, both disabled with the policy's reason when it refuses the read; the body explains, never acts: where
// the PAE comes from and the host, busy, the failure naming the service (EC-223), then the highest error and the note;
// the compact body under the row in the tree: the line whole and the primary action as a button.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { domView, Show } from '@molstar/ui/dom';
import { ViewEmpty, ViewError } from '@molstar/ui/shell/view-frame';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { SceneOtherRowContext, SceneOtherRowOn, SceneOtherRowPart } from '@molstar/struct-viewer';
import { paeWhen } from '../struct-viewer.js';
import { PaeGlyph } from './glyph.js';
import { ModelArchiveId, PaeCommandIds as Ids, type PaeModel, type PaeRow, PaePlaceIds, paeModelOf } from './types.js';

/** The plugin part's model (the viewer part loads after it). */
export function modelOf(plugin: StructPlugin): PaeModel {
  const m = paeModelOf(plugin.models);
  if (!m) throw new Error('Model Archive is not loaded');
  return m;
}

/** The service as a person reads it: an associated file's names its host (its address is the file's). */
export const serviceName = (r: PaeRow) =>
  r.service === 'Model Archive' && r.host ? `Model Archive (${r.host})` : (r.service ?? 'the service');

/** The row's line: "149 residues · 2 chains", "Fetching from AlphaFold DB…", "Not loaded · AlphaFold DB". */
export function rowLine(r: PaeRow): string {
  if (r.fetching) return `Fetching from ${serviceName(r)}…`;
  if (r.has && r.size) {
    const { residues, chains } = r.size;
    return `${residues} residue${residues === 1 ? '' : 's'} · ${chains} chain${chains === 1 ? '' : 's'}`;
  }
  if (r.error) return `${r.service ?? 'The service'} failed`;
  return r.service ? `Not loaded · ${serviceName(r)}` : 'Not loaded';
}

/** The primary action's label: a fetch first, then the plot. */
export const openLabel = (r: PaeRow) => (r.has ? 'Open the PAE plot' : `Fetch PAE (${serviceName(r)})`);

/** Where a fetch reads, with the host it contacts: "AlphaFold DB (alphafold.ebi.ac.uk)". */
export const whereFrom = (r: PaeRow) =>
  r.service === 'AlphaFold DB' && r.host ? `AlphaFold DB (${r.host})` : serviceName(r);

/**
 * The row's body, in the inspector's fold while the row is picked: it explains, the primary action acts (one action:
 * no button here). Before a fetch where the PAE comes from (or the policy's reason), busy, the failure, then what the
 * row's line does not say: the highest error, the note.
 */
export function bodyText(r: PaeRow): string {
  if (r.fetching) return `Fetching the PAE from ${serviceName(r)}…`;
  if (r.has) {
    const max = r.max !== undefined ? `Expected position errors up to ${r.max.toFixed(1)} Å.` : '';
    return [max, 'The plot compares two ranges: drag a box over it.', r.note].filter(Boolean).join(' ');
  }
  if (r.error) return r.error;
  if (r.refused) return r.refused;
  return `This model's predicted aligned error is fetched from ${whereFrom(r)}.`;
}

const Body = domView<SceneOtherRowContext>(({ ctx }) => {
  const row = modelOf(ctx.plugin).row(ctx.structure);
  const failed = derive(row, (r) => !r.fetching && !r.has && !!r.error);
  const text = derive(row, bodyText);
  return (
    <div data-model-archive-pae="">
      <Show when={failed} fallback={() => <ViewEmpty>{text}</ViewEmpty>}>
        {() => <ViewError>{text}</ViewError>}
      </Show>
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

/**
 * The row's compact body, under its row in the tree (viewer › Scene › Other rows): the action alone, "Fetch PAE" before
 * a fetch, "Open the PAE plot" after (`pae.show`), disabled with the policy's reason as its tip; busy while fetching.
 * The source is named once, on the row's line ("Not loaded · AlphaFold DB").
 */
const Compact = domView<SceneOtherRowContext>(({ ctx }) => {
  const structure = ctx.structure;
  const row = modelOf(ctx.plugin).row(structure);
  const refused = derive(row, (r) => (r.has ? undefined : r.refused));
  return (
    <div data-model-archive-pae-compact="" style="display: flex; align-items: center; gap: 4px; min-width: 0; flex: 1;">
      <Button
        size="xs"
        variant="ghost"
        disabled={derive([row, refused], (r, why) => r.fetching || why !== undefined)}
        title={derive([row, refused], (r, why) => why ?? openLabel(r))}
        onClick={() => void ctx.viewer.run(Ids.show, { structure })}
      >
        {derive(row, (r) => (r.has ? 'Open the PAE plot' : 'Fetch PAE'))}
      </Button>
    </div>
  );
});

/** The Scene other row (viewer › Places, Scene other row). */
export const PaeOtherRow: SceneOtherRowPart = {
  place: 'scene-other-row',
  id: PaePlaceIds.row,
  label: 'PAE',
  icon: PaeGlyph,
  // the stub's `when` (never offered for what is cheaply known not to have one); what the loaded part knows is
  // `unavailable`: the row stays, muted with its reason
  when: paeWhen,
  unavailable: (on) =>
    once(on, 'unavailable', () =>
      derive(modelOf(on.plugin).applies(on.structure), (a) =>
        a ? undefined : 'This model has no PAE: it neither carries one nor names a service that has it',
      ),
    ),
  line: (on) => once(on, 'line', () => derive(rowOf(on), rowLine)),
  opens: {
    command: Ids.show,
    title: 'Open the PAE plot',
    label: (on) => once(on, 'label', () => derive(rowOf(on), openLabel)),
    refused: (on) => once(on, 'refused', () => derive(rowOf(on), (r) => (r.has ? undefined : r.refused))),
  },
  view: Body,
  compact: Compact,
};

/** Model Archive's viewer part, loaded: what the stub (`ModelArchiveViews`) declares as rows. */
export const ModelArchiveViewsLoaded = { id: ModelArchiveId, places: [PaeOtherRow] };
