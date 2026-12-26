/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// ANVIL's Scene other row, loaded (the package's `_spec`, Viewer part): the stub's switch, its line the thickness
// ("30.2 Å thick"), its node the membrane's (whose whole form the inspector draws); the body: "Fit…" (ANVIL's settings
// as `anvil.fit`'s form in the command menu), "Select embedded residues" and how it was placed.
// Written with the JSX runtime's `jsx` (a `.ts` module: the package's `./*` export maps `.ts` files only).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { domView } from '@molstar/ui/dom';
import { jsx } from '@molstar/ui/dom/jsx-runtime';
import { ViewToolbar } from '@molstar/ui/components/view/blocks';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { SceneOtherRowContext, SceneOtherRowOn, SceneOtherRowPart } from '@molstar/struct-viewer';
import { MembraneRowDecl } from '../struct-viewer.js';
import { AnvilCommandIds as Ids, AnvilId, type MembraneModel, type MembraneRow } from './types.js';

/** The plugin part's model (the viewer part loads after it). */
function modelOf(plugin: StructPlugin): MembraneModel {
  const m = (plugin.models.ext[AnvilId] as { membrane?: MembraneModel } | undefined)?.membrane;
  if (!m) throw new Error('ANVIL is not loaded');
  return m;
}

/** The row's line: the thickness, after Off once placed and hidden; else what showing it does. */
export function rowLine(r: MembraneRow): string {
  const thick = r.thickness !== undefined ? `${r.thickness} Å thick` : undefined;
  if (r.shown) return thick ?? 'Shown';
  return thick ? `Off · ${thick}` : MembraneRowDecl.about;
}

/** The row's body, under the membrane's form in the inspector. */
const Body = domView<SceneOtherRowContext>(({ ctx }) => {
  const structure = ctx.structure;
  const row = modelOf(ctx.plugin).row(structure);
  const fit = () =>
    void ctx.viewer.run('view.open-commands', { command: Ids.fit, values: { structure, ...row.value.settings } });
  return jsx('div', {
    'data-anvil': '',
    class: 'msui-block',
    children: [
      jsx(ViewToolbar, {
        label: 'Membrane',
        children: [
          jsx(Button, { size: 'sm', onClick: fit, children: 'Fit…' }),
          jsx(Button, {
            size: 'sm',
            onClick: () => void ctx.viewer.run(Ids.selectEmbedded, { structure }),
            children: 'Select embedded residues',
          }),
        ],
      }),
      jsx('p', {
        class: 'msui-muted',
        'data-anvil-note': '',
        children: 'Computed here with ANVIL, from the residues’ hydrophobicity and exposure.',
      }),
    ],
  });
});

const rowOf = (on: SceneOtherRowOn) => modelOf(on.plugin).row(on.structure);

/** One derived state a plugin, structure and kind: a view asking again follows the same state (no re-derivation). */
const Derived = new WeakMap<object, Map<string, ReadonlyState<unknown>>>();
function once<T>(on: SceneOtherRowOn, kind: string, make: () => ReadonlyState<T>): ReadonlyState<T> {
  let m = Derived.get(on.plugin);
  if (!m) Derived.set(on.plugin, (m = new Map()));
  const key = `${kind}\0${on.structure}`;
  let s = m.get(key) as ReadonlyState<T> | undefined;
  if (!s) m.set(key, (s = make()));
  return s;
}

/** The Scene other row (viewer › Places, Scene other row). */
export const MembraneOtherRow: SceneOtherRowPart = {
  ...MembraneRowDecl,
  // what the facts do not tell (a coarse model): the row's reason, never a row that vanishes under the person's hand
  unavailable: (on) =>
    once(on, 'unavailable', () =>
      derive(modelOf(on.plugin).applies(on.structure), (applies) =>
        applies ? undefined : 'ANVIL places a membrane around atomic protein chains; this model is not atomic',
      ),
    ),
  line: (on) => once(on, 'line', () => derive(rowOf(on), rowLine)),
  eye: { ...MembraneRowDecl.eye, shown: (on) => once(on, 'shown', () => derive(rowOf(on), (r) => r.shown)) },
  node: (on) => once(on, 'node', () => derive(rowOf(on), (r) => r.node)),
  remove: { command: Ids.remove, made: (on) => once(on, 'made', () => derive(rowOf(on), (r) => !!r.node)) },
  view: Body,
};

/** ANVIL's viewer part, loaded: what the stub (`AnvilViews`) declares. */
export const AnvilViewsLoaded = { id: AnvilId, places: [MembraneOtherRow] };
