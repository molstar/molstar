/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Assembly symmetry's Scene other row, loaded (the package's `_spec`, Viewer part): the stub's switch, its node the
// axes' (whose whole form the inspector draws); the body: the Symmetry select only when there is more than one (C1 left
// out) and Color by cluster, each a key's edit (`assembly-symmetry.set`).
// Written with the JSX runtime's `jsx` (a `.ts` module: the package's `./*` export maps `.ts` files only).

import type { TxSpec } from '@molstar/ui/commands/transactions';
import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { FormGroup, Row } from '@molstar/ui/components/field/row';
import { Select } from '@molstar/ui/components/select/select';
import { domView, Show } from '@molstar/ui/dom';
import { jsx } from '@molstar/ui/dom/jsx-runtime';
import { SwitchRow } from '@molstar/ui/components/view/switch-row';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { SceneOtherRowContext, SceneOtherRowOn, SceneOtherRowPart } from '@molstar/struct-viewer';
import {
  type AssemblySymmetryModel,
  AssemblySymmetryCommandIds as Ids,
  AssemblySymmetryId,
  type SymmetryRow,
} from './types.js';
import { hasAxes, SymmetryRowDecl } from '../struct-viewer.js';
import { rowLine } from './labels.js';

/** The plugin part's model (the viewer part loads after it). */
function modelOf(plugin: StructPlugin): AssemblySymmetryModel {
  const m = (plugin.models.ext[AssemblySymmetryId] as { symmetry?: AssemblySymmetryModel } | undefined)?.symmetry;
  if (!m) throw new Error('Assembly symmetry is not loaded');
  return m;
}

const listed = (r: SymmetryRow) => (r.symmetries ?? []).filter((s) => s.symbol !== 'C1');

/** The chosen symmetry (a select of those with axes, C1 left out) and the coloring by its clusters. */
const Body = domView<SceneOtherRowContext>(({ ctx }) => {
  const structure = ctx.structure;
  const row = modelOf(ctx.plugin).row(structure);
  const { transactions } = ctx.plugin.commands;
  const symmetry: TxSpec<string> = {
    key: `symmetry:${structure}/chosen`,
    // none chosen yet: the first with axes, what `show` and `set` pick
    read: derive(row, (r) => String(r.chosen ?? listed(r)[0]?.index ?? '')),
    label: 'Symmetry',
    send: (v, o) => ctx.viewer.run(Ids.set, { structure, symmetry: Number(v) }, o),
  };
  const colored = transactions.action(
    { label: 'Color by cluster' },
    {
      key: `symmetry:${structure}/by-cluster`,
      read: derive(row, (r) => r.colorByCluster),
      label: 'Color by cluster',
      send: (on, o) => ctx.viewer.run(Ids.set, { structure, colorByCluster: on }, o),
    },
  );
  const select = () => {
    const field = jsx(Row, {
      head: 'Symmetry',
      children: jsx(Select, {
        size: 'sm',
        'aria-label': 'Symmetry',
        options: listed(row.value).map((s) => [String(s.index), s.label] as const),
        value: transactions.field(symmetry).value,
        onChange: (v: string) => void transactions.edit(symmetry, v),
      }),
    }) as HTMLElement;
    // a row of the group's own columns (the viewer's field rows): the row itself on the inset, never wrapped, so the
    // select takes the control column's width
    field.classList.add('msui-block');
    return field;
  };
  return jsx('div', {
    'data-assembly-symmetry': '',
    children: jsx(FormGroup, {
      children: [
        // a picker only when there is a choice: one symmetry is the line's ("I axes")
        jsx(Show, { when: derive(row, (r) => listed(r).length > 1), children: select }),
        jsx(SwitchRow, { label: 'Color by cluster', action: colored }),
      ],
    }),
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
export const SymmetryOtherRow: SceneOtherRowPart = {
  // the same `when` as the stub's: never offered for what is cheaply known not to apply (a Model Archive entry); what
  // only the model or the service answers is `unavailable`, never a row that vanishes under the person's hand
  ...SymmetryRowDecl,
  unavailable: (on) =>
    once(on, 'unavailable', () =>
      derive([modelOf(on.plugin).applies(on.structure), rowOf(on)], (applies, r) =>
        !applies
          ? `${r.service} annotates the symmetry of a PDB entry's assemblies of two chains or more; this is not one`
          : r.symmetries && !hasAxes(r)
            ? `${r.service} lists no symmetry for this assembly but C1`
            : undefined,
      ),
    ),
  line: (on) => once(on, 'line', () => derive(rowOf(on), rowLine)),
  eye: { ...SymmetryRowDecl.eye, shown: (on) => once(on, 'shown', () => derive(rowOf(on), (r) => r.shown)) },
  node: (on) => once(on, 'node', () => derive(rowOf(on), (r) => r.node)),
  remove: { command: Ids.remove, made: (on) => once(on, 'made', () => derive(rowOf(on), (r) => !!r.node)) },
  view: Body,
};

/** Assembly symmetry's viewer part, loaded: what the stub (`AssemblySymmetryViews`) declares. */
export const AssemblySymmetryViewsLoaded = { id: AssemblySymmetryId, places: [SymmetryOtherRow] };
