/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Assembly symmetry's Scene other row, loaded (the package's `_spec`, Viewer part): the line ("C2 axes", "3
// symmetries", "From RCSB PDB"), the eye (the axes: `assembly-symmetry.show` with `visible`), and the body: a hint
// before the fetch (Fetch), busy while fetching, the failure naming the service with Retry (EC-223), the empty answer,
// then the symmetry select (C1 left out) and Color by cluster; its compact body under the row in the tree: the select
// (Fetch, Retry before it). Every control is a command (`assembly-symmetry.*`).
// Written with the JSX runtime's `jsx` (a `.ts` module: the package's `./*` export maps `.ts` files only).

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Row } from '@molstar/ui/components/params/extra-controls';
import { FormGroup } from '@molstar/ui/components/params/params-form';
import { Select } from '@molstar/ui/components/select/select';
import { domView, Match, Switch } from '@molstar/ui/dom';
import { jsx } from '@molstar/ui/dom/jsx-runtime';
import { SwitchRow, ViewEmpty, ViewError } from '@molstar/ui/shell/view-frame';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { SceneOtherRowContext, SceneOtherRowOn, SceneOtherRowPart } from '@molstar/struct-viewer';
import {
  type AssemblySymmetryModel,
  AssemblySymmetryCommandIds as Ids,
  AssemblySymmetryId,
  type SymmetryRow,
  SymmetryRowId,
} from './types.js';
import { coarseWhen } from '../struct-viewer.js';
import { rowLine } from './labels.js';

/** The plugin part's model (the viewer part loads after it). */
function modelOf(plugin: StructPlugin): AssemblySymmetryModel {
  const m = (plugin.models.ext[AssemblySymmetryId] as { symmetry?: AssemblySymmetryModel } | undefined)?.symmetry;
  if (!m) throw new Error('Assembly symmetry is not loaded');
  return m;
}

type Phase = 'before' | 'fetching' | 'error' | 'empty' | 'ready';

function phaseOf(r: SymmetryRow): Phase {
  if (r.fetching) return 'fetching';
  if (r.error) return 'error';
  if (!r.symmetries) return 'before';
  return r.symmetries.some((s) => s.symbol !== 'C1') ? 'ready' : 'empty';
}

/** The chosen symmetry and the coloring: a select of those with axes (C1 left out), a switch. */
function Choice(props: { row: ReadonlyState<SymmetryRow>; run(id: string, args: object): void; structure: string }) {
  const { row, run, structure } = props;
  const listed = (row.value.symmetries ?? []).filter((s) => s.symbol !== 'C1');
  const options = listed.map((s) => [String(s.index), s.label] as const);
  // none chosen yet: the first with axes, what `show` and `set` pick
  const value = derive(row, (r) => String(r.chosen ?? listed[0]?.index ?? ''));
  const select = jsx(Select, {
    size: 'sm',
    'aria-label': 'Symmetry',
    options,
    value,
    onChange: (v: string) => run(Ids.set, { structure, symmetry: Number(v) }),
  });
  // a row of the group's own columns (the viewer's field rows): the row itself on the inset, never wrapped, so the
  // select takes the control column's width
  const field = jsx(Row, { head: 'Symmetry', children: select }) as HTMLElement;
  field.classList.add('msui-block');
  return jsx(FormGroup, {
    children: [
      field,
      jsx(SwitchRow, {
        label: 'Color by cluster',
        on: derive(row, (r) => r.colorByCluster),
        onChange: (on: boolean) => run(Ids.set, { structure, colorByCluster: on }),
      }),
    ],
  });
}

/** The row's body, in the inspector's fold while the row is picked. */
const Body = domView<SceneOtherRowContext>(({ ctx }) => {
  const structure = ctx.structure;
  const row = modelOf(ctx.plugin).row(structure);
  const phase = derive(row, phaseOf);
  const is = (p: Phase) => derive(phase, (x) => x === p);
  const service = row.value.service;
  const run = (id: string, args: object) => void ctx.viewer.run(id, args);
  const fetch = (label: string) =>
    jsx(Button, { size: 'sm', onClick: () => run(Ids.fetch, { structure }), children: label });
  const empty = (text: string, action?: () => Node) => () => jsx(ViewEmpty, { action: action?.(), children: text });
  return jsx('div', {
    'data-assembly-symmetry': '',
    children: jsx(Switch, {
      children: [
        jsx(Match, {
          when: is('before'),
          children: empty(`The symmetries come from ${service}: show the axes, or fetch them now.`, () =>
            fetch('Fetch'),
          ),
        }),
        jsx(Match, { when: is('fetching'), children: empty(`Fetching the symmetries from ${service}…`) }),
        jsx(Match, {
          when: is('error'),
          children: () => jsx(ViewError, { action: fetch('Retry'), children: derive(row, (r) => r.error ?? '') }),
        }),
        jsx(Match, { when: is('empty'), children: empty(`${service} lists no symmetry but C1`) }),
        jsx(Match, { when: is('ready'), children: () => jsx(Choice, { row, run, structure }) }),
      ],
    }),
  });
});

/**
 * The row's compact body, under its row in the tree (viewer › Scene › Other rows): the symmetry select once fetched
 * (C1 left out), Fetch before and Retry after a failure, "Fetching from RCSB PDB…" and "C1 only" in words.
 */
const Compact = domView<SceneOtherRowContext>(({ ctx }) => {
  const structure = ctx.structure;
  const row = modelOf(ctx.plugin).row(structure);
  const phase = derive(row, phaseOf);
  const is = (p: Phase) => derive(phase, (x) => x === p);
  const run = (id: string, args: object) => void ctx.viewer.run(id, args);
  const fetch = (label: string) => () =>
    jsx(Button, { size: 'xs', variant: 'ghost', onClick: () => run(Ids.fetch, { structure }), children: label });
  // a state in words: the row is never empty (an empty row would be a nameless item to focus)
  const status = (text: string) => () => jsx('span', { class: 'msui-muted', children: text });
  // the select named on its row (a field shows its label, not only its `aria-label`), the select taking the rest
  const select = () => {
    const listed = (row.value.symmetries ?? []).filter((s) => s.symbol !== 'C1');
    const field = jsx(Select, {
      size: 'sm',
      'aria-label': 'Symmetry',
      options: listed.map((s) => [String(s.index), s.label] as const),
      value: derive(row, (r) => String(r.chosen ?? listed[0]?.index ?? '')),
      onChange: (v: string) => run(Ids.set, { structure, symmetry: Number(v) }),
    });
    return [jsx('span', { class: 'msui-muted', style: 'flex: none;', children: 'Symmetry' }), field];
  };
  return jsx('div', {
    'data-assembly-symmetry-compact': '',
    style: 'display: flex; align-items: center; gap: 8px; min-width: 0; flex: 1;',
    children: jsx(Switch, {
      children: [
        jsx(Match, { when: is('before'), children: fetch('Fetch') }),
        jsx(Match, { when: is('fetching'), children: status(`Fetching from ${row.value.service}…`) }),
        jsx(Match, { when: is('error'), children: fetch('Retry') }),
        jsx(Match, { when: is('empty'), children: status('C1 only') }),
        jsx(Match, { when: is('ready'), children: select }),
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
  place: 'scene-other-row',
  id: SymmetryRowId,
  label: 'Assembly symmetry',
  icon: 'axis-3d',
  // the same `when` as the stub's: never offered for what is cheaply known not to apply (a Model Archive entry); what
  // only the model or the service answers is `unavailable`, never a row that vanishes under the person's hand
  when: coarseWhen,
  unavailable: (on) =>
    once(on, 'unavailable', () =>
      derive([modelOf(on.plugin).applies(on.structure), rowOf(on)], (applies, r) =>
        !applies
          ? `${r.service} annotates the symmetry of a PDB entry's assemblies of two chains or more; this is not one`
          : phaseOf(r) === 'empty'
            ? `${r.service} lists no symmetry for this assembly but C1`
            : undefined,
      ),
    ),
  line: (on) => once(on, 'line', () => derive(rowOf(on), rowLine)),
  eye: { shown: (on) => once(on, 'shown', () => derive(rowOf(on), (r) => r.shown)), command: Ids.show },
  view: Body,
  compact: Compact,
};

/** Assembly symmetry's viewer part, loaded: what the stub (`AssemblySymmetryViews`) declares. */
export const AssemblySymmetryViewsLoaded = { id: AssemblySymmetryId, places: [SymmetryOtherRow] };
