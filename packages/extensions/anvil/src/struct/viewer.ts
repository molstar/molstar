/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// ANVIL's Scene other row, loaded (the package's `_spec`, Viewer part): the eye places and shows the membrane
// (`anvil.show` with `visible`: computed locally, busy while it runs); the line its thickness ("30.2 Å thick"), "Off"
// once placed and hidden, before that that Show computes it; the body, while shown: Planes, Rims, Dashed rims and
// Opacity (one form, each edit `anvil.look`, debounced: one step at release), "Fit…" (ANVIL's settings as
// `anvil.fit`'s form in the command menu) and "Select embedded residues"; hidden: Show. Every control is a command.
// Written with the JSX runtime's `jsx` (a `.ts` module: the package's `./*` export maps `.ts` files only).

import { derive, listen, type ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { FormGroup } from '@molstar/ui/components/field/row';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { domView, Match, onCleanup, Switch } from '@molstar/ui/dom';
import { jsx } from '@molstar/ui/dom/jsx-runtime';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewEmpty, ViewToolbar } from '@molstar/ui/components/view/blocks';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { SceneOtherRowContext, SceneOtherRowOn, SceneOtherRowPart } from '@molstar/struct-viewer';
import { proteinWhen } from '../struct-viewer.js';
import { AnvilCommandIds as Ids, AnvilId, type MembraneModel, type MembraneRow, MembraneRowId } from './types.js';

/** The plugin part's model (the viewer part loads after it). */
function modelOf(plugin: StructPlugin): MembraneModel {
  const m = (plugin.models.ext[AnvilId] as { membrane?: MembraneModel } | undefined)?.membrane;
  if (!m) throw new Error('ANVIL is not loaded');
  return m;
}

/** The row's line: the thickness while shown, Off once placed and hidden, else that Show computes it. */
export function rowLine(r: MembraneRow): string {
  if (r.shown) return r.thickness !== undefined ? `${r.thickness} Å thick` : 'Shown';
  if (r.thickness !== undefined) return `Off · ${r.thickness} Å thick`;
  return 'Show computes it here';
}

/** The body's look form: v5's representation params the row offers (the rest in the membrane node's inspector). */
const LookParams = {
  planes: PD.Boolean(true, { label: 'Planes' }),
  rims: PD.Boolean(true, { label: 'Rims' }),
  dashed: PD.Boolean(false, { label: 'Dashed rims' }),
  opacity: PD.Numeric(0.5, { min: 0.01, max: 1, step: 0.01 }, { label: 'Opacity' }),
};
type LookValues = PD.Values<typeof LookParams>;

const lookValues = (r: MembraneRow): LookValues => ({
  planes: r.look?.planes ?? true,
  rims: r.look?.rims ?? true,
  dashed: r.look?.dashed ?? false,
  opacity: r.look?.opacity ?? 0.5,
});

/** The look while shown: the form (each edit one `anvil.look` transaction, live), Fit… and the selection of what is in it. */
function Shown(props: { ctx: SceneOtherRowContext; row: ReadonlyState<MembraneRow> }) {
  const { ctx, row } = props;
  const structure = ctx.structure;
  const form = new ParamsFormModel(LookParams, lookValues(row.value), {
    transactions: {
      begin: (path) =>
        ctx.plugin.commands.transactions.begin<unknown>({
          key: `${Ids.look}:${structure}/${path}`,
          read: derive(row, (r) => lookValues(r)[path as keyof LookValues]),
          label: 'Membrane',
          send: (value, { gesture }) => ctx.viewer.run(Ids.look, { structure, [path]: value }, { gesture }),
        }),
    },
  });
  // a change from elsewhere (undo, a host's run) read back into the form
  onCleanup(listen(row, () => form.load(lookValues(row.value))));
  const fit = () => ctx.viewer.menu.open({ command: Ids.fit, values: { structure, ...row.value.settings } });
  return jsx(FormGroup, {
    children: [
      jsx(ParamsForm, { form }),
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
}

/** The row's body, in the inspector's fold while the row is picked. */
const Body = domView<SceneOtherRowContext>(({ ctx }) => {
  const structure = ctx.structure;
  const row = modelOf(ctx.plugin).row(structure);
  const shown = derive(row, (r) => r.shown);
  return jsx('div', {
    'data-anvil': '',
    children: jsx(Switch, {
      children: [
        jsx(Match, { when: shown, children: () => jsx(Shown, { ctx, row }) }),
        jsx(Match, {
          when: derive(shown, (s) => !s),
          children: () =>
            jsx(ViewEmpty, {
              action: jsx(Button, {
                size: 'sm',
                onClick: () => void ctx.viewer.run(Ids.show, { structure, visible: true }),
                children: 'Show',
              }),
              children: 'Show places the membrane around the protein: computed here with ANVIL, it may take a moment.',
            }),
        }),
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
export const MembraneOtherRow: SceneOtherRowPart = {
  place: 'scene-other-row',
  id: MembraneRowId,
  label: 'Membrane',
  icon: 'layers',
  when: proteinWhen,
  // what the facts do not tell (a coarse model): the row's reason, never a row that vanishes under the person's hand
  unavailable: (on) =>
    once(on, 'unavailable', () =>
      derive(modelOf(on.plugin).applies(on.structure), (applies) =>
        applies ? undefined : 'ANVIL places a membrane around atomic protein chains; this model is not atomic',
      ),
    ),
  line: (on) => once(on, 'line', () => derive(rowOf(on), rowLine)),
  eye: {
    shown: (on) => once(on, 'shown', () => derive(rowOf(on), (r) => r.shown)),
    command: Ids.show,
  },
  view: Body,
};

/** ANVIL's viewer part, loaded: what the stub (`AnvilViews`) declares. */
export const AnvilViewsLoaded = { id: AnvilId, places: [MembraneOtherRow] };
