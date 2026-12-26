/** @jsxImportSource @molstar/ui/dom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage pane "Predicted aligned error" (the package's `_spec`, Viewer part; viewer › Places, Stage pane): docked
// or floating, the viewer's chrome around it. The structure picker (the structures that have or can fetch a PAE; none
// with one), then the chosen structure's state: before a fetch "Fetch PAE (AlphaFold DB)" (disabled with the policy's
// reason), busy "Fetching the PAE from AlphaFold DB…", the failure with Retry (EC-223), or the plot. The plot's
// gestures are commands: the crosshair `hover.set` (surface `pae`), a click `selection.set` of the pair (an act, with
// Restore: EC-226), the box's ranges `highlight.mark` in two tones owned by the pane (cleared with it), its Select
// `selection.set` of both, the strips `pae.set-strips`. The model loads first when the pane opens alone (a kept layout).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Color } from '@molstar/core/util/color';
import type { TxSent, TxSpec } from '@molstar/ui/commands/transactions';
import type { OwnAction } from '@molstar/ui/components/action/action';
import type { ContentState } from '@molstar/ui/components/content/content-state';
import { ViewContent } from '@molstar/ui/components/content/view-content';
import { Row } from '@molstar/ui/components/field/row';
import { Select } from '@molstar/ui/components/select/select';
import { bind, domView, Show } from '@molstar/ui/dom';
import { ViewEmpty } from '@molstar/ui/components/view/blocks';
import type { Ref, StructPlugin, Target } from '@molstar/struct-plugin';
import { engineLook, markTonesOf } from '@molstar/struct-plugin/extension';
import type { StructViewContext } from '@molstar/struct-viewer';
import { type PaeMatrix, paePairTarget, paeRangeTarget } from '../pae/data.js';
import { type PaeBox, type PaeCell, PaePlot, type PaeTones } from './plot.js';
import { ModelArchiveId, PaeCommandIds as Ids, type PaeModel, PaePlaceIds, paeModelOf } from './types.js';
import { openLabel, serviceName, whereFrom } from './viewer.js';

/** What the pane's gestures run: the viewer's `run`, as the person's. */
type Run = (id: string, args?: object) => void;

const Owner = PaePlaceIds.pane;

/**
 * The box's tones as the 3D view draws its marks (plugin › Interaction › Channels): aligned (`primary`) and scored
 * (`secondary`), the look's `marking.markPrimaryColor` and `markSecondaryColor` (`CanvasModel.markTones`, the one
 * source), following a look change; with no canvas feature, the engine's defaults.
 */
export function paeTones(plugin: StructPlugin): ReadonlyState<PaeTones> {
  const hex = (primary: number, secondary: number): PaeTones => ({
    aligned: Color.toHexStyle(Color(primary)),
    scored: Color.toHexStyle(Color(secondary)),
  });
  if (!('canvas' in plugin.models)) {
    const d = markTonesOf(engineLook());
    return new State(hex(d.primary, d.secondary)).asReadonly;
  }
  return derive(plugin.models.canvas.markTones(), (t) => hex(t.primary, t.secondary));
}

/** The plot of one structure's matrix, its gestures as commands over that structure. */
function StructurePlot(props: {
  m: PaeModel;
  structure: Ref;
  matrix: PaeMatrix;
  run: Run;
  tones: ReadonlyState<PaeTones>;
}) {
  const { m, structure, matrix, run } = props;
  const target = (address: string): Target => ({ structures: [structure], select: { address } });
  const range = (a: number, b: number) => target(paeRangeTarget(matrix, a, b));
  const cursor = derive(m.shown, (s): PaeCell | undefined =>
    s.structure === structure && s.residue !== undefined ? { i: s.residue, j: s.residue } : undefined,
  );
  return (
    <PaePlot
      matrix={matrix}
      strips={m.strips}
      tones={props.tones}
      cursor={cursor}
      onStrips={(on) => run(Ids.setStrips, { on })}
      onHover={(c) =>
        c
          ? run('hover.set', { target: target(paePairTarget(matrix, c.i, c.j)), surface: 'pae' })
          : run('hover.clear', { surface: 'pae' })
      }
      onPick={(c) => run('selection.set', { target: target(paePairTarget(matrix, c.i, c.j)) })}
      onBox={(b?: PaeBox) => {
        if (!b) return run('highlight.unmark', { owner: Owner });
        run('highlight.mark', { owner: Owner, target: range(b.i0, b.i1), tone: 'primary', name: 'Aligned range' });
        run('highlight.mark', { owner: Owner, target: range(b.j0, b.j1), tone: 'secondary', name: 'Scored range' });
      }}
      onSelectBox={(b) =>
        run('selection.set', {
          target: target(`${paeRangeTarget(matrix, b.i0, b.i1)}, ${paeRangeTarget(matrix, b.j0, b.j1)}`),
        })
      }
    />
  );
}

/** An edit's send: the command as the person's, with the edit's gesture and signal. */
const asPerson = (plugin: StructPlugin, id: string, args: object, o: object) =>
  (plugin.commands as unknown as { run(id: string, args: object, o: object): Promise<TxSent> }).run(id, args, {
    origin: 'person',
    ...o,
  });

/** One structure's state: the offer, busy, the failure, the plot. */
function StructureState(props: {
  plugin: StructPlugin;
  m: PaeModel;
  structure: Ref;
  run: Run;
  tones: ReadonlyState<PaeTones>;
}) {
  const { m, structure, run } = props;
  const row = m.row(structure);
  const { transactions } = props.plugin.commands;
  const metric: TxSpec<string> = {
    key: `pae:${structure}/metric`,
    read: derive(row, (r) => String(r.metric ?? '')),
    label: 'PAE metric',
    send: (v, o) => asPerson(props.plugin, Ids.show, { structure, metric: Number(v) }, o),
  };
  const fetch = (label: string): OwnAction => ({
    label,
    reason: derive(row, (r) => r.refused),
    run: () => run(Ids.fetch, { structure }),
  });
  const retry = fetch('Retry');
  const content = derive(row, (r): ContentState<PaeMatrix> => {
    if (r.fetching) return { state: 'loading', what: `Fetching the PAE from ${serviceName(r)}…` };
    const matrix = r.has ? m.matrix(structure) : undefined;
    if (matrix) return { state: 'ready', value: matrix };
    if (r.error) return { state: 'failed', message: r.error, retry };
    const offer = r.refused ?? `This model's predicted aligned error is fetched from ${whereFrom(r)}.`;
    return { state: 'off', offer, action: fetch(openLabel(r)) };
  });
  return (
    <ViewContent state={content}>
      {(value) => (
        <>
          <Show when={derive(row, (r) => r.metrics)}>
            {(metrics) => (
              <Row head="Metric">
                <Select
                  size="sm"
                  aria-label="Metric"
                  options={metrics.map((x) => [String(x.id), x.name] as const)}
                  value={transactions.field(metric).value}
                  onChange={(v: string) => void transactions.edit(metric, v)}
                />
              </Row>
            )}
          </Show>
          <Show when={value}>
            {(matrix) => <StructurePlot m={m} structure={structure} matrix={matrix} run={run} tones={props.tones} />}
          </Show>
          <Show when={derive(row, (r) => r.note)}>
            {(note) => <p style="margin: 0; color: var(--msui-text-muted); font-size: var(--msui-text-xs)">{note}</p>}
          </Show>
        </>
      )}
    </ViewContent>
  );
}

/** The pane's content once the model is there: the picker (from two structures), the chosen structure's state. */
function Pane(props: { plugin: StructPlugin; m: PaeModel; run: Run }) {
  const { plugin, m, run } = props;
  const tones = paeTones(plugin);
  const chosen = new State<Ref | undefined>(m.shown.value.structure ?? m.structures.value[0]);
  // `pae.show` names the structure (the picker's, the atom menu's); one gone falls back to the first
  bind(m.shown, (s) => s.structure && m.structures.value.includes(s.structure) && chosen.set(s.structure));
  bind(m.structures, (list) => {
    if (!chosen.value || !list.includes(chosen.value)) chosen.set(list[0]);
  });
  const { transactions } = plugin.commands;
  const shown: TxSpec<string> = {
    key: 'pae:structure',
    read: derive(chosen, (c) => c ?? ''),
    label: 'PAE structure',
    send: (v, o) => asPerson(plugin, Ids.show, { structure: v }, o),
  };
  const labelOf = (ref: Ref) => plugin.models.scene.node(ref).value?.label ?? ref;
  const options = derive(m.structures, (list) => list.map((r) => [r, labelOf(r)] as const));
  return (
    <div
      data-model-archive-pane=""
      style="display: grid; gap: var(--msui-space-2); align-content: start; min-width: 0; padding: var(--msui-view-pad, var(--msui-space-2))"
    >
      <Show when={derive(options, (o) => (o.length > 1 ? o : undefined))}>
        {(o) => (
          <Row head="Structure">
            <Select
              size="sm"
              aria-label="Structure"
              options={o}
              value={transactions.field(shown).value}
              onChange={(v: string) => void transactions.edit(shown, v)}
            />
          </Row>
        )}
      </Show>
      <Show
        when={chosen}
        fallback={() => <ViewEmpty>No structure has or can fetch a predicted aligned error.</ViewEmpty>}
      >
        {(ref) => <StructureState plugin={plugin} m={m} structure={ref} run={run} tones={tones} />}
      </Show>
    </div>
  );
}

/** The pane's view (the stub's `chunkView`): the model loaded first when the pane opened alone. */
export const PaePaneView = domView<StructViewContext>(({ ctx }) => {
  const plugin = ctx.plugin;
  const run: Run = (id, args) => void ctx.viewer.run(id, args);
  const state = derive(plugin.extensions.list, (l) => l.find((e) => e.id === ModelArchiveId)?.state);
  if (!paeModelOf(plugin.models)) void plugin.extensions.load(ModelArchiveId);
  return (
    <Show
      when={derive(state, (s) => (s === 'loaded' ? paeModelOf(plugin.models) : undefined))}
      fallback={() => (
        <ViewEmpty>{derive(state, (s) => (s === 'failed' ? 'Model Archive could not load.' : 'Loading…'))}</ViewEmpty>
      )}
    >
      {(m) => <Pane plugin={plugin} m={m} run={run} />}
    </Show>
  );
});
