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
import { RendererParams } from '@molstar/graphics/gl/renderer';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Row } from '@molstar/ui/components/params/extra-controls';
import { Select } from '@molstar/ui/components/select/select';
import { bind, domView, Match, Show, Switch } from '@molstar/ui/dom';
import { ViewEmpty, ViewError } from '@molstar/ui/shell/view-frame';
import type { Ref, StructPlugin, Target } from '@molstar/struct-plugin';
import type { StructViewContext } from '@molstar/struct-viewer';
import { type PaeMatrix, paePairTarget, paeRangeTarget } from '../pae/data.js';
import { type PaeBox, type PaeCell, PaePlot, type PaeTones } from './plot.js';
import { ModelArchiveId, PaeCommandIds as Ids, type PaeModel, type PaeRow, PaePlaceIds, paeModelOf } from './types.js';
import { openLabel, serviceName, whereFrom } from './viewer.js';

/** What the pane's gestures run: the viewer's `run`, as the person's. */
type Run = (id: string, args?: object) => void;

const Owner = PaePlaceIds.pane;

/**
 * The box's tones as the 3D view draws its marks (plugin › Interaction › Channels): aligned (`primary`) the canvas
 * look's highlight color unless `config.interaction.marks.tones.primary` names one, scored (`secondary`) the config's
 * second tone (unset: the renderer's default `highlightSecondaryColor`, what the canvas keeps then).
 */
export function paeTones(plugin: StructPlugin): ReadonlyState<PaeTones> {
  const { primary, secondary } = plugin.config.interaction.marks.tones;
  const scored = secondary ?? Color.toHexStyle(RendererParams.highlightSecondaryColor.defaultValue);
  const fallback = Color.toHexStyle(RendererParams.highlightColor.defaultValue);
  const look = 'canvas' in plugin.models ? plugin.models.canvas.look() : undefined;
  if (!look) return new State<PaeTones>({ aligned: primary ?? fallback, scored }).asReadonly;
  return derive(look, (l) => ({ aligned: primary ?? Color.toHexStyle(Color(l.marking.highlightColor)), scored }));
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
        run('highlight.mark', { owner: Owner, target: range(b.i0, b.i1), tone: 'primary' });
        run('highlight.mark', { owner: Owner, target: range(b.j0, b.j1), tone: 'secondary' });
      }}
      onSelectBox={(b) =>
        run('selection.set', {
          target: target(`${paeRangeTarget(matrix, b.i0, b.i1)}, ${paeRangeTarget(matrix, b.j0, b.j1)}`),
        })
      }
    />
  );
}

type Phase = 'has' | 'before' | 'fetching' | 'error';
const phaseOf = (r: PaeRow): Phase => (r.fetching ? 'fetching' : r.has ? 'has' : r.error ? 'error' : 'before');

/** One structure's state: the offer, busy, the failure, the plot. */
function StructureState(props: { m: PaeModel; structure: Ref; run: Run; tones: ReadonlyState<PaeTones> }) {
  const { m, structure, run } = props;
  const row = m.row(structure);
  const is = (p: Phase) => derive(row, (r) => phaseOf(r) === p);
  const fetch = (label: ReadonlyState<string> | string) => (
    <Button
      size="sm"
      disabled={derive(row, (r) => r.refused !== undefined)}
      title={derive(row, (r) => r.refused)}
      onClick={() => run(Ids.fetch, { structure })}
    >
      {label}
    </Button>
  );
  return (
    <Switch>
      <Match when={is('before')}>
        {() => (
          <ViewEmpty action={fetch(derive(row, openLabel))}>
            {derive(row, (r) => r.refused ?? `This model's predicted aligned error is fetched from ${whereFrom(r)}.`)}
          </ViewEmpty>
        )}
      </Match>
      <Match when={is('fetching')}>
        {() => (
          <ViewEmpty>
            <span data-pae-busy="" style="display: inline-flex; gap: var(--msui-space-1); align-items: center">
              <Icon name="loader-circle" size={12} label="Working" />
              {derive(row, (r) => `Fetching the PAE from ${serviceName(r)}…`)}
            </span>
          </ViewEmpty>
        )}
      </Match>
      <Match when={is('error')}>
        {() => <ViewError action={fetch('Retry')}>{derive(row, (r) => r.error ?? '')}</ViewError>}
      </Match>
      <Match when={derive(row, (r) => (r.has ? m.matrix(structure) : undefined))}>
        {(matrix) => (
          <>
            <Show when={derive(row, (r) => r.metrics)}>
              {(metrics) => (
                <Row head="Metric">
                  <Select
                    size="sm"
                    aria-label="Metric"
                    options={metrics.map((x) => [String(x.id), x.name] as const)}
                    value={derive(row, (r) => String(r.metric ?? ''))}
                    onChange={(v: string) => run(Ids.show, { structure, metric: Number(v) })}
                  />
                </Row>
              )}
            </Show>
            <StructurePlot m={m} structure={structure} matrix={matrix} run={run} tones={props.tones} />
            {row.value.note ? (
              <p style="margin: 0; color: var(--msui-text-muted); font-size: var(--msui-text-xs)">{row.value.note}</p>
            ) : null}
          </>
        )}
      </Match>
    </Switch>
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
              value={derive(chosen, (c) => c ?? '')}
              onChange={(v: string) => run(Ids.show, { structure: v })}
            />
          </Row>
        )}
      </Show>
      <Show
        when={chosen}
        fallback={() => <ViewEmpty>No structure has or can fetch a predicted aligned error.</ViewEmpty>}
      >
        {(ref) => <StructureState m={m} structure={ref} run={run} tones={tones} />}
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
