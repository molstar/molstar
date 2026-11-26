/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Scene panel as the Panel pattern draws it, with what Model Archive adds: the row "PAE" in each structure's "Other"
// group (the place "Scene row": its line, Open, busy while it fetches) and the confidence and QMEAN themes in the
// inspector's Color by (the place "Registry entries" with its quick view: the bands as the legend). The tree is
// `@molstar/ui`'s `Tree`; every action runs a command.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { Legend } from '@molstar/ui/components/legend/legend';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { Swatches, type SwatchOption } from '@molstar/ui/components/swatches/swatches';
import { Tree } from '@molstar/ui/components/tree/tree';
import { keepRows } from '@molstar/ui/components/virtual-list/virtual-list';
import { For, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewEmpty, ViewRow, ViewStack } from '@molstar/ui/shell/view-frame';
import { Eye, Mark } from '../../patterns/scene.js';
import { View } from '../../patterns/support.js';
import { reprTypes } from '../../support/scene-mock/data.js';
import { type SceneNode, typeLabel } from '../../support/fake-plugin.js';
import {
  chainColor,
  type MaStructure,
  PlddtBands,
  paeSizeLine,
  plddtColor,
  QmeanHigh,
  QmeanLow,
  qmeanColor,
} from './ma-data.js';
import { type MaMock, ThemeIds, themeName } from './ma-model.js';

interface RowDesc {
  readonly key: string;
  readonly id: string;
  readonly level: number;
  readonly hasKids: boolean;
}

function rowsOf(mock: MaMock): ReadonlyState<readonly RowDesc[]> {
  const keep = keepRows<RowDesc>(
    (r) => r.key,
    (a, b) => a.level === b.level && a.hasKids === b.hasKids,
  );
  return derive([mock.plugin.models.scene, mock.open], (nodes, open) => {
    const out: RowDesc[] = [];
    const visit = (parent: string | undefined, level: number) => {
      for (const n of nodes.filter((x) => x.parent === parent)) {
        const hasKids = nodes.some((x) => x.parent === n.id);
        out.push({ key: n.id, id: n.id, level, hasKids });
        if (hasKids && open.has(n.id)) visit(n.id, level + 1);
      }
    };
    visit(undefined, 0);
    return keep(out);
  });
}

const iconOf = (n: SceneNode): IconName =>
  n.kind === 'structure'
    ? 'structure'
    : n.kind === 'ext:pae'
      ? 'gauge'
      : n.repr
        ? (reprTypes.find((t) => t.value === n.repr?.type)?.icon ?? 'box')
        : 'box';

/** The PAE row's line: "149 residues · 2 chains", or "Not loaded · AlphaFold DB", or the fetch. */
const paeLine = (mock: MaMock, s: MaStructure) =>
  derive(mock.pae(s.id), (st) =>
    st === 'loaded' ? paeSizeLine(s) : st === 'fetching' ? `Fetching from ${s.service}…` : `Not loaded · ${s.service}`,
  );

/** Open the PAE plot at this structure; not there yet: fetch it, then open (the row's Open, Enter, a double-click). */
export function openPae(mock: MaMock, s: MaStructure, then?: () => void) {
  const { plugin } = mock;
  const show = () => {
    plugin.commands.run('pae.show', { structure: s.id });
    plugin.commands.run('stage-pane.open', { id: 'pae' });
    then?.();
  };
  const st = mock.pae(s.id).value;
  if (st === 'loaded') return show();
  if (st === 'fetching') return;
  mock.afterFetch.set(s.id, show);
  plugin.commands.run('pae.fetch', { structure: s.id });
}

function rowView(mock: MaMock, id: string) {
  const { plugin } = mock;
  const n = plugin.node(id)!;
  if (n.kind === 'ext:pae') {
    const s = mock.structure(n.parent?.split('/')[0])!;
    const busy = derive(mock.pae(s.id), (st) => st === 'fetching');
    return {
      icon: iconOf(n),
      label: n.label,
      description: paeLine(mock, s),
      // The row has no eye (nothing in 3D); its Open (an action: on hover), or the busy mark (a state: always).
      trailing: (
        <Show
          when={busy}
          fallback={() => (
            <Button
              variant="ghost"
              size="xs"
              icon={<Icon name="panel-right" />}
              title="Open the PAE plot"
              onClick={(e) => (e.stopPropagation(), openPae(mock, s))}
            />
          )}
        >
          {() => <Mark icon="loader-circle" tip={`Fetching the PAE from ${s.service}`} />}
        </Show>
      ),
    };
  }
  const hidden = derive(plugin.models.scene, (nodes) => nodes.find((x) => x.id === id)?.visible === false);
  const description =
    n.kind === 'structure'
      ? n.facts
      : n.repr
        ? derive(plugin.models.scene, (nodes) => {
            const r = nodes.find((x) => x.id === id)?.repr;
            return r ? `${typeLabel(r.type)} · ${themeName(r.theme)}` : '';
          })
        : undefined;
  return {
    icon: iconOf(n),
    label: n.label,
    description,
    muted: hidden,
    trailing:
      n.kind === 'group' ? undefined : (
        <Eye
          hidden={hidden}
          label={n.label}
          onClick={() => plugin.commands.run('scene.set-visibility', { node: id, visible: hidden.value })}
        />
      ),
  };
}

export function SceneTree(props: { mock: MaMock }) {
  const { mock } = props;
  const { plugin } = mock;
  return (
    <Tree
      rows={rowsOf(mock)}
      rowKey={(r) => r.key}
      level={(r) => r.level}
      expandable={(r) => r.hasKids}
      expanded={mock.open}
      onToggle={(r, open) => {
        const next = new Set(mock.open.value);
        if (open) next.add(r.id);
        else next.delete(r.id);
        mock.open.set(next);
      }}
      selected={plugin.models.picked}
      onPick={(r) => plugin.commands.run('scene.pick', { node: r.id })}
      onActivate={(r) => {
        const n = plugin.node(r.id);
        if (n?.kind === 'ext:pae') openPae(mock, mock.structure(n.parent?.split('/')[0])!);
        else plugin.commands.run('scene.pick', { node: r.id });
      }}
      aria-label="Scene"
      edge
      render={(r) => rowView(mock, r.id)}
    />
  );
}

// --- The inspector ---

/** The themes that apply to this structure, painted with its own colors (themes.md, painted previews). */
function themeOptions(s: MaStructure): SwatchOption<string>[] {
  const sample = (f: (i: number) => string) =>
    Array.from({ length: 6 }, (_, k) => f(Math.floor(((k + 0.5) * s.n) / 6)));
  return [
    { value: ThemeIds.chain, label: 'Chain ID', colors: s.chains.map((c) => chainColor(s, c.from)) },
    { value: ThemeIds.ss, label: 'Secondary structure', colors: ['#e0338a', '#f3d02b', '#d8d8d8'] },
    { value: ThemeIds.plddt, label: 'Confidence', colors: sample((i) => plddtColor(s.plddt[i])) },
    ...(s.qmean ? [{ value: ThemeIds.qmean, label: 'QMEAN', colors: sample((i) => qmeanColor(s.qmean![i])) }] : []),
    { value: ThemeIds.uniform, label: 'Uniform', colors: ['#9aa3ad'], dot: true },
  ];
}

/** The theme's quick view: the extension's two show their scale as the legend; the rest have none here. */
function ThemeQuick(props: { theme: string }) {
  if (props.theme === ThemeIds.plddt) {
    return (
      <div class="msui-block">
        <Legend items={PlddtBands.map((b) => ({ label: `${b.label} ${b.range}`, color: b.color }))} />
      </div>
    );
  }
  if (props.theme === ThemeIds.qmean) {
    return (
      <div class="msui-block">
        <Legend
          ramps={[
            {
              stops: [
                { t: 0, color: QmeanLow },
                { t: 0.5, color: QmeanLow },
                { t: 1, color: QmeanHigh },
              ],
              lo: '0',
              hi: '1',
              caption: 'Local QMEAN',
            },
          ]}
        />
      </div>
    );
  }
  return <span />;
}

/** The full form: a select per choice; the extension's themes have one param, the model's metric to color by. */
function fullParams(s: MaStructure) {
  const themes: [string, string][] = themeOptions(s).map((o) => [o.value, o.label]);
  const caseOf = (t: string): PD.Params =>
    t === ThemeIds.plddt
      ? { metric: PD.Select('plddt', [['plddt', 'pLDDT']] as [string, string][], { label: 'Metric' }) }
      : t === ThemeIds.qmean
        ? { metric: PD.Select('qmean', [['qmean', 'QMEAN']] as [string, string][], { label: 'Metric' }) }
        : t === ThemeIds.uniform
          ? { value: PD.Color(0x9aa3ad as never) }
          : {};
  return {
    type: PD.MappedStatic('cartoon', Object.fromEntries(reprTypes.map((t) => [t.value, PD.Group({})])), {
      label: 'Type',
      options: reprTypes.map((t) => [t.value, t.label] as [string, string]),
    }),
    colorTheme: PD.MappedStatic(ThemeIds.plddt, Object.fromEntries(themes.map(([k]) => [k, PD.Group(caseOf(k))])), {
      label: 'Color theme',
      options: themes,
    }),
  };
}

function ReprInspector(props: { mock: MaMock; id: string; narrow: boolean }) {
  const { mock, id } = props;
  const { plugin } = mock;
  const s = mock.structure(id.split('/')[0])!;
  const repr = derive(plugin.models.scene, (nodes) => nodes.find((n) => n.id === id)?.repr);
  const type = derive(repr, (r) => r?.type ?? 'cartoon');
  const theme = derive(repr, (r) => r?.theme ?? ThemeIds.chain);
  const params = fullParams(s);
  const valueOf = () => ({
    type: { name: type.value, params: {} },
    colorTheme: {
      name: theme.value,
      params: PD.getDefaultValues((params.colorTheme.map(theme.value) as PD.Group<PD.Params>).params),
    },
  });
  const full = new ParamsFormModel(params, valueOf() as never, {
    onChange: (next: any, changed) => {
      if (changed === 'type' && next.type.name !== type.value) {
        plugin.commands.run('representation.set', { node: id, type: next.type.name });
      } else if (changed === 'colorTheme' && next.colorTheme.name !== theme.value) {
        plugin.commands.run('representation.color-by', { node: id, theme: next.colorTheme.name });
      }
    },
  });
  watch([repr], () => full.load(valueOf() as never));
  const quick = new ParamsFormModel({ opacity: PD.Numeric(100, { min: 0, max: 100, step: 1 }) });
  return (
    <ViewStack>
      <ViewStack gap="blocks">
        <div class="msui-block">
          <Segmented
            label="Type"
            valueLabel={derive(type, typeLabel)}
            options={reprTypes.map((t) => ({ value: t.value as string, label: t.label, icon: t.icon as IconName }))}
            value={type}
            iconOnly
            size={props.narrow ? 'md' : 'lg'}
            onChange={(t) => plugin.commands.run('representation.set', { node: id, type: t })}
          />
        </div>
        <div class="msui-block">
          <Swatches
            label="Color"
            valueLabel={derive(theme, themeName)}
            options={themeOptions(s)}
            value={theme}
            onChange={(t) => plugin.commands.run('representation.color-by', { node: id, theme: t })}
          />
        </div>
        <For each={derive(theme, (t) => [t])} by={(t) => t}>
          {(t) => <ThemeQuick theme={t} />}
        </For>
        <ParamsForm form={quick} units={{ opacity: '%' }} />
      </ViewStack>
      <ParamsForm form={full} />
    </ViewStack>
  );
}

/** The PAE row's inspector: its line, and its view as the primary action (or its fetch). */
function PaeInspector(props: { mock: MaMock; s: MaStructure }) {
  const { mock, s } = props;
  const st = mock.pae(s.id);
  return (
    <ViewStack>
      <ViewRow plain label={paeLine(mock, s)} />
      <div class="msui-block">
        <Show when={derive(st, (x) => (x === 'loaded' ? 'open' : 'fetch'))}>
          {(what) => (
            <Button
              variant="primary"
              icon={<Icon name={what === 'open' ? 'panel-right' : 'download'} />}
              disabled={derive(st, (x) => x === 'fetching')}
              onClick={() => openPae(mock, s)}
            >
              {what === 'open' ? 'Open the PAE plot' : `Fetch PAE (${s.service})`}
            </Button>
          )}
        </Show>
      </div>
    </ViewStack>
  );
}

const kindWord = (n: SceneNode) =>
  n.repr ? 'Representation' : n.kind.startsWith('ext:') ? 'Model Archive' : n.kind[0].toUpperCase() + n.kind.slice(1);

/** The inspector under the tree: the picked node's, a fixed height. */
export function Inspector(props: { mock: MaMock; narrow: boolean }) {
  const { mock } = props;
  const { plugin } = mock;
  return (
    <For
      each={derive(plugin.models.picked, (p) => (p ? [p] : []))}
      fallback={() => (
        <View title="Inspector" closable={false} view={() => <ViewEmpty>Pick a row to edit it here.</ViewEmpty>} />
      )}
    >
      {(id) => {
        const n = plugin.node(id)!;
        const s = mock.structure(id.split('/')[0])!;
        // A representation is titled by the node it is for (B3): its component.
        const title = n.repr ? (plugin.node(n.parent ?? '')?.label ?? n.label) : n.label;
        return (
          <View
            title={title}
            kind={kindWord(n)}
            closable={false}
            view={() =>
              n.repr ? (
                <ReprInspector mock={mock} id={id} narrow={props.narrow} />
              ) : n.kind === 'ext:pae' ? (
                <PaeInspector mock={mock} s={s} />
              ) : (
                <ViewStack>
                  <ViewRow plain label={n.facts ?? n.label} />
                </ViewStack>
              )
            }
          />
        );
      }}
    </For>
  );
}

/** The Scene view's body (a fill view): the tree's frame over the inspector's at a fixed height. */
export function SceneBody(props: { mock: MaMock; narrow?: boolean; inspectorHeight?: number }) {
  return (
    <div data-scene-panel="" style="height: 100%; min-height: 0; display: flex; flex-direction: column;">
      <div style="flex: 1; min-height: 0; display: flex; flex-direction: column;">
        <View title="Scene" head="none" closable={false} fill view={() => <SceneTree mock={props.mock} />} />
      </div>
      <div style={`flex: none; height: ${props.inspectorHeight ?? 330}px; display: flex; flex-direction: column;`}>
        <Inspector mock={props.mock} narrow={!!props.narrow} />
      </div>
    </div>
  );
}
