/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Scene view with volumes (views.md, Scene; Volume controls): the toolbar and the tree, then the inspector of the
// picked row at a fixed height. A representation's inspector: its level (the histogram with its marker, then its row:
// the color tile, the name, the other unit muted, the value field) or, for a direct volume, the transfer function; then
// the full params form (Type, Color theme, Size theme: a select each with its params button). A volume's: its facts.
// The structure's Density: the streaming form. `@molstar/ui`'s controls throughout; every edit runs a `volume.*`
// command (a drag runs it once, at its release: EC-134).

import { derive, State } from '@molstar/core/reactive';
import { ColorLists } from '@molstar/core/util/color/lists';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { ColorPicker, colorToHex } from '@molstar/ui/components/color/color-picker';
import { fromSigma, sigmaOf, valueText } from '@molstar/ui/components/histogram/histogram';
import { Icon } from '@molstar/ui/components/icon/icon';
import { IsoLevelControl } from '@molstar/ui/components/iso-level/iso-level';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Popover } from '@molstar/ui/components/popover/popover';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { Skeleton } from '@molstar/ui/components/skeleton/skeleton';
import { ColorTile } from '@molstar/ui/components/swatches/swatches';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { TransferFunction, type TransferPalette } from '@molstar/ui/components/transfer-function/transfer-function';
import { For, onCleanup, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewEmpty, ViewRow, ViewStack } from '@molstar/ui/shell/view-frame';
import type { SceneCtx } from '../Scene/context.js';
import { Frame } from '../Scene/inspector.js';
import { SceneToolbar } from '../Scene/toolbar.js';
import { type Repr, sampleList, type StreamingParams, type StreamView, VolumeMock } from './volume-model.js';
import {
  colorThemeList,
  colorThemeParams,
  defaultsOf,
  type IsoValue,
  type ReprType,
  reprLabel,
  reprTypes,
  sizeThemeList,
  sizeThemeParams,
  toAbsolute,
  typeParams,
} from './volume-params.js';
import { volumeFacts, VolumeTree } from './volume-tree.js';

// --- A level's row: its color tile (opens the picker: the quick color change), name, the other unit, the value ---

const volumeValueColors = (r: Repr) => {
  const list = (r.color.params.colorList as { colors?: readonly (number | [number, number])[] } | undefined)?.colors;
  return list ? [0, 0.25, 0.5, 0.75, 1].map((t) => sampleList(list, t)) : [0xcccccc];
};

/** The tile's colors: the uniform color, or the theme's colors across it (a pick makes it uniform). */
const tileColors = (r: Repr) => {
  const c = VolumeMock.levelColor(r);
  return c !== undefined ? [colorToHex(c)] : volumeValueColors(r).map(colorToHex);
};

function LevelRow(props: { mock: VolumeMock; id: string }) {
  const { mock: m, id } = props;
  const repr = m.repr(id);
  const v = m.volume(repr.value!.volume)!;
  const open = new State<HTMLElement | undefined>(undefined);
  const setColor = (c: number) => {
    const r = repr.value!;
    const params = r.color.name === 'uniform' ? r.color.params : defaultsOf(colorThemeParams.uniform);
    m.run('volume.set-representation', {
      representation: id,
      params: { colorTheme: { name: 'uniform', params: { ...params, value: c } } },
    });
  };
  // The value field: σ or map units, as the shared switch says; Enter or leaving the field commits.
  const shown = (r: Repr | undefined, u: string) =>
    !r ? '' : u === 'sigma' ? sigmaOf(r.value, v.stats).toFixed(2) : r.value.toPrecision(3);
  const text = new State(shown(repr.value, m.unit.value));
  watch([repr, m.unit], () => text.set(shown(repr.value, m.unit.value)));
  const commit = (raw: string) => {
    const r = repr.value!;
    if (raw.trim() === shown(r, m.unit.value)) return;
    const n = Number.parseFloat(raw.replace(',', '.'));
    if (!Number.isFinite(n)) {
      text.set('');
      text.set(shown(r, m.unit.value));
      return;
    }
    const abs = Math.max(v.stats.min, Math.min(v.stats.max, m.unit.value === 'sigma' ? fromSigma(n, v.stats) : n));
    const value = Number(abs.toPrecision(4));
    if (value !== r.value) m.run('volume.set-isovalue', { representation: id, value });
    else text.set(shown(r, m.unit.value));
  };
  const tile = (
    <ColorTile
      colors={derive(repr, (r) => (r ? tileColors(r) : []))}
      label="Color"
      expanded={derive(open, (a) => !!a)}
      onClick={(e) => open.set(open.value ? undefined : (e.currentTarget as HTMLElement))}
    />
  );
  return (
    <>
      <ViewRow
        icon={tile}
        label={derive(repr, (r) => (r ? reprLabel(r.type) : ''))}
        description={derive([repr, m.unit], (r, u) =>
          r ? valueText(u === 'sigma' ? 'absolute' : 'sigma', r.value, v.stats) : '',
        )}
        trailing={
          <>
            <span
              style="display: grid; width: calc(14 * var(--msui-unit));"
              onFocusOut={(e: FocusEvent) => commit((e.target as HTMLInputElement).value)}
            >
              <TextInput size="sm" value={text} onSubmit={commit} aria-label="Iso value" />
            </span>
            {/* The unit keeps its place in either unit (map units have none to show), so the field never moves (B9). */}
            <span
              class="msui-label"
              aria-hidden={derive(m.unit, (u) => (u === 'sigma' ? undefined : 'true'))}
              style={derive(m.unit, (u) => (u === 'sigma' ? '' : 'visibility: hidden;'))}
            >
              σ
            </span>
          </>
        }
      />
      <Show when={open}>
        {(anchor) => (
          <Popover anchor={anchor} onClose={() => open.set(undefined)} title="Color" align="start">
            <div class="msui-block">
              <ColorPicker
                value={derive(repr, (r) => (r ? (VolumeMock.levelColor(r) ?? 0x808080) : 0x808080))}
                onChange={setColor}
              />
            </div>
          </Popover>
        )}
      </Show>
    </>
  );
}

/** The level of an isosurface, a slice or dots: the histogram with this representation's one marker, then its row. */
function Level(props: { mock: VolumeMock; id: string }) {
  const { mock: m, id } = props;
  const repr = m.repr(id);
  const v = m.volume(repr.value!.volume)!;
  const levels = derive(repr, (r) =>
    r
      ? [{ id: r.id, label: reprLabel(r.type), value: r.value, color: VolumeMock.levelColor(r), hidden: !r.visible }]
      : [],
  );
  return (
    <ViewStack gap="blocks">
      <IsoLevelControl
        stats={v.stats}
        histogram={v.histogram}
        levels={levels}
        unit={m.unit}
        onChange={(_id, value) => m.patch(id, { value })}
        onCommit={() =>
          m.run('volume.set-isovalue', {
            representation: id,
            value: Number(repr.value!.value.toPrecision(4)),
            gesture: 'drag',
          })
        }
      />
      <div class="msui-list">
        <LevelRow mock={m} id={id} />
      </div>
    </ViewStack>
  );
}

// --- The transfer function of a direct volume ---

/** The color lists the structure color themes use (`@molstar/core`'s `ColorLists`) as the curve's palettes. */
const Palettes: readonly TransferPalette[] = Object.values(ColorLists).map((l) => ({
  label: l.label,
  colors: l.list.map((e) => (Array.isArray(e) ? e[0] : e) as number),
  sequential: l.type !== 'qualitative',
}));

function Transfer(props: { mock: VolumeMock; id: string }) {
  const { mock: m, id } = props;
  const repr = m.repr(id);
  const v = m.volume(repr.value!.volume)!;
  return (
    <TransferFunction
      stats={v.stats}
      histogram={v.histogram}
      points={derive(repr, (r) => r?.points ?? [])}
      unit={m.unit}
      logMin={1e-3}
      presets={v.presets}
      palettes={Palettes}
      onChange={(points) => m.patch(id, { points })}
      onCommit={() =>
        m.run('volume.set-representation', {
          representation: id,
          params: {
            transfer: repr.value!.points.map((p) => [Number(p.x.toPrecision(3)), Number(p.alpha.toFixed(2))]),
          },
        })
      }
    />
  );
}

// --- The full form: Type, Color theme, Size theme, each a select with its params button ---

const mapped = (list: [string, string][], paramsOf: (key: string) => PD.Params, label: string, initial: string) =>
  PD.MappedStatic(initial, Object.fromEntries(list.map(([key]) => [key, PD.Group(paramsOf(key))])), {
    label,
    options: list,
  });

const changedOnly = (params: PD.Params, next: Record<string, any>, current: Record<string, any>) => {
  const defaults = PD.getDefaultValues(params) as Record<string, any>;
  return Object.fromEntries(
    Object.keys(params)
      .filter((k) => !PD.isParamEqual(params[k], next[k], current[k] ?? defaults[k]))
      .map((k) => [k, next[k]]),
  );
};

function ChoiceForm(props: { mock: VolumeMock; id: string }) {
  const { mock: m, id } = props;
  const repr = m.repr(id);
  const v = m.volume(repr.value!.volume)!;
  const typeCase = (t: string) => typeParams(t as ReprType, v.stats);
  const params = {
    type: mapped(
      reprTypes.map((t): [string, string] => [t.value, t.label]),
      typeCase,
      'Type',
      repr.value!.type,
    ),
    colorTheme: mapped(colorThemeList, (k) => colorThemeParams[k], 'Color theme', repr.value!.color.name),
    sizeTheme: mapped(sizeThemeList, (k) => sizeThemeParams[k], 'Size theme', repr.value!.size.name),
  };
  const iso = (r: Repr): IsoValue =>
    m.unit.value === 'sigma'
      ? { kind: 'relative', relativeValue: Number(sigmaOf(r.value, v.stats).toFixed(2)) }
      : { kind: 'absolute', absoluteValue: Number(r.value.toPrecision(3)) };
  const valueOf = (r: Repr) => {
    const tp = typeCase(r.type);
    return {
      type: {
        name: r.type,
        params: { ...defaultsOf(tp), ...r.params, ...('isoValue' in tp ? { isoValue: iso(r) } : {}) },
      },
      colorTheme: { name: r.color.name, params: { ...defaultsOf(colorThemeParams[r.color.name]), ...r.color.params } },
      sizeTheme: { name: r.size.name, params: { ...defaultsOf(sizeThemeParams[r.size.name]), ...r.size.params } },
    };
  };
  let host: HTMLElement | undefined;
  let applying = false;
  const form = new ParamsFormModel(params, valueOf(repr.value!) as never, {
    onChange: (next: any, changed) => {
      const r = repr.value!;
      const cur = valueOf(r) as any;
      applying = true;
      try {
        if (changed === 'type') {
          if (next.type.name !== r.type) {
            m.run('volume.set-representation', { representation: id, type: next.type.name });
            return;
          }
          const { isoValue, ...delta } = changedOnly(typeCase(r.type), next.type.params, cur.type.params);
          if (isoValue) {
            const unit = (isoValue as IsoValue).kind === 'relative' ? 'sigma' : 'absolute';
            if (unit !== m.unit.value) m.unit.set(unit);
            const abs = toAbsolute(isoValue as IsoValue, v.stats);
            m.run('volume.set-isovalue', { representation: id, value: Number(abs.toPrecision(4)) });
          }
          if (Object.keys(delta).length) m.run('volume.set-representation', { representation: id, params: delta });
        } else if (changed === 'colorTheme' || changed === 'sizeTheme') {
          m.run('volume.set-representation', { representation: id, params: { [changed]: next[changed] } });
        }
      } finally {
        applying = false;
      }
    },
  });
  // The form follows the representation (a drag on the plot, a tile pick, the unit), except while it is edited (EC-42).
  watch([repr, m.unit], () => {
    const r = repr.value;
    if (!r || applying || host?.contains(document.activeElement)) return;
    form.load(valueOf(r) as never);
  });
  return (
    <div ref={(el: HTMLElement) => (host = el)}>
      <ParamsForm form={form} />
    </div>
  );
}

// --- A slice's plane: the axis and the position along it (the engine's `dimension`, grid mode) ---

const axes = [
  { value: 'x', label: 'X' },
  { value: 'y', label: 'Y' },
  { value: 'z', label: 'Z' },
] as const;
type Axis = (typeof axes)[number]['value'];

/**
 * The quick section of a slice (B3): which axis it cuts and where along it, the two things a person moves; the rest is
 * the form's. Only in grid mode (frame and plane slices place it by their own params, in the form).
 */
function SlicePlane(props: { mock: VolumeMock; id: string }) {
  const { mock: m, id } = props;
  const repr = m.repr(id);
  const v = m.volume(repr.value!.volume)!;
  const count = (a: Axis) => v.grid[a === 'x' ? 0 : a === 'y' ? 1 : 2];
  const dim = derive(repr, (r) => {
    const d = r?.params.dimension as { name: string; params: number } | undefined;
    const name = (d && (['x', 'y', 'z'] as string[]).includes(d.name) ? d.name : 'x') as Axis;
    return { name, index: d && d.name === name ? d.params : 0 };
  });
  const grid = derive(repr, (r) => (r?.params.mode ?? 'grid') === 'grid');
  const set = (name: Axis, index: number) =>
    m.run('volume.set-representation', {
      representation: id,
      params: { dimension: { name, params: Math.max(0, Math.min(count(name) - 1, Math.round(index))) } },
    });
  return (
    <Show when={grid}>
      {() => {
        const position = (a: Axis) => ({
          position: PD.Numeric(
            dim.value.index,
            { min: 0, max: count(a) - 1, step: 1 },
            { label: 'Position', description: `The grid plane along ${a.toUpperCase()}, 0 to ${count(a) - 1}.` },
          ),
        });
        return (
          <ViewStack gap="blocks">
            <div class="msui-block" style="display: grid;">
              <Segmented
                label="Axis"
                valueLabel={derive(dim, (d) => d.name.toUpperCase())}
                options={axes}
                value={derive(dim, (d) => d.name)}
                onChange={(a) =>
                  set(
                    a as Axis,
                    Math.round((dim.value.index / Math.max(1, count(dim.value.name) - 1)) * (count(a as Axis) - 1)),
                  )
                }
              />
            </div>
            <For each={derive(dim, (d) => [d.name])} by={(a) => a}>
              {(a) => {
                const form = new ParamsFormModel(position(a), { position: dim.value.index } as never, {
                  onChange: (next) => set(a, (next as { position: number }).position),
                });
                watch([dim], () => {
                  if (dim.value.name === a) form.load({ position: dim.value.index } as never);
                });
                return <ParamsForm form={form} units={{ position: `of ${count(a)}` }} />;
              }}
            </For>
          </ViewStack>
        );
      }}
    </Show>
  );
}

function ReprInspector(props: { mock: VolumeMock; id: string }) {
  const { mock: m, id } = props;
  const repr = m.repr(id);
  // A type change makes the level or the curve here, in place; the form under it stays (its select keeps the focus).
  const kind = derive(repr, (r) => (r?.type === 'direct-volume' ? 'curve' : 'level'));
  return (
    <ViewStack>
      <Show when={derive(repr, (r) => r?.type === 'slice')}>{() => <SlicePlane mock={m} id={id} />}</Show>
      <For each={derive(kind, (k) => [k])} by={(k) => k}>
        {(k) => (k === 'curve' ? <Transfer mock={m} id={id} /> : <Level mock={m} id={id} />)}
      </For>
      <ChoiceForm mock={m} id={id} />
    </ViewStack>
  );
}

// --- A volume: its facts; a streamed channel says where it is streamed from ---

function VolumeInspector(props: { mock: VolumeMock; id: string }) {
  const { mock: m } = props;
  const v = m.volume(props.id)!;
  return (
    <ViewStack>
      <div class="msui-block" data-mock="facts">
        <span class="msui-label">
          {`${volumeFacts(v)} voxels · σ ${Number(v.stats.sigma.toPrecision(3))}${v.streamed ? ' · streamed around 1CBS' : ''}`}
        </span>
      </div>
      {v.streamed ? (
        // Its streaming settings are its structure's Density's (one request for both channels).
        <div class="msui-block">
          <Button size="sm" onClick={() => m.plugin.commands.run('scene.pick', { node: 'density' })}>
            Edit streaming in Density
          </Button>
        </div>
      ) : null}
    </ViewStack>
  );
}

// --- The structure's Density: the streaming form, the wait, the failure ---

const streamParams = {
  view: PD.Select<StreamView>(
    'auto',
    [
      ['auto', 'Auto'],
      ['selection', 'Selection'],
      ['camera', 'Camera target'],
      ['off', 'Off'],
    ],
    { label: 'View' },
  ),
  radius: PD.Numeric(5, { min: 1, max: 30, step: 1 }),
  detail: PD.Numeric(3, { min: 1, max: 6, step: 1 }),
  twoFofc: PD.Boolean(true, { label: '2Fo-Fc' }),
  fofc: PD.Boolean(true, { label: 'Fo-Fc' }),
};

function DensityInspector(props: { mock: VolumeMock }) {
  const { mock: m } = props;
  const form = new ParamsFormModel(streamParams, m.streaming.value as never, {
    onChange: (next, changed) =>
      m.run('volume.set-streaming', {
        structure: '1cbs',
        params: { [changed]: (next as Record<string, unknown>)[changed] } as Partial<StreamingParams>,
      }),
  });
  return (
    <ViewStack>
      <ParamsForm form={form} units={{ radius: 'Å' }} />
      <Show when={derive(m.phase, (p) => p === 'waiting')}>
        {() => (
          <div data-mock="waiting">
            <div class="msui-block">
              <Skeleton height="96px" />
            </div>
            <ViewEmpty>Waiting for density</ViewEmpty>
          </div>
        )}
      </Show>
      {/* A failed stream is posted to the status line with Retry and Show (B9); the Density row keeps its mark. */}
    </ViewStack>
  );
}

// --- The inspector of the picked row ---

function NodeInspector(props: { mock: VolumeMock; id: string }) {
  const { mock: m, id } = props;
  const repr = m.repr(id).value;
  const volume = m.volume(id);
  const eye = (visible: () => boolean, node: string) => () => (
    <Button
      variant="ghost"
      size="sm"
      title="Show or hide"
      icon={
        <Show when={derive([m.reprs, m.hidden], () => visible())} fallback={() => <Icon name="eye-off" />}>
          {() => <Icon name="eye" />}
        </Show>
      }
      onClick={() => m.run('volume.set-visibility', { node, visible: !visible() })}
    />
  );
  if (repr) {
    return (
      <Frame
        title={reprLabel(repr.type)}
        kind="Volume representation"
        actions={eye(() => !!m.repr(id).value?.visible, id)}
        view={() => <ReprInspector mock={m} id={id} />}
      />
    );
  }
  if (volume) {
    return (
      <Frame
        title={volume.label}
        kind="Volume"
        actions={eye(() => !m.hidden.value.has(id), id)}
        view={() => <VolumeInspector mock={m} id={id} />}
      />
    );
  }
  if (id === 'density') {
    return (
      <Frame
        title="Density"
        kind="Density streaming"
        actions={eye(() => !m.hidden.value.has(id), id)}
        view={() => <DensityInspector mock={m} />}
      />
    );
  }
  return <Frame title="Inspector" view={() => <ViewEmpty>Edited in the Scene mock.</ViewEmpty>} />;
}

export interface VolumePanelProps {
  mock: VolumeMock;
  width: number;
  inspectorHeight?: number;
}

/** The Scene view with the volumes: the toolbar and the tree, then the inspector of the picked row. */
export function VolumePanel(props: VolumePanelProps) {
  const { mock: m } = props;
  // The Scene mock's toolbar takes its context; it uses the plugin, the search and `run` only.
  const ctx = {
    plugin: m.plugin,
    query: m.query,
    run: (id: string, a: unknown) => m.run(id, a),
  } as unknown as SceneCtx;
  // The title follows the picked node's type: a type change re-makes the inspector's header.
  const key = derive([m.picked, m.reprs], (p, rs) => (p ? [`${p}:${rs.find((r) => r.id === p)?.type ?? ''}`] : []));
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      data-mock="volume-panel"
      data-scene-panel=""
      data-tip-edge="right"
      style={`display: flex; flex-direction: column; flex: none; width: ${props.width}px; max-width: 100%; min-height: 0; position: relative;`}
    >
      <Frame
        title="Scene"
        fill
        closable
        view={() => (
          <>
            <div style="flex: 1; min-height: 0; display: flex; flex-direction: column;">
              <Frame
                title="Scene"
                head="none"
                fill
                view={() => (
                  <>
                    <SceneToolbar ctx={ctx} />
                    <VolumeTree mock={m} />
                  </>
                )}
              />
            </div>
            <section
              aria-label="Inspector"
              style={`height: ${props.inspectorHeight ?? 420}px; flex: none; display: flex; flex-direction: column;`}
            >
              <For
                each={key}
                by={(k) => k}
                fallback={() => (
                  <Frame title="Inspector" view={() => <ViewEmpty>Pick a row to edit it here.</ViewEmpty>} />
                )}
              >
                {(k) => <NodeInspector mock={m} id={k.slice(0, k.lastIndexOf(':'))} />}
              </For>
            </section>
          </>
        )}
      />
    </div>
  );
}
