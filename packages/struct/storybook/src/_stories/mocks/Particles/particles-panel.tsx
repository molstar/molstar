/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Scene view with particle lists (views.md, Scene; Particles): the toolbar and the tree, then the inspector of the
// picked row at a fixed height. A list's inspector: its facts, its targets (the quick section: what the particles stand
// for), then its source form, its playback (frames) or its tiles (a pack). A representation's: the type strip, the
// color swatches, opacity and size, then the full form (Type, Color theme, Size theme). A unit cell's: color and
// opacity. `@molstar/ui`'s controls throughout; every edit runs a `particles.*` command.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Color } from '@molstar/core/util/color/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Button } from '@molstar/ui/components/button/button';
import { colorToHex } from '@molstar/ui/components/color/color-picker';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { Legend } from '@molstar/ui/components/legend/legend';
import { ParamsForm } from '@molstar/ui/components/params/params-form';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { Swatches, type SwatchOption } from '@molstar/ui/components/swatches/swatches';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { type Child, For, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewEmpty, ViewHeading, ViewRow, ViewStack } from '@molstar/ui/shell/view-frame';
import { Docked } from '../../support/docked.js';
import type { SceneCtx } from '../../support/scene-mock/context.js';
import { Frame } from '../../support/scene-mock/inspector.js';
import { SceneToolbar } from '../../support/scene-mock/toolbar.js';
import { big, formatLabel, type ListData, ParticlesMock, type Repr, type TargetData } from './particles-model.js';
import {
  cellParams,
  colorThemeLabel,
  colorThemeList,
  colorThemeParams,
  Dark2,
  defaultsOf,
  playbackParams,
  type ReprType,
  RedWhiteBlue,
  reprTypes,
  sizeThemeList,
  sizeThemeParams,
  sourceParams,
  tilesParams,
  typeParams,
} from './particles-params.js';
import { ParticlesTree } from './particles-tree.js';

/** A self-describing block (a strip under its caption) on the text column: `@molstar/ui`'s `.msui-block`. */
function Block(props: { children: Child }) {
  return (
    <div class="msui-block" style="display: grid;">
      {props.children}
    </div>
  );
}

/** A form over values that follows them (an undo, another command), except while the person edits it (EC-42). */
function followingForm(
  params: PD.Params,
  values: () => Record<string, unknown>,
  deps: readonly ReadonlyState<unknown>[],
  onChange: (next: Record<string, unknown>, changed: string) => void,
  units?: Record<string, string>,
) {
  let host: HTMLElement | undefined;
  let applying = false;
  const form = new ParamsFormModel(params, { ...defaultsOf(params), ...values() } as never, {
    onChange: (next, changed) => {
      applying = true;
      try {
        onChange(next as Record<string, unknown>, changed);
      } finally {
        applying = false;
      }
    },
  });
  watch(deps, () => {
    if (applying || host?.contains(document.activeElement)) return;
    form.load({ ...defaultsOf(params), ...values() } as never);
  });
  return (
    <div ref={(el: HTMLElement) => (host = el)}>
      <ParamsForm form={form} units={units} />
    </div>
  );
}

// --- A list: facts, targets, the source form, playback or tiles ---

const range = (a: { min: number; max: number }) =>
  Number.isInteger(a.min) && Number.isInteger(a.max)
    ? `${a.min} – ${a.max}`
    : `${a.min.toFixed(2)} – ${a.max.toFixed(2)}`;

function Facts(props: { mock: ParticlesMock; id: string }) {
  const { mock: m, id } = props;
  const rows = derive([m.lists, m.targets, ...(m.frames.has(id) ? [m.frames.get(id)!.index] : [])], () => {
    const l = m.list(id);
    if (!l) return [] as [string, string][];
    const out: [string, string][] = [
      ['Particles', l.tiled ? `${big(l.tiled.total)} in ${l.tiled.tiles} tiles` : big(m.countOf(l))],
      ['Format', formatLabel(l.format)],
      ['Orientations', l.orientations ? 'yes' : 'none'],
    ];
    if (l.frames)
      out.push([
        'Frames',
        `${l.frames.length} · ${big(l.frames[0])} to ${big(l.frames[l.frames.length - 1])} particles`,
      ]);
    if (l.entities) out.push(['Entities', big(l.entities)]);
    if (l.compartments) out.push(['Compartments', big(l.compartments)]);
    if (l.fibers) out.push(['Fibers', big(l.fibers)]);
    for (const a of l.attributes) out.push([a.label, range(a)]);
    if (l.cell) out.push(['Cell', `${l.cell.join(' × ')} Å`]);
    return out;
  });
  return (
    <div>
      <For each={rows} by={(r) => r[0]}>
        {(r) => (
          <ViewRow plain label={r[0]} description={derive(rows, (rs) => rs.find((x) => x[0] === r[0])?.[1] ?? '')} />
        )}
      </For>
    </div>
  );
}

const targetIcon = (t: TargetData): IconName => (t.state === 'failed' ? 'triangle-alert' : 'structure');

/** The list's targets (F-PART-2): each a row; the picked one's source under them: a PDB id or a URL, or a file. */
function Targets(props: { mock: ParticlesMock; id: string }) {
  const { mock: m, id } = props;
  const l0 = m.list(id)!;
  const all = derive(m.targets, (ts) => ts[id] ?? []);
  const picked = new State(all.value[0]?.id ?? 0);
  const showAll = new State(false);
  const limit = 8; // `viewerSpec.scene.showAllAfter`
  const shown = derive([all, showAll], (ts, s) => (s ? ts : ts.slice(0, limit)));
  const text = new State('');
  // One target (not a pack's): only the source field, named by its source once set (F-PART-2).
  const single = !l0.tiled && all.value.length === 1;
  const set = (raw: string) => {
    const v = raw.trim();
    if (!v) return;
    const source = /^[0-9][a-z0-9]{3}$/i.test(v) ? { pdb: v } : { url: v };
    m.run('particles.set-targets', { ref: id, targets: [{ target: picked.value, source }] });
    if (!single) text.set('');
  };
  // One target: the field holds its source once set, so the list names it ("4V4Q").
  if (single) {
    const name = () => (all.value[0].state === 'none' ? '' : all.value[0].source.label.split(' · ')[0]);
    text.set(name());
    watch([all], () => text.set(name()));
  }
  return (
    <ViewStack gap="blocks">
      <div role="listbox" aria-label="Targets" hidden={single}>
        <For each={shown} by={(t) => t.id}>
          {(t0) => {
            const t = derive(all, (ts) => ts.find((x) => x.id === t0.id) ?? t0);
            return (
              <ViewRow
                role="option"
                tabIndex={0}
                aria-selected={derive(picked, (p) => String(p === t0.id))}
                onClick={() => picked.set(t0.id)}
                icon={
                  <For each={derive(t, (x) => [targetIcon(x)])} by={(n) => n}>
                    {(n) => <Icon name={n} />}
                  </For>
                }
                label={t0.name}
                description={derive(t, (x) => (x.state === 'failed' ? `${x.source.label} · failed` : x.source.label))}
                trailing={
                  <Show
                    when={derive(t, (x) =>
                      x.state === 'loading' ? 'loading' : x.state === 'failed' ? x.why : undefined,
                    )}
                  >
                    {(s) => (
                      <span data-tip={s === 'loading' ? 'Loading' : s}>
                        <Icon
                          name={s === 'loading' ? 'loader-circle' : 'circle-alert'}
                          size={12}
                          label={s === 'loading' ? 'Loading' : s}
                        />
                      </span>
                    )}
                  </Show>
                }
              />
            );
          }}
        </For>
        <Show when={derive([all, showAll], (ts, s) => (!s && ts.length > limit ? ts.length : undefined))}>
          {(n) => (
            <ViewRow
              icon="list"
              label={`Show all (${n})`}
              role="option"
              tabIndex={0}
              onClick={() => showAll.set(true)}
            />
          )}
        </Show>
      </div>
      {l0.tiled ? (
        <ViewRow plain label="Set by the pack" description="read with its tiles" />
      ) : (
        // data-layout-skip: this mock is retired by the PARTICLES lane (its source field has no label column)
        <ViewRow
          plain
          data-layout-skip=""
          label={
            single
              ? derive(all, (ts) => (ts[0].state === 'none' ? 'Source' : ts[0].source.label.split(' · ')[0]))
              : 'Source of the picked target'
          }
          description={derive(all, (ts) => (single && ts[0].state === 'failed' ? 'failed' : ''))}
          content={
            <TextInput
              size="sm"
              value={text}
              onInput={(v) => text.set(v)}
              onSubmit={set}
              placeholder="PDB id or URL"
              aria-label="PDB id or URL"
            />
          }
          trailing={
            <>
              {/* Not row actions: the field's own buttons, always shown (`rowState`; a gap in the notes). */}
              <Button size="xs" rowState onClick={() => set(text.value)}>
                Set
              </Button>
              <Button
                size="xs"
                variant="ghost"
                rowState
                title="Open file…"
                icon={<Icon name="upload" />}
                onClick={() =>
                  m.run('particles.set-targets', {
                    ref: id,
                    targets: [{ target: picked.value, source: { file: 'ribosome.pdb' } }],
                  })
                }
              />
            </>
          }
        />
      )}
    </ViewStack>
  );
}

function SourceForm(props: { mock: ParticlesMock; id: string }) {
  const { mock: m, id } = props;
  const l = m.list(id)!;
  const params = sourceParams(l.format, {
    tomograms: l.perTomogram ? Object.keys(l.perTomogram) : undefined,
    types: l.format === 'simularium' ? ['actin', 'Arp2/3', 'capping protein'] : undefined,
  });
  return followingForm(
    params,
    () => m.list(id)?.source ?? {},
    [m.lists],
    (next, changed) => m.run('particles.set-source', { ref: id, params: { [changed]: next[changed] } }),
    { pixelSize: 'Å', particleRadius: 'Å', scale: '×' },
  );
}

function Playback(props: { mock: ParticlesMock; id: string }) {
  const { mock: m, id } = props;
  const f = m.frames.get(id)!;
  return followingForm(
    playbackParams,
    () => ({ mode: f.mode.value, secondsPerPass: f.seconds.value }),
    [f.mode, f.seconds],
    (next, changed) => m.run('particles.set-options', { ref: id, [changed]: next[changed] }),
    { secondsPerPass: 's' },
  );
}

function Tiles(props: { mock: ParticlesMock; id: string }) {
  const { mock: m, id } = props;
  const l = m.list(id)!;
  const line = derive(m.tiles, (t) =>
    t.inView ? `${t.loaded} of ${t.inView} in view loaded · ${big(t.drawn)} drawn` : 'Waiting for the first tiles',
  );
  return (
    <ViewStack gap="blocks">
      <div>
        <ViewRow
          plain
          label="Tiles"
          description={`${l.tiled?.tiles ?? 0}, ${big(Math.round((l.tiled?.total ?? 0) / (l.tiled?.tiles || 1)))} particles each`}
        />
        <ViewRow plain label="Now" description={line} />
      </div>
      {followingForm(
        tilesParams,
        () => m.tileSettings.value,
        [m.tileSettings],
        (next, changed) => m.run('particles.set-tiles', { ref: id, [changed]: next[changed] }),
      )}
    </ViewStack>
  );
}

function ListInspector(props: { mock: ParticlesMock; id: string }) {
  const { mock: m, id } = props;
  const l = m.list(id)!;
  return (
    <ViewStack>
      <Facts mock={m} id={id} />
      <ViewHeading>{(m.targets.value[id] ?? []).length === 1 ? 'Target' : 'Targets'}</ViewHeading>
      <Targets mock={m} id={id} />
      <ViewHeading>Source</ViewHeading>
      <SourceForm mock={m} id={id} />
      {m.frames.has(id) ? (
        <>
          <ViewHeading>Playback</ViewHeading>
          <Playback mock={m} id={id} />
        </>
      ) : null}
      {l.tiled ? (
        <>
          <ViewHeading>Tiles</ViewHeading>
          <Tiles mock={m} id={id} />
        </>
      ) : null}
    </ViewStack>
  );
}

// --- A representation: the quick section, then the full form ---

const themeColors: Record<string, string[]> = {
  'particle-index': Dark2.slice(0, 5).map(colorToHex),
  'particle-entity': [0x4e79a7, 0xf28e2b, 0x59a14f, 0xe15759].map(colorToHex),
  'particle-compartment': [0x76b7b2, 0xedc948, 0xb07aa1].map(colorToHex),
  'particle-hierarchy': [0x4e79a7, 0x6f96c4, 0xf28e2b, 0xf5a55a].map(colorToHex),
  'particle-attribute': RedWhiteBlue.map(colorToHex),
};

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

/** The full form: Type, Color theme, Size theme, each a select of every choice with its params button. */
function ChoiceForm(props: { mock: ParticlesMock; id: string }) {
  const { mock: m, id } = props;
  const repr = m.repr(id);
  const l = m.list(repr.value!.list)!;
  const colorCase = (k: string) => colorThemeParams(k, l.attributes);
  const params = {
    type: mapped(
      reprTypes.map((t): [string, string] => [t.value, t.label]),
      (t) => typeParams(t as ReprType),
      'Type',
      repr.value!.type,
    ),
    colorTheme: mapped(colorThemeList, colorCase, 'Color theme', repr.value!.color.name),
    sizeTheme: mapped(sizeThemeList, (k) => sizeThemeParams[k], 'Size theme', repr.value!.size.name),
  };
  const valueOf = (r: Repr) => ({
    type: { name: r.type, params: { ...defaultsOf(typeParams(r.type)), ...r.params } },
    colorTheme: { name: r.color.name, params: { ...defaultsOf(colorCase(r.color.name)), ...r.color.params } },
    sizeTheme: { name: r.size.name, params: { ...defaultsOf(sizeThemeParams[r.size.name]), ...r.size.params } },
  });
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
            const res = m.run('particles.set-representation', { ref: id, type: next.type.name });
            if (!res.ok) form.load(valueOf(r) as never);
            return;
          }
          const delta = changedOnly(typeParams(r.type), next.type.params, cur.type.params);
          if (Object.keys(delta).length) m.run('particles.set-representation', { ref: id, params: delta });
        } else if (changed === 'colorTheme' || changed === 'sizeTheme') {
          m.run('particles.set-representation', { ref: id, params: { [changed]: next[changed] } });
        }
      } finally {
        applying = false;
      }
    },
  });
  watch([repr], () => {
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

function ReprInspector(props: { mock: ParticlesMock; id: string; narrow?: boolean }) {
  const { mock: m, id } = props;
  const repr = m.repr(id);
  const l = m.list(repr.value!.list)!;
  const type = derive(repr, (r) => r?.type ?? 'spacefill');
  const theme = derive(repr, (r) => r?.color.name ?? 'particle-index');
  const swatches: SwatchOption<string>[] = colorThemeList.map(([value, label]) => ({
    value,
    label,
    colors: themeColors[value] ?? [],
    dot: value === 'uniform',
    disabled:
      value === 'particle-attribute' && !l.attributes.length
        ? 'No per-particle values in this list.'
        : value === 'particle-entity' && !l.entities && !m.targets.value[l.id]?.length
          ? 'No entities in this list.'
          : value === 'particle-compartment' && !l.compartments
            ? 'No compartments in this list.'
            : value === 'particle-hierarchy' && !(l.entities && l.compartments)
              ? 'No entities in compartments in this list.'
              : undefined,
  }));
  const uniform = derive(repr, (r) => (r?.color.name === 'uniform' ? (r.color.params.value as number) : 0x9e9e9e));
  const setUniform = (c: number) =>
    m.run('particles.set-representation', {
      ref: id,
      params: { colorTheme: { name: 'uniform', params: { value: Color(c) } } },
    });
  // Opacity in percent and the size theme's scale: the sliders touched most (B3).
  const quick = followingForm(
    {
      opacity: PD.Numeric(100, { min: 0, max: 100, step: 1 }),
      size: PD.Numeric(1, { min: 0.1, max: 10, step: 0.1 }),
    },
    () => {
      const r = repr.value!;
      const s = r.size.name === 'uniform' ? r.size.params.value : r.size.params.scale;
      return { opacity: Math.round(r.alpha * 100), size: (s as number) ?? 1 };
    },
    [repr],
    (next, changed) => {
      const r = repr.value!;
      if (changed === 'opacity') {
        m.run('particles.set-representation', { ref: id, params: { alpha: (next.opacity as number) / 100 } });
      } else {
        const key = r.size.name === 'uniform' ? 'value' : 'scale';
        m.run('particles.set-representation', {
          ref: id,
          params: { sizeTheme: { name: r.size.name, params: { ...r.size.params, [key]: next.size } } },
        });
      }
    },
    { opacity: '%', size: '×' },
  );
  const attribute = derive(repr, (r) => {
    if (r?.color.name !== 'particle-attribute') return undefined;
    const a = l.attributes.find((x) => x.column === r.color.params.attribute) ?? l.attributes[0];
    return a ? { a } : undefined;
  });
  return (
    <ViewStack>
      <ViewStack gap="blocks">
        <Block>
          <Segmented
            label="Type"
            options={reprTypes
              // Orientation is listed only for a list with orientations (EC-375); the others are disabled with why.
              .filter((t) => t.value !== 'orientation' || l.orientations)
              .map((t) => ({
                value: t.value as string,
                label: t.label,
                icon: t.icon,
                disabled: m.unavailable(l, t.value),
              }))}
            value={type}
            iconOnly
            size={props.narrow ? 'md' : 'lg'}
            onChange={(t) => m.run('particles.set-representation', { ref: id, type: t })}
          />
        </Block>
        <Block>
          <Swatches
            label="Color"
            valueLabel={derive(theme, colorThemeLabel)}
            options={swatches}
            value={theme}
            onChange={(t) =>
              m.run('particles.set-representation', {
                ref: id,
                params: { colorTheme: { name: t, params: defaultsOf(colorThemeParams(t, l.attributes)) } },
              })
            }
            color={{ value: uniform, onChange: setUniform }}
          />
        </Block>
        {/* An attribute theme's quick view: its column's range as a legend. */}
        <Show when={attribute}>
          {({ a }) => (
            <Block>
              <Legend
                ramps={[
                  {
                    stops: RedWhiteBlue.map((c, i) => ({ t: i / 2, color: colorToHex(c) })),
                    lo: range(a).split(' – ')[0],
                    hi: range(a).split(' – ')[1],
                    caption: a.label,
                  },
                ]}
              />
            </Block>
          )}
        </Show>
        {quick}
      </ViewStack>
      <ChoiceForm mock={m} id={id} />
    </ViewStack>
  );
}

function CellInspector(props: { mock: ParticlesMock; list: string }) {
  const { mock: m, list } = props;
  return followingForm(
    cellParams,
    () => {
      const c = m.cells.value[list];
      return c ? { color: Color(c.color), opacity: c.opacity } : {};
    },
    [m.cells],
    (next, changed) => m.run('particles.set-unit-cell', { ref: list, [changed]: next[changed] }),
    { opacity: '%' },
  );
}

// --- The inspector of the picked row ---

function NodeInspector(props: { mock: ParticlesMock; id: string; narrow?: boolean }) {
  const { mock: m, id } = props;
  const repr = m.repr(id).value;
  const eye = (visible: () => boolean, ref: string) => () => (
    <Button
      variant="ghost"
      size="sm"
      title="Show or hide"
      icon={
        <Show when={derive([m.reprs, m.hidden, m.cells], () => visible())} fallback={() => <Icon name="eye-off" />}>
          {() => <Icon name="eye" />}
        </Show>
      }
      onClick={() => m.run('particles.set-visibility', { ref, visible: !visible() })}
    />
  );
  if (repr) {
    // Titled by its list, as a structure representation by its component (B3); the type is the strip's caption.
    return (
      <Frame
        title={m.list(repr.list)?.label ?? ''}
        kind="Particle representation"
        actions={eye(() => !!m.repr(id).value?.visible, id)}
        view={() => <ReprInspector mock={m} id={id} narrow={props.narrow} />}
      />
    );
  }
  if (id.startsWith('cell:')) {
    const list = id.slice(5);
    return (
      <Frame
        title="Unit cell"
        kind={m.list(list)?.label ?? ''}
        actions={eye(() => !!m.cells.value[list]?.visible, id)}
        view={() => <CellInspector mock={m} list={list} />}
      />
    );
  }
  const l: ListData | undefined = m.list(id);
  if (l) {
    return (
      <Frame
        title={l.label}
        kind="Particles"
        actions={eye(() => !m.hidden.value.has(id), id)}
        view={() =>
          l.state === 'reading' ? <ViewEmpty>Reading {l.label}…</ViewEmpty> : <ListInspector mock={m} id={id} />
        }
      />
    );
  }
  return <Frame title="Inspector" view={() => <ViewEmpty>Pick a row to edit it here.</ViewEmpty>} />;
}

export interface ParticlesPanelProps {
  mock: ParticlesMock;
  width: number;
  inspectorHeight?: number;
  narrow?: boolean;
}

/** The Scene view with the particle lists: the toolbar and the tree, then the inspector of the picked row. */
export function ParticlesPanel(props: ParticlesPanelProps) {
  const { mock: m } = props;
  // The Scene mock's toolbar takes its context; it uses the plugin, the search and `run` only.
  const ctx = {
    plugin: m.plugin,
    query: m.query,
    run: (id: string, a: unknown) => m.run(id, a),
  } as unknown as SceneCtx;
  // A list's inspector is made again when it is read (its state) and a representation's when its type changes (its
  // title is its list's, so the strip keeps the focus: EC-38).
  const key = derive([m.picked, m.lists], (p, ls) => (p ? [`${p}:${ls.find((l) => l.id === p)?.state ?? ''}`] : []));
  return (
    <Docked width={props.width} data={{ mock: 'particles-panel', 'scene-panel': '' }}>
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
                    <ParticlesTree mock={m} />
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
                {(k) => <NodeInspector mock={m} id={k.slice(0, k.lastIndexOf(':'))} narrow={props.narrow} />}
              </For>
            </section>
          </>
        )}
      />
    </Docked>
  );
}
