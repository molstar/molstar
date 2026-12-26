/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The volume inspectors' views (viewer › Volume › Inspector), the chunk Scene loads on the first open of a volume's,
// a volume representation's, a channel's or a Density row: they draw `volume-inspector.ts`'s models with
// `@molstar/ui`'s controls (the iso level over the histogram, the transfer function, the color picker in place, the
// type strip, forms), and draw no control of their own.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { ColorLists } from '@molstar/core/util/color/lists';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PresetsButton } from '@molstar/ui/forms/params/presets';
import { Button } from '@molstar/ui/components/button/button';
import { ViewContent } from '@molstar/ui/components/content/view-content';
import type { ContentState } from '@molstar/ui/components/content/content-state';
import { type LevelUnit, LevelUnits } from '../../parts/iso-level/units.js';
import { IsoLevelControl } from '../../parts/iso-level/iso-level.js';
import { FormGroup } from '@molstar/ui/components/field/row';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { Skeleton } from '@molstar/ui/components/skeleton/skeleton';
import { ColorButton } from '@molstar/ui/components/swatches/color-button';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { TransferFunction, type TransferPalette } from '@molstar/ui/components/transfer-function/transfer-function';
import { For, onCleanup, Show, watch } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewEmpty, ViewStack } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import type { IconOrNode } from '@molstar/ui/components/icon/icon';
import type { Ref, StructResult } from '@molstar/struct-plugin';
import type { NodeInspector } from '../scene/scene-inspector.js';
import {
  type Axis,
  DensityModel,
  type DensityGroup,
  densityWords,
  VolumeReprModel,
  volumeFacts,
} from './volume-inspector.js';
import { serviceWords } from './volume-words.js';
import type { DensityRows } from './density-rows.js';
import type { VolumeRows } from './volume-rows.js';
import type { EditRunOptions } from '../run-options.js';

type Run = (id: string, args?: object, options?: EditRunOptions) => Promise<StructResult>;

const AxisOptions = [
  { value: 'x' as Axis, label: 'X' },
  { value: 'y' as Axis, label: 'Y' },
  { value: 'z' as Axis, label: 'Z' },
];

/** The color lists the themes use (`@molstar/core`'s `ColorLists`) as the curve's palettes. */
const Palettes: readonly TransferPalette[] = Object.values(ColorLists).map((l) => ({
  label: l.label,
  colors: l.list.map((e) => (Array.isArray(e) ? e[0] : e) as number),
  sequential: l.type !== 'qualitative',
}));

/** A slice's plane: Axis (X | Y | Z) and Position (a slider and a field, of the grid's planes along it). */
function SlicePlane(props: { m: VolumeReprModel }) {
  const { m } = props;
  // shown while there is a slice, never remade by its value: each move of a drag is a new one, and a row remade
  // mid-drag cancels the press's transaction (params §4)
  return (
    <Show when={derive(m.slice, (s) => s !== undefined)}>
      {() => (
        <ViewStack gap="blocks">
          <div class="msui-block" style="display: grid;">
            <Segmented
              label="Axis"
              options={AxisOptions}
              value={derive(m.slice, (s) => s?.axis)}
              onChange={(a) => m.setAxis(a)}
            />
          </div>
          <For each={derive(m.slice, (s) => (s ? [`${s.axis}:${s.count}`] : []))} by={(k) => k}>
            {() => {
              const s = m.slice.value!;
              const form = new ParamsFormModel(
                {
                  position: PD.Numeric(
                    s.index,
                    { min: 0, max: s.count - 1, step: 1 },
                    { label: 'Position', description: `The grid plane along ${s.axis.toUpperCase()}.` },
                  ),
                },
                { position: s.index } as never,
                // the slider's press to its release one transaction on the node's plane (one step)
                { transactions: { begin: () => m.positionEdit() } },
              );
              watch([m.slice], () => {
                const now = m.slice.value;
                if (now && now.axis === s.axis) form.load({ position: now.index } as never);
              });
              return <ParamsForm form={form} units={{ position: `of ${s.count}` }} />;
            }}
          </For>
        </ViewStack>
      )}
    </Show>
  );
}

/**
 * A level's row under its histogram (a map's, each streamed channel's): its color tile, its name, its value in the other
 * unit, and a field in the unit shown that moves with the marker (a drag shown at once); a typed value one step, text
 * that is no number put back.
 */
function LevelRow(props: {
  icon: IconOrNode;
  label: ReadonlyState<string> | string;
  /** The field's accessible name. */
  field: string;
  text: ReadonlyState<string>;
  other: ReadonlyState<string>;
  unit: ReadonlyState<LevelUnit>;
  setText(raw: string): boolean;
  /** A streamed channel's name (`data-density-level`). */
  channel?: string;
}) {
  const text = new State(props.text.value);
  watch([props.text], () => text.set(props.text.value));
  const commit = (raw: string) => {
    if (!props.setText(raw)) {
      // text that is no number: the field shows the level again
      text.set('');
      text.set(props.text.value);
    }
  };
  return (
    <ViewRow
      icon={props.icon}
      label={props.label}
      description={props.other}
      data-density-level={props.channel}
      trailing={
        <>
          <span
            style="display: grid; width: calc(14 * var(--msui-unit));"
            onFocusOut={(e: FocusEvent) => commit((e.target as HTMLInputElement).value)}
          >
            <TextInput size="sm" value={text} onSubmit={commit} aria-label={props.field} />
          </span>
          {/* the unit keeps its place in either unit, so the field never moves */}
          <span
            class="msui-label"
            aria-hidden={derive(props.unit, (u) => (u === 'sigma' ? undefined : 'true'))}
            style={derive(props.unit, (u) => (u === 'sigma' ? '' : 'visibility: hidden;'))}
          >
            σ
          </span>
        </>
      }
    />
  );
}

/** The level: the histogram with its marker (the volume's other levels quiet), then its row. */
function Level(props: { m: VolumeReprModel }) {
  const { m } = props;
  return (
    <Show when={derive(m.level, (l) => l !== undefined)}>
      {() => (
        <ViewStack gap="blocks">
          <IsoLevelControl
            stats={derive(m.info, (v) => v?.stats)}
            histogram={derive(m.info, (v) =>
              v ? { min: v.stats.min, max: v.stats.max, counts: v.histogram } : undefined,
            )}
            levels={m.levels}
            unit={m.unit}
            onChange={(id, value) => m.moveLevel(id, value)}
            gesture={{ begin: () => {}, commit: () => void m.commitLevel(), cancel: () => void m.cancelLevel() }}
          />
          <div data-volume-level="">
            <LevelRow
              icon={
                <ColorButton
                  colors={m.tile}
                  label="Color"
                  value={m.i.uniform}
                  onChange={(c) => m.setColor(c)}
                  gesture={m.i.press}
                />
              }
              label={derive(m.i.type, (t) => m.i.types.find((x) => x.value === t)?.label ?? t ?? '')}
              field="Level"
              text={m.levelText}
              other={m.otherUnit}
              unit={m.unit}
              setText={(raw) => m.setLevelText(raw)}
            />
          </div>
        </ViewStack>
      )}
    </Show>
  );
}

/** A direct volume's transfer function: its curve over the histogram, its presets and palettes. */
function Transfer(props: { m: VolumeReprModel }) {
  const { m } = props;
  return (
    <Show when={derive(m.info, (v) => v?.stats)}>
      {(stats) => (
        <TransferFunction
          stats={stats}
          histogram={derive(m.info, (v) =>
            v ? { min: v.stats.min, max: v.stats.max, counts: v.histogram } : undefined,
          )}
          points={m.points}
          units={LevelUnits}
          unit={m.unit}
          logMin={1e-3}
          presets={{ list: m.presets, button: PresetsButton }}
          palettes={Palettes}
          onChange={(points) => m.changePoints(points)}
          gesture={{ begin: () => {}, commit: () => void m.commitPoints(), cancel: () => void m.cancelPoints() }}
        />
      )}
    </Show>
  );
}

/** A volume representation's own section: its slice plane, then its level or its curve (the quick section above). */
export function VolumeReprBody(props: { i: NodeInspector; rows: VolumeRows; run: Run }) {
  const m = new VolumeReprModel(props.i, props.rows, props.run);
  onCleanup(() => m.dispose());
  return (
    <ViewStack gap="blocks">
      <SlicePlane m={m} />
      <For each={derive(m.isCurve, (c) => [c])} by={(c) => c}>
        {(curve) => (curve ? <Transfer m={m} /> : <Level m={m} />)}
      </For>
    </ViewStack>
  );
}

/** A map's facts (grid, voxel size, σ), one muted line. */
export function VolumeFacts(props: { id: Ref; rows: VolumeRows }) {
  const info = props.rows.info(props.id);
  return (
    <div class="msui-block" data-volume-facts="">
      <span class="msui-label">{derive(info, (v) => (v ? volumeFacts(v) : ''))}</span>
    </div>
  );
}

/**
 * A streamed channel's inspector (viewer › Volume › Density): its level on its values' histogram (the group's other
 * level quiet), its color, opacity and wireframe (its eye is the header's), where it streams from, and a line to what
 * its Density sets.
 */
export function ChannelView(props: { structure: Ref; id: Ref; rows: DensityRows; openDensity(): void }) {
  const m = new DensityModel(props.rows, props.structure);
  const name = derive(m.state, (s) => s?.channels.find((c) => c.ref === props.id)?.name);
  return (
    <ViewStack gap="sections">
      <For each={derive(name, (n) => (n ? [n] : []))} by={(n) => n}>
        {(n) => (
          <>
            <For each={derive(m.groupKeys, () => m.groupFor(n) ?? [])} by={(k) => k}>
              {(k) => <DensityLevels m={m} group={m.groupOf(k)!} only={n} />}
            </For>
            <ChannelForm m={m} name={n} />
          </>
        )}
      </For>
      <ViewStack gap="blocks">
        <div class="msui-block" data-volume-facts="">
          <span class="msui-label" data-tip={derive(m.state, (s) => s?.server)}>
            {derive(m.state, (s) => (s ? `Streamed from ${serviceWords(s.server)} · ${s.entry ?? ''}` : ''))}
          </span>
        </div>
        <div class="msui-block">
          <Button
            variant="ghost"
            size="sm"
            icon="cloud"
            title="The region, the detail and every level"
            data-density-open=""
            onClick={() => props.openDensity()}
          >
            {derive(m.state, (s) => `Density: ${densityWords(s)} ›`)}
          </Button>
        </div>
      </ViewStack>
    </ViewStack>
  );
}

/**
 * A group's levels over its values' axis (the region's histogram in the well): the channels' markers, a drag one run at
 * its release; then a row per channel with its level's field (a map's level row's). `only`: one channel's own, the
 * others' markers quiet and held.
 */
function DensityLevels(props: { m: DensityModel; group: DensityGroup; only?: string }) {
  const { m, group, only } = props;
  return (
    <ViewStack gap="blocks">
      <IsoLevelControl
        title={group.label}
        stats={group.stats}
        histogram={m.histogramOf(group)}
        levels={m.levelsOf(group, only)}
        unit={m.unit}
        // the unit is every level's: one switch, on the first histogram
        unitSwitch={only !== undefined || derive(m.groupKeys, (keys) => m.groupOf(keys[0])?.label === group.label)}
        onChange={(id, value) => {
          if (only === undefined || id === only) m.moveLevel(id, value);
        }}
        gesture={{
          begin: () => {},
          commit: () => void m.commitLevels(group),
          cancel: () => void m.cancelLevels(group),
        }}
      />
      <div data-volume-level="">
        {group.channels
          .filter((c) => only === undefined || c.name === only)
          .map((c) => (
            <LevelRow
              icon={<ColorButton label={`Color of ${c.label}`} {...m.colorField(c.name)} />}
              // one channel's alone: its name is the histogram's title already
              label={only === undefined && group.channels.length > 1 ? c.label : 'Level'}
              field={`${c.label} level`}
              text={m.levelText(c.name)}
              other={m.otherUnit(c.name)}
              unit={m.unit}
              setText={(raw) => m.setLevelText(c.name, raw)}
              channel={c.name}
            />
          ))}
      </div>
    </ViewStack>
  );
}

/**
 * A channel's form, keyed by its name (never by a value it edits: viewer › Volume › Density): the model's one form for
 * the channel, loaded in place as the stream moves, so the control under a drag stays the same element.
 */
function ChannelForm(props: { m: DensityModel; name: string }) {
  const { m, name } = props;
  const form = m.channelForm(name);
  watch([m.channel(name)], () => m.loadChannel(name));
  return (
    <div data-density-channel={name} style="display: grid;">
      <ParamsForm form={form} units={{ level: 'σ' }} />
    </div>
  );
}

/**
 * The structure's Density under its header (viewer › Volume › Density): off or none, said (why it failed, turning it on
 * and Retry are the header's); on, the region and the levels.
 */
export function DensityBody(props: { structure: Ref; rows: DensityRows }) {
  const m = new DensityModel(props.rows, props.structure);
  const failed = derive(props.rows.why(props.structure), (why) => why !== undefined);
  const content = derive([m.state, m.starting], (s, starting): ContentState<true> => {
    if (starting) return { state: 'loading', what: 'Fetching the density…' };
    if (!s) return { state: 'loading' };
    if (s.on) return { state: 'ready', value: true };
    return s.offered
      ? { state: 'off', offer: 'Streaming is off. The map around what is focused, streamed from the volume server.' }
      : { state: 'unavailable', why: 'This structure has no density to stream.' };
  });
  return (
    <Show when={derive(failed, (f) => !f)}>
      {() => <ViewContent state={content}>{() => <DensityOn m={m} rows={props.rows} />}</ViewContent>}
    </Show>
  );
}

function DensityOn(props: { m: DensityModel; rows: DensityRows }) {
  const { m } = props;
  const form = m.formFor(m.state.value!);
  watch([m.state], () => {
    const s = m.state.value;
    if (s?.on) form.load({ view: s.view ?? 'auto', radius: s.radius ?? 5, detail: s.detail ?? 0 } as never);
  });
  const boxifying = props.rows.boxifying(m.structure);
  const waiting = derive(m.state, (s) => s?.state === 'waiting');
  return (
    <ViewStack gap="sections">
      <Show
        when={waiting}
        fallback={() => (
          <For each={m.groupKeys} by={(k) => k}>
            {(k) => {
              const g = m.groupOf(k);
              return g ? <DensityLevels m={m} group={g} /> : null;
            }}
          </For>
        )}
      >
        {() => (
          <div data-volume-waiting="">
            <div class="msui-block">
              <Skeleton height="96px" />
            </div>
            <ViewEmpty>Waiting for density</ViewEmpty>
          </div>
        )}
      </Show>
      {/* what is changed most first (the levels), then the region streamed */}
      <FormGroup>
        <ParamsForm form={form} units={{ radius: 'Å' }} />
        <Show when={m.canBoxify}>
          {() => (
            <Button
              size="sm"
              data-density-boxify=""
              title="Keep the region streamed now, whatever the focus does next"
              action={boxifying}
              labelled
            />
          )}
        </Show>
      </FormGroup>
    </ViewStack>
  );
}
