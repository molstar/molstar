/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Sequence node's inspector (viewer › Sequence, Inspector): its header (Sequence, the facts muted, the eye), then
// the style, the letters and the chains (All or None as a strip, the checklist searched by chain id, virtual for a
// structure of 1,000 chains, and Every chain apart), then follow and the legend, then the tracks (an eye each,
// "N hidden", Show all). Every control a command through `SequenceInspectorModel`. In the group inspectors' chunk
// (`inspectors.ts`): loaded at the first pick of a Sequence row.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { VirtualList } from '@molstar/ui/components/virtual-list/virtual-list';
import { type Child, For, onCleanup, Show } from '@molstar/ui/dom';
import { PinnedHeader, SwitchRow, ViewRow, ViewStack } from '@molstar/ui/shell/view-frame';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { SequenceChain, SequenceStyle } from '@molstar/struct-plugin/default';
import {
  type ChainsMode,
  LetterSchemes,
  SequenceInspectorModel,
  StyleOptions,
  type TrackRow,
} from './sequence-inspector-model.js';

/** The checklist's height (px): seven rows, then it scrolls (a long list never pushes the tracks away). */
export const ChecklistHeightPx = 7 * 24;

/** An eye button: its state shown, a hidden one stays (a row state). */
function Eye(props: { visible: ReadonlyState<boolean>; label: MaybeLabel; onClick(): void }) {
  return (
    <Button
      variant="ghost"
      size="xs"
      title={props.label}
      aria-label={props.label}
      rowState={derive(props.visible, (v) => !v)}
      onClick={(e: MouseEvent) => {
        e.stopPropagation();
        props.onClick();
      }}
      icon={
        <Show when={props.visible} fallback={() => <Icon name="eye-off" />}>
          {() => <Icon name="eye" />}
        </Show>
      }
    />
  );
}

type MaybeLabel = string | ReadonlyState<string>;

/** A chain of the checklist: a check where it sits, its chain ids, its entity muted; a press turns it on or off. */
function ChainRow(props: { model: SequenceInspectorModel; chain: SequenceChain }) {
  const { model, chain } = props;
  const checked = derive(model.shown, (s) => s.has(chain.id));
  const label = chain.auth === chain.id ? chain.id : `${chain.id} [auth ${chain.auth}]`;
  const toggle = () => void model.toggleChain(chain.id);
  return (
    <ViewRow
      role="checkbox"
      tabIndex={0}
      aria-checked={derive(checked, String)}
      data-chain={chain.id}
      icon={<Show when={checked}>{() => <Icon name="check" />}</Show>}
      label={label}
      description={chain.entity}
      onClick={toggle}
      onKeyDown={(e: KeyboardEvent) => {
        if (e.key !== ' ' && e.key !== 'Enter') return;
        e.preventDefault();
        toggle();
      }}
    />
  );
}

function TrackRowView(props: { model: SequenceInspectorModel; track: TrackRow }) {
  const { model, track } = props;
  return (
    <ViewRow
      icon={track.id === 'ruler' ? 'ruler' : 'sequence'}
      label={track.label}
      data-track={track.id}
      trailing={
        <Eye
          visible={new State(track.shown)}
          label={`${track.shown ? 'Hide' : 'Show'} the ${track.label.toLowerCase()} track`}
          onClick={() => void model.toggleTrack(track.id)}
        />
      }
    />
  );
}

/** The inspector of a structure's Sequence node. */
export function SequenceInspector(props: {
  plugin: StructPlugin;
  structure: Ref;
  run(id: string, args?: object): Promise<StructResult>;
}): Child {
  const model = new SequenceInspectorModel({ plugin: props.plugin, run: props.run }, props.structure);
  const seq = model.seq;
  const shown = derive([seq.structure, seq.style], (s, style) => s === props.structure && style !== 'none');
  const toggleBand = () => {
    if (shown.value) void props.run('sequence.show', { structure: null });
    else {
      if (seq.style.value === 'none') void props.run('sequence.set-style', { style: 'tracks' });
      void props.run('sequence.show', { structure: props.structure });
    }
  };
  const style = derive(model.style, (s): Exclude<SequenceStyle, 'none'> | undefined => (s === 'none' ? undefined : s));
  const chainsMode = derive(model.chainsMode, (m): Exclude<ChainsMode, 'some'> | undefined =>
    m === 'some' ? undefined : m,
  );
  const header = (
    <div class="msui-list">
      <ViewRow
        icon="sequence"
        label="Sequence"
        description={model.facts}
        trailing={<Eye visible={shown} label="Show or hide the band" onClick={toggleBand} />}
      />
    </div>
  );
  onCleanup(() => model.search(''));
  return (
    <PinnedHeader header={header}>
      <ViewStack gap="sections">
        <ViewStack gap="blocks">
          <Show when={model.wholeChains}>
            {() => (
              <ViewRow
                plain
                data-whole-chains=""
                label="whole chains"
                description="past the size gate: a hover or a selection lights whole chains"
              />
            )}
          </Show>
          <div class="msui-block" style="display: grid;">
            <Segmented
              label="Style"
              options={StyleOptions.map(([value, label]) => ({
                value,
                label,
                icon: value === 'tracks' ? ('chart-gantt' as const) : ('align-left' as const),
              }))}
              value={style}
              onChange={(s) => void model.setStyle(s)}
            />
          </div>
          <div class="msui-block" style="display: grid;">
            <Segmented
              label="Letters"
              options={LetterSchemes.map(([value, label]) => ({ value, label }))}
              value={model.colors}
              onChange={(t) => void model.setColors(t)}
            />
          </div>
          <div class="msui-block" style="display: grid;">
            <Segmented
              label="Chains"
              valueLabel={model.chainsCount}
              options={[
                { value: 'all' as const, label: 'All' },
                { value: 'none' as const, label: 'None' },
              ]}
              value={chainsMode}
              onChange={(m) => void model.setChainsMode(m)}
            />
          </div>
          <div class="msui-block" style="display: grid;" data-chain-search="">
            <TextInput
              value={model.query}
              onInput={(v) => model.search(v)}
              placeholder="Search chains"
              aria-label="Search chains by id"
            />
          </div>
          <div
            class="msui-list"
            data-chain-list=""
            style={derive(
              model.chains,
              (c) =>
                `height: ${Math.min(ChecklistHeightPx, Math.max(1, c.length) * 24)}px; display: flex; flex-direction: column; min-height: 0;`,
            )}
          >
            <VirtualList items={model.rows} itemKey={(c) => c.id} role="group" aria-label="Chains shown in the band">
              {(c) => <ChainRow model={model} chain={c} />}
            </VirtualList>
          </div>
          <SwitchRow label="Every chain apart" on={model.apart} onChange={(on) => void model.setApart(on === true)} />
        </ViewStack>
        <ViewStack gap="blocks">
          <SwitchRow
            label="Follow"
            description="the focused or loaded structure"
            on={model.follows}
            onChange={(on) => void model.setFollow(on === true)}
          />
          <SwitchRow label="Legend" on={model.legend} onChange={(on) => void model.setLegend(on === true)} />
        </ViewStack>
        <section aria-label="Tracks" class="msui-list" data-tracks="">
          <For each={model.tracks} by={(t) => `${t.id}:${t.shown}`}>
            {(t) => <TrackRowView model={model} track={t} />}
          </For>
          <ViewRow
            plain
            label={derive(model.hidden, (n) => (n ? `${n} hidden` : 'none hidden'))}
            trailing={
              <Show when={derive(model.hidden, (n) => n > 0)}>
                {() => (
                  <Button variant="ghost" size="xs" onClick={() => void model.showAllTracks()}>
                    Show all
                  </Button>
                )}
              </Show>
            }
          />
        </section>
      </ViewStack>
    </PinnedHeader>
  );
}
