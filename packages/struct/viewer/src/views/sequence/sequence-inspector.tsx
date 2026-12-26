/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Sequence node's inspector (viewer › Sequence, Inspector): its header (Sequence, the facts muted, the eye), then
// the style, the letters and the chains (All or None as a strip, the checklist searched by chain id, virtual for a
// structure of 1,000 chains, and Every chain apart), the kinds (Ligands, Ions, Water, Sugars), then follow, the
// legend and the lens, then the tracks (an eye each, "N hidden", Show all). Every control a command through
// `SequenceInspectorModel`. In the group inspectors' chunk (`inspectors.ts`): loaded at the first pick of a Sequence
// row.

import { derive, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { FormGroup } from '@molstar/ui/components/field/row';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { listHeight, VirtualList } from '@molstar/ui/components/virtual-list/virtual-list';
import { type Child, For, onCleanup, Show } from '@molstar/ui/dom';
import { PinnedHeader } from '@molstar/ui/components/view/pinned-header';
import { SwitchRow } from '@molstar/ui/components/view/switch-row';
import { ViewRow } from '@molstar/ui/components/view/row';
import { ViewStack } from '@molstar/ui/components/view/blocks';
import { chainNames, inRow, type Ref, type StructPlugin, type StructResult } from '@molstar/struct-plugin';
import type { SequenceChain } from '@molstar/struct-plugin/default';
import type { Numbering } from '@molstar/struct-plugin/features/sequence';
import { ChoiceRow } from '@molstar/ui/components/field/choice-row';
import { Eye } from '../scene/scene-eye.js';
import { type ChainsMode, SequenceInspectorModel, type TrackRow } from './sequence-inspector-model.js';
import {
  bandShownFor,
  KindOptions,
  LensPlaces,
  LensSizes,
  LetterSchemes,
  NumberOptions,
  type StyleKind,
  StyleOptions,
  styleKind,
  styleOf,
  toggleBand,
} from './sequence-menu.js';

/** A chain of the checklist: a check where it sits, its chain ids, its entity muted; a press turns it on or off. */
function ChainRow(props: { model: SequenceInspectorModel; chain: SequenceChain }) {
  const { model, chain } = props;
  const checked = derive(model.shown, (s) => s.has(chain.id));
  // by the id the band draws on its strip
  const label = inRow(chainNames(chain.id, chain.auth, 'label'));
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
          name={`the ${track.label.toLowerCase()} track`}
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
  /** The header Scene gives it (its row's); none, one of its own. */
  header?: Child;
}): Child {
  const model = new SequenceInspectorModel({ plugin: props.plugin, run: props.run }, props.structure);
  const seq = model.seq;
  const shown = bandShownFor(seq, props.structure);
  const toggle = () => toggleBand(seq, props.run, props.structure);
  const style = derive(model.style, (s): Exclude<StyleKind, 'none'> | undefined =>
    s === 'none' ? undefined : (styleKind(s) as Exclude<StyleKind, 'none'>),
  );
  const isText = derive(model.style, (s) => styleKind(s) === 'text');
  const compact = derive(model.style, (s) => s === 'compact');
  const chainsMode = derive(model.chainsMode, (m): Exclude<ChainsMode, 'some'> | undefined =>
    m === 'some' ? undefined : m,
  );
  const header = props.header ?? (
    <div>
      <ViewRow
        icon="sequence"
        label="Sequence"
        description={model.facts}
        trailing={<Eye visible={shown} name="the sequence band" onClick={toggle} />}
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
              options={StyleOptions.filter(([value]) => value !== 'none').map(([value, label]) => ({
                value,
                label,
                icon: value === 'tracks' ? ('chart-gantt' as const) : ('align-left' as const),
              }))}
              value={style}
              onChange={(s) => void model.setStyle(styleOf(s, seq))}
            />
          </div>
          {/* Text's option: shorter lines (Seq*'s compact density), shown under Text only */}
          <Show when={isText}>
            {() => <SwitchRow label="Compact" on={compact} onChange={(on) => void model.setCompact(on)} />}
          </Show>
          {/* a scheme picked once, of long names: a select (ui styles §5, when a strip fits) */}
          <FormGroup>
            <ChoiceRow
              inset
              label="Letters"
              options={LetterSchemes}
              value={model.colors}
              onChange={(t) => void model.setColors(t)}
            />
          </FormGroup>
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
            data-chain-list=""
            style={derive(
              model.chains,
              (c) =>
                // as tall as its rows, capped by the inspector's height (ui's `listHeight`): one scroll for a few chains
                `height: ${listHeight(c.length)}; display: flex; flex-direction: column; min-height: 0;`,
            )}
          >
            <VirtualList items={model.rows} itemKey={(c) => c.id} role="group" aria-label="Chains shown in the band">
              {(c) => <ChainRow model={model} chain={c} />}
            </VirtualList>
          </div>
          <SwitchRow label="Every chain apart" on={model.apart} onChange={(on) => void model.setApart(on)} />
        </ViewStack>
        {/* the band's non-polymers, a chip each after the chains: a switch a kind (the ligands on by default) */}
        <section aria-label="Ligands and water" data-kinds="">
          <ViewStack gap="blocks">
            {KindOptions.map(([kind, label]) => (
              <SwitchRow
                label={label}
                data-kind={kind}
                on={derive(model.kinds, (k) => k.includes(kind))}
                onChange={() => void model.toggleKind(kind)}
              />
            ))}
          </ViewStack>
        </section>
        <ViewStack gap="blocks">
          <SwitchRow
            label="Follow"
            description="the focused or loaded structure"
            on={model.follows}
            onChange={(on) => void model.setFollow(on)}
          />
          <SwitchRow label="Legend" on={model.legend} onChange={(on) => void model.setLegend(on)} />
          <FormGroup>
            <ChoiceRow
              inset
              label="Numbers"
              options={NumberOptions}
              value={model.numbering}
              onChange={(n) => void model.setNumbering(n as Numbering)}
            />
          </FormGroup>
          <SwitchRow
            label="Lens"
            description="the residues pointed at, enlarged"
            on={derive(model.lens, (l) => l.on)}
            onChange={(on) => void model.setLens({ on })}
          />
          <Show when={derive(model.lens, (l) => l.on)}>
            {() => (
              <>
                <SwitchRow
                  label="Values"
                  on={derive(model.lens, (l) => l.values)}
                  onChange={(values) => void model.setLens({ values })}
                />
                <FormGroup>
                  <ChoiceRow
                    inset
                    label="Lens size"
                    options={LensSizes.map(([n, label]) => [String(n), label] as const)}
                    value={derive(model.lens, (l) => String(l.positions))}
                    onChange={(n) => void model.setLens({ positions: n === 'auto' ? n : Number(n) })}
                  />
                  <ChoiceRow
                    inset
                    label="Lens place"
                    options={LensPlaces}
                    value={derive(model.lens, (l) => l.place)}
                    onChange={(place) => void model.setLens({ place: place as (typeof LensPlaces)[number][0] })}
                  />
                </FormGroup>
              </>
            )}
          </Show>
        </ViewStack>
        <section aria-label="Tracks" data-tracks="">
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
