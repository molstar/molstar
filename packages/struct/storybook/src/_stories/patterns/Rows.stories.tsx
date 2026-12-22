/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Pattern: Rows (README.md). `ViewRow` in every role a list gives it: things with icons and facts, picked and hovered,
// actions on hover beside state marks, a row of the host's own content, plain facts, a checklist, a reorderable list,
// a long name fading with its side tooltip.

import { derive, State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Button } from '@molstar/ui/components/button/button';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { TimelineRow } from '@molstar/ui/components/playback/timeline-row';
import { Timeline } from '@molstar/ui/components/playback/timeline-model';
import { reorderRows } from '@molstar/ui/components/reorder/drag-to-reorder';
import { ColorTile } from '@molstar/ui/components/swatches/swatches';
import { For, onCleanup, Show } from '@molstar/ui/dom';
import { ViewHeading, ViewStack } from '@molstar/ui/components/view/blocks';
import { ViewRow } from '@molstar/ui/components/view/row';
import { Chains, Snapshots } from './data.js';
import { Eye, Mark, More } from './scene.js';
import { Docked, NarrowWidth, Page, pattern, View } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Patterns/Rows', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

const rules = [
  'styles §8.5: a row is the .msui-row columns: the icon slot (kept when empty), the label, the muted facts, what trails; one line, 24 high.',
  'styles §8.5: a list of facts is plain: no slot, its text on the column; a list of things keeps the slot even when empty.',
  'styles §8.5: a row of the host’s own (content: a TimelineRow) fills the text column in place of the label, never the trailing column.',
  'styles §8.5: actions show on hover or keyboard focus, their place kept (opacity only); a state shows always: a button with rowState (the hidden eye), a mark that is not a button (the palette, the chain’s color).',
  'styles §8.5, B6: an item to pick (role option, check, a focusable row) hovers and is picked as a tree row is: the selected fill only, no accent edge, no box.',
  'styles §2, §8.5: a cut name fades (no ellipsis); the side tooltip shows it whole beside the panel, at the row’s height.',
  'styles §5 (reordering): reorderRows marks the list .msui-reorder: the row moved at half opacity, a 2 px accent line on the text column where it lands; the grip is the caller’s, in the slot (data-grip).',
  'styles §8.5: a drag grip is an action: it shows on its row’s hover or keyboard focus and while the row is dragged, its slot kept (opacity only), always without hover (touch).',
  'B6: a checklist row has its check in the slot (role checkbox), its facts muted, its data color a mark trailing.',
  'styles §8.3: a heading over a group of rows (ViewHeading) is xs strong muted, two units above, on the text column.',
];

/** A thing in a list: picked by a press, its actions on hover. */
function ThingRow(props: {
  icon: IconName;
  label: string;
  facts: string;
  picked: State<string>;
  hidden?: boolean;
  ownLook?: boolean;
}) {
  const hidden = new State(!!props.hidden);
  return (
    <ViewRow
      role="option"
      tabIndex={0}
      aria-selected={derive(props.picked, (p) => String(p === props.label))}
      onClick={() => props.picked.set(props.label)}
      icon={props.icon}
      label={props.label}
      description={props.facts}
      trailing={
        <>
          {props.ownLook ? <Mark icon="palette" tip="Has its own look" /> : null}
          <Eye hidden={hidden} label={props.label} onClick={() => hidden.set(!hidden.value)} />
          <More label={props.label} />
        </>
      }
    />
  );
}

/** Lists of things, facts, a playback row and a checklist, under their headings. */
function Lists() {
  const picked = new State('Ligand');
  const timeline = new Timeline({ duration: 2.4 });
  onCleanup(() => timeline.dispose());
  const shown = new State<ReadonlySet<string>>(new Set(['A', 'C']));
  const toggle = (id: string) => {
    const next = new Set(shown.value);
    if (next.has(id)) next.delete(id);
    else next.add(id);
    shown.set(next);
  };
  return (
    <ViewStack>
      <ViewHeading>Components</ViewHeading>
      <div role="listbox" aria-label="Components">
        <ThingRow icon="box" label="Polymer" facts="chain A · 137 residues" picked={picked} />
        <ThingRow icon="ligand" label="Ligand" facts="REA 200 | A" picked={picked} ownLook />
        <ThingRow icon="circle" label="Water" facts="102 molecules" picked={picked} hidden />
        <ThingRow
          icon="box"
          label="Cellular retinoic acid-binding protein type II, apo form"
          facts="a long name fades; hover it"
          picked={picked}
        />
      </div>
      <ViewHeading>Facts</ViewHeading>
      <div>
        <ViewRow plain label="Atoms" description="3,624" />
        <ViewRow plain label="Resolution" description="1.8 Å" />
        <ViewRow plain label="Deposited" description="1994-08-11 · Kleywegt, G.J., Bergfors, T., Jones, T.A." />
      </div>
      <ViewHeading>Playback</ViewHeading>
      <div>
        <ViewRow
          icon="film"
          label="Transition"
          content={<TimelineRow model={timeline} label="Transition" lead={false} />}
        />
      </div>
      <ViewHeading>Chains</ViewHeading>
      <div>
        <For each={new State(Chains)} by={(c) => c.id}>
          {(c) => {
            const on = derive(shown, (s) => s.has(c.id));
            return (
              <ViewRow
                role="checkbox"
                tabIndex={0}
                aria-checked={derive(on, String)}
                onClick={() => toggle(c.id)}
                onKeyDown={(e: KeyboardEvent) =>
                  (e.key === ' ' || e.key === 'Enter') && (e.preventDefault(), toggle(c.id))
                }
                icon={<Show when={on}>{() => <Icon name="check" />}</Show>}
                label={c.label}
                description={c.facts}
                trailing={<ColorTile colors={[c.color]} label={`Chain ${c.id} color`} />}
              />
            );
          }}
        </For>
      </div>
    </ViewStack>
  );
}

/** A reorderable list (snapshots): a grip in the slot drags, shown on hover as the actions are; the picked one selected. */
function Reorderable() {
  const order = new State(Snapshots.map((s) => s.id));
  const current = new State('b');
  const moveTo = (id: string, index: number) => {
    const next = order.value.filter((x) => x !== id);
    next.splice(index, 0, id);
    order.set(next);
  };
  return (
    <ViewStack>
      <ViewHeading>Snapshots</ViewHeading>
      <div role="listbox" aria-label="Snapshots" ref={(el: HTMLElement) => reorderRows(el, '[data-grip]', moveTo)}>
        <For each={order} by={(id) => id}>
          {(id) => {
            const s = Snapshots.find((x) => x.id === id)!;
            return (
              <ViewRow
                role="option"
                tabIndex={0}
                data-id={id}
                aria-selected={derive(current, (c) => String(c === id))}
                onClick={() => current.set(id)}
                icon={
                  <span data-grip="" data-tip="Drag to reorder">
                    <Icon name="grip-vertical" />
                  </span>
                }
                label={derive(order, (o) => `${o.indexOf(id) + 1}. ${s.title}`)}
                description={s.description}
                trailing={
                  <>
                    <Button
                      variant="ghost"
                      size="xs"
                      title={`Retake ${s.title}`}
                      icon={<Icon name="camera" />}
                      onClick={(e) => e.stopPropagation()}
                    />
                    <More label={s.title} />
                  </>
                }
              />
            );
          }}
        </For>
      </div>
    </ViewStack>
  );
}

export const AllRows: Story = {
  name: 'Rows',
  render: () =>
    pattern(() => (
      <Page rules={rules}>
        {() => (
          <>
            <Docked height={640}>
              <View title="Rows" view={() => <Lists />} />
            </Docked>
            <Docked width={NarrowWidth} height={640}>
              <View title="Rows" view={() => <Lists />} />
            </Docked>
          </>
        )}
      </Page>
    )),
};

export const Reorder: Story = {
  name: 'Reorderable list',
  render: () =>
    pattern(() => (
      <Page rules={rules}>
        {() => (
          <Docked height={260}>
            <View title="Snapshots" view={() => <Reorderable />} />
          </Docked>
        )}
      </Page>
    )),
};
