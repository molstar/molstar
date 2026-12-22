/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Pattern: Media rows (README.md). A list of things with pictures (snapshots) in its two views: compact (`ViewRow`, one
// line, the slot kept empty) and expanded (`size: 'lg'`: a 64 × 44 picture and two lines), switched by an icon-only
// `Segmented` at the toolbar's end; reorder by drag in both.

import { derive, State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { reorderRows } from '@molstar/ui/components/reorder/drag-to-reorder';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { For } from '@molstar/ui/dom';
import { ViewRow } from '@molstar/ui/components/view/row';
import { ViewStack, ViewToolbar } from '@molstar/ui/components/view/blocks';
import { Snapshots } from './data.js';
import { More } from './scene.js';
import { Docked, NarrowWidth, Page, Place, pattern, View } from './support.js';

const meta: Meta = { title: 'Viewer/Design/Patterns/Media rows', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

const rules = [
  'styles §8.5: a list may offer a compact and an expanded view; expanded rows are lg (ViewRow size): a picture and two lines.',
  'styles §8.5: compact is the default: one line a thing, the slot holding the grip (shown on hover, as an action), so every name starts on one column.',
  'styles §8.5: lg is two rows high (48): a 64 × 44 media slot (the picture’s aspect, the small radius), kept when a thing has no picture, so the names stay on one column; the label over the muted description, each one line, fading where cut.',
  'styles §8.5: in lg the actions are centred on the trailing column and show on hover, as in compact; the picked row is the selected fill.',
  'styles §4.1: the view switch is an icon-only Segmented (sm: a row high, the toolbar’s height) at the toolbar’s end, its label the tooltip; switching moves neither the toolbar nor what is under the list.',
  'styles §5 (reordering): reorderRows on the whole row in both views; the grip shows on hover where the slot has no picture (a picture is the handle itself); Alt+↑/↓ on a focused row.',
];

type ListView = 'compact' | 'expanded';

/** The pictures of the snapshots (a real list's are its things' thumbnails); `c` has none. */
const hues: Record<string, number | undefined> = { a: 210, b: 140, c: undefined, d: 20 };

function Picture(props: { hue: number }) {
  const src = `data:image/svg+xml,${encodeURIComponent(
    `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 64 44"><rect width="64" height="44" fill="hsl(${props.hue} 40% 92%)"/><path d="M6 34 C 16 6, 30 6, 34 24 S 52 40, 58 12" stroke="hsl(${props.hue} 55% 42%)" stroke-width="4" fill="none" stroke-linecap="round"/><circle cx="34" cy="24" r="4" fill="hsl(${(props.hue + 120) % 360} 55% 42%)"/></svg>`,
  )}`;
  return <img alt="" src={src} />;
}

/** The grip in an empty slot (compact, or a thing without a picture): an action, shown on the row's hover. */
function Grip() {
  return (
    <span data-grip="" data-tip="Drag to reorder">
      <Icon name="grip-vertical" />
    </span>
  );
}

function MediaList(props: { view: State<ListView> }) {
  const order = new State(Snapshots.map((s) => s.id));
  const current = new State('b');
  const moveTo = (id: string, index: number) => {
    const next = order.value.filter((x) => x !== id);
    next.splice(Math.max(0, Math.min(next.length, index)), 0, id);
    order.set(next);
  };
  const size = derive(props.view, (v) => (v === 'expanded' ? 'lg' : 'md'));
  return (
    <ViewStack>
      <ViewToolbar label="Snapshots">
        <Button variant="ghost" size="sm" icon={<Icon name="plus" />} title="Add the current scene">
          Add
        </Button>
        <span style="flex: 1;" />
        <Segmented<ListView>
          aria-label="View"
          size="sm"
          iconOnly
          value={props.view}
          options={[
            { value: 'compact', label: 'Compact: one line a snapshot', icon: 'list' },
            { value: 'expanded', label: 'Expanded: the pictures', icon: 'images' },
          ]}
        />
      </ViewToolbar>
      <div role="listbox" aria-label="Snapshots" ref={(el: HTMLElement) => reorderRows(el, '[data-id]', moveTo)}>
        <For each={order} by={(id) => id}>
          {(id) => {
            const s = Snapshots.find((x) => x.id === id)!;
            const hue = hues[id];
            return (
              <ViewRow
                role="option"
                tabIndex={0}
                data-id={id}
                size={size}
                aria-selected={derive(current, (c) => String(c === id))}
                onClick={() => current.set(id)}
                onKeyDown={(e: KeyboardEvent) => {
                  if (!e.altKey || (e.key !== 'ArrowUp' && e.key !== 'ArrowDown')) return;
                  e.preventDefault();
                  moveTo(id, order.value.indexOf(id) + (e.key === 'ArrowUp' ? -1 : 1));
                  queueMicrotask(() => (e.currentTarget as HTMLElement | null)?.focus());
                }}
                icon={
                  derive(props.view, (v) =>
                    v === 'expanded' && hue !== undefined ? <Picture hue={hue} /> : <Grip />,
                  ) as never
                }
                label={derive(order, (o) => `${o.indexOf(id) + 1}. ${s.title}`)}
                description={`#${s.key} · ${s.description}`}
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

function Both(props: { width?: number }) {
  return (
    <>
      <Place label="Compact">
        <Docked width={props.width} height={220}>
          <View title="Snapshots" view={() => <MediaList view={new State<ListView>('compact')} />} />
        </Docked>
      </Place>
      <Place label="Expanded">
        <Docked width={props.width} height={300}>
          <View title="Snapshots" view={() => <MediaList view={new State<ListView>('expanded')} />} />
        </Docked>
      </Place>
    </>
  );
}

export const MediaRows: Story = {
  name: 'Compact and expanded',
  render: () => pattern(() => <Page rules={rules}>{() => <Both />}</Page>),
};

export const MediaRowsNarrow: Story = {
  name: 'Compact and expanded, narrow',
  render: () => pattern(() => <Page rules={rules}>{() => <Both width={NarrowWidth} />}</Page>),
};
