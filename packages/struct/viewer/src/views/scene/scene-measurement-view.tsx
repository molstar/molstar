/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A measurement's facts in Scene's inspector (viewer › Scene › Inspector): its value, its atoms, its color; the rest of
// its options are Selection's (Edit in Selection).

import { derive, listen, State } from '@molstar/core/reactive';
import type { TxSpec } from '@molstar/ui/commands/transactions';
import { ColorButton } from '@molstar/ui/components/swatches/color-button';
import { ViewRow } from '@molstar/ui/components/view/row';
import { ViewStack } from '@molstar/ui/components/view/blocks';
import { For, onCleanup, Show } from '@molstar/ui/dom';
import { latestWins } from '@molstar/ui/commands/transactions';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { MeasurementInfo } from '@molstar/struct-plugin/default';
import { readMeasurements } from '../selection/measure-points.js';
import type { EditRunOptions } from '../run-options.js';

type Run = (id: string, args?: object, options?: EditRunOptions) => Promise<StructResult>;

/** The option a kind is colored by, first of these it has. */
const ColorKeys = ['linesColor', 'color', 'textColor'];

export function MeasurementFacts(props: { plugin: StructPlugin; id: Ref; run: Run }) {
  const { plugin, id } = props;
  const info = new State<MeasurementInfo | undefined>(undefined);
  let gone = false;
  const read = latestWins(async () => {
    const m = (await readMeasurements(plugin))?.find((x) => x.ref === id);
    if (!gone) info.set(m);
  });
  const reread = () => void read.run();
  // read again after each step (an edit, an undo) and as the scene moves, as Selection's list is
  const stops = [listen(plugin.models.scene.roots, reread), plugin.on('history', reread)];
  onCleanup(() => {
    gone = true;
    for (const stop of stops) stop();
  });
  reread();
  const colorKey = derive(info, (m) => ColorKeys.find((k) => m && k in m.style.values));
  const colorOf = (key: string): TxSpec<number> => ({
    // Selection's own key for the option: one value in both
    key: `measurement:${id}/${key}`,
    read: derive(info, (m) => (m?.style.values as Record<string, number> | undefined)?.[key] ?? 0),
    label: 'Measurement options',
    send: async (value, { gesture }) => {
      const r = await props.run('measurement.set-options', { ref: id, values: { [key]: value } }, { gesture });
      await read.run();
      return r;
    },
  });
  return (
    <ViewStack gap="blocks">
      <div data-measurement-facts="">
        <Show when={derive(info, (m) => m?.value)}>{(v) => <ViewRow plain label="Value" description={v} />}</Show>
        <Show when={derive(info, (m) => m?.why)}>
          {(why) => <ViewRow plain label="Not measured here" description={why} />}
        </Show>
        <For
          each={derive(info, (m) => m?.points.map((p, i) => ({ i, name: p.name })) ?? [])}
          by={(p) => `${p.i}:${p.name}`}
        >
          {(p) => <ViewRow plain label={p.name} description={`point ${p.i + 1}`} />}
        </For>
        <For each={derive(colorKey, (k) => (k ? [k] : []))} by={(k) => k}>
          {(k) => (
            <ViewRow
              plain
              label="Color"
              trailing={<ColorButton label="Color" {...plugin.commands.transactions.field(colorOf(k))} />}
            />
          )}
        </For>
      </div>
    </ViewStack>
  );
}
