/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The row of a load on its way or failed (viewer › Scene › Tree, Loads): Cancel; Retry and Dismiss.

import { derive } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import type { TreeRowView } from '@molstar/ui/components/tree/tree';
import { restPlace, Show } from '@molstar/ui/dom';
import { loadFacts, loadOf } from './scene-load.js';

export function loadRowView(plugin: Pick<StructPlugin, 'models'>, id: number): TreeRowView {
  const { loads } = plugin.models;
  const load = loadOf(plugin, id);
  const failed = derive(load, (l) => l?.state === 'failed');
  const label = derive(load, (l) => l?.label ?? '');
  // (a press is the button's alone: the row is no item to pick)
  const press = (act: () => void) => (e: MouseEvent) => {
    e.stopPropagation();
    act();
  };
  const named = (verb: string) => derive(label, (l) => `${verb} ${l}`);
  const ends = derive([failed, label], (f, l) => `${f ? 'Dismiss' : 'Cancel loading'} ${l}`);
  const cancel = (
    <Button
      variant="ghost"
      size="xs"
      icon="x"
      title={ends}
      aria-label={ends}
      reason={derive(load, (l) => (l?.state === 'stopping' ? 'It is being stopped' : undefined))}
      onClick={press(() => (failed.value ? loads.dismiss(id) : loads.cancel(id)))}
    />
  ) as HTMLElement;
  // (what lands stands in its place)
  restPlace(cancel);
  return {
    icon: (
      <Show when={failed} fallback={() => <Icon name="loader-circle" />}>
        {() => <Icon name="triangle-alert" />}
      </Show>
    ),
    label,
    description: derive(load, loadFacts),
    // a line, no item to pick
    busy: true,
    // one ✕ from the press to its end, at the row's end: what it does changes under it, never its place
    trailing: (
      <>
        <Show when={failed}>
          {() => (
            <Button
              variant="ghost"
              size="xs"
              aria-label={named('Retry loading')}
              onClick={press(() => loads.retry(id))}
            >
              Retry
            </Button>
          )}
        </Show>
        {cancel}
      </>
    ),
  };
}
