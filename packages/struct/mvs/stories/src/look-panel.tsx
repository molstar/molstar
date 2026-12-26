/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// View: how the reader sees the scene, over what the story says (`canvas.set-shown-look`). Kept from step to step, for
// this visit; the story and its file stay as they are. Loaded when it is first opened.

import { derive, State } from '@molstar/core/reactive';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { ShownEffect } from '@molstar/struct-plugin/features/canvas/look';
import { Button } from '@molstar/ui/components/button/button';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { ViewHeading, ViewStack } from '@molstar/ui/components/view/blocks';
import { SwitchRow } from '@molstar/ui/components/view/switch-row';
import { onCleanup } from '@molstar/ui/dom';

/** What the scene may stand on: the story's own, or a plain one. The dark is the page's in its dark theme. */
export const Backgrounds = { white: 0xffffff, dark: 0x17191d } as const;

const Effects: readonly { readonly id: ShownEffect; readonly drawnId: string; readonly label: string }[] = [
  { id: 'illumination', drawnId: 'illumination', label: 'Illumination' },
  { id: 'shadow', drawnId: 'shadow', label: 'Shadows' },
  { id: 'outline', drawnId: 'outline', label: 'Outlines' },
];

export function LookPanel({ ctx: { plugin } }: { ctx: { plugin: StructPlugin } }) {
  const { canvas } = plugin.models;
  const shown = canvas.shownLook();
  const drawn = canvas.drawnLook();
  const show = (args: { background?: number | null; effects?: Partial<Record<ShownEffect, boolean | null>> | null }) =>
    void plugin.commands.run('canvas.set-shown-look', args, { origin: 'person' });

  /** The light is worked out over some seconds while the scene rests: how far it is, looked at now and then. */
  const refining = new State<string>('');
  const look = () => {
    const at = drawn.value.illumination.on ? canvas.refining() : undefined;
    refining.set(at ? `Refining ${Math.round((100 * at.done) / Math.max(1, at.total))}%` : '');
  };
  const timer = setInterval(look, 250);
  onCleanup(() => clearInterval(timer));

  const background = derive(shown, ({ background: b }) =>
    b === undefined ? 'story' : b === Backgrounds.white ? 'white' : 'dark',
  );
  const isStorys = derive(shown, (s) => s.background === undefined && !s.effects);
  return (
    <ViewStack class="stories-panel">
      <ViewHeading level={2}>Background</ViewHeading>
      <div class="msui-block">
        <Segmented
          aria-label="Background"
          options={[
            { value: 'story', label: "The story's" },
            { value: 'white', label: 'White' },
            { value: 'dark', label: 'Dark' },
          ]}
          value={background}
          onChange={(b) => show({ background: b === 'story' ? null : Backgrounds[b as 'white'] })}
        />
      </div>
      <div>
        {Effects.map(({ id, drawnId, label }) => {
          const why = derive(canvas.drawn, (d) => d?.unsupported[drawnId] ?? d?.failed?.[drawnId] ?? '');
          return (
            <SwitchRow
              label={label}
              description={
                id === 'illumination'
                  ? derive(
                      [why, canvas.illuminationWaits, refining],
                      (w, waits, r) => w || (waits ? 'Waits while this step moves' : r),
                    )
                  : why
              }
              on={derive([drawn, why], (l, w) => !!l[id]?.on && !w)}
              busy={derive(canvas.drawn, (d) => !!d?.loading?.includes(drawnId))}
              onChange={(on) => show({ effects: { [id]: on === canvas.committedLook().value[id]?.on ? null : on } })}
            />
          );
        })}
      </div>
      <div class="msui-block stories-act">
        <Button disabled={isStorys} onClick={() => show({ background: null, effects: null })}>
          Reset to the story's
        </Button>
      </div>
    </ViewStack>
  );
}
