/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The frame of a design mock that runs on the real plugin: the reference banner, the mock in a fixed box, the commands
// the real plugin ran (its `events.command`) and the mock's notes. The plugin is headless (no canvas: the mock's own
// stage stands in for it: a mock that needs the canvas is a `RealStage` story, which attaches one), made when the frame mounts and disposed with the story; the mock is built from it once made.

import { derive, State } from '@molstar/core/reactive';
import { type Child, onCleanup, Show } from '@molstar/ui/dom';
import { DesignNotes, ReferenceBanner } from './mock-frame.js';
import { createRealPlugin, type RealPlugin, type RealPluginOptions } from './real-plugin.js';
import { RealRanStrip } from './real-stage.js';

/** The ports every frame uses besides the story's own: the twin's (fixture assets, a manual clock), none in a story. */
let ports: Pick<RealPluginOptions, 'assets' | 'clock'> = {};
export function setRealMockPorts(p: Pick<RealPluginOptions, 'assets' | 'clock'>): void {
  ports = p;
}

export interface RealMockFrameProps<M> extends Omit<RealPluginOptions, 'stage'> {
  /** The mock over the made plugin (after any setup it awaits). */
  make(real: RealPlugin, isGone: () => boolean): M | Promise<M>;
  /** The mock's own cleanup (its managers, timers); the plugin is disposed by the frame. */
  dispose?(mock: M): void;
  children(mock: M, real: RealPlugin): Child;
  notes?: readonly string[];
  width?: string;
  height?: string;
}

export function RealMockFrame<M>(props: RealMockFrameProps<M>): Child {
  const made = new State<{ real: RealPlugin; mock: M } | undefined>(undefined);
  const failed = new State<string | undefined>(undefined);
  let real: RealPlugin | undefined;
  let mock: M | undefined;
  let gone = false;
  onCleanup(() => {
    gone = true;
    if (mock !== undefined) props.dispose?.(mock);
    void real?.dispose();
  });
  queueMicrotask(async () => {
    try {
      const r = await createRealPlugin({ ...ports, ...props });
      if (gone) return void r.dispose();
      real = r;
      const m = await props.make(r, () => gone);
      if (gone) return;
      mock = m;
      made.set({ real: r, mock: m });
    } catch (e) {
      console.error(e);
      if (!gone) failed.set(e instanceof Error ? e.message : String(e));
    }
  });
  return (
    <div style="display: grid; align-content: start;">
      <ReferenceBanner />
      <div
        style={`width: ${props.width ?? '100%'}; height: ${props.height ?? '640px'}; display: flex; overflow: hidden; border-bottom: 1px solid var(--msui-line);`}
      >
        <Show
          when={made}
          fallback={() => (
            <span role="status" style="padding: var(--msui-space-3);">
              {derive(failed, (f) => (f ? `Failed: ${f}` : 'Creating the plugin…'))}
            </span>
          )}
        >
          {(m) => props.children(m.mock, m.real)}
        </Show>
      </div>
      <Show when={made}>{(m) => <RealRanStrip real={m.real} />}</Show>
      {props.notes?.length ? <DesignNotes notes={props.notes} /> : null}
    </div>
  );
}
