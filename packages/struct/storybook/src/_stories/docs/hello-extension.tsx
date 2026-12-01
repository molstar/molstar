/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A minimal extension, end to end: the Extending page shows this file as its code and runs it live. A plugin part
// (one command) and a viewer part (one canvas overlay that runs it), each composed by id.

import { derive, State } from '@molstar/core/reactive';
import type { StructExtension } from '@molstar/struct-plugin';
import type { StructViewContext, StructViewerExtension } from '@molstar/struct-viewer';
import { Button } from '@molstar/ui/components/button/button';
import { domView } from '@molstar/ui/dom';

/**
 * The plugin part: `hello.count`, a read that says what is loaded. Headless: no view, no DOM. Eager: its code is in the
 * start bundle (`hello-lazy.ts` is the same part, lazy).
 */
export const Hello: StructExtension = {
  id: 'hello',
  title: 'Hello',
  commands: (ctx) => [
    {
      id: 'hello.count',
      title: 'Count what is loaded',
      category: 'Hello',
      // a read changes nothing: no undo step, never refused while a load runs
      effect: 'read',
      // a link in a story step may run it
      safe: true,
      async run() {
        const roots = ctx.models.scene.roots.value;
        const names = roots.map((r) => r.label).join(', ');
        return { message: roots.length ? `${roots.length} loaded: ${names}` : 'Nothing is loaded', data: roots.length };
      },
    },
  ],
};

/** The overlay: what the scene holds, live, and a button that runs the command as the person. */
function HelloOverlay(props: { ctx: StructViewContext }) {
  const { plugin, viewer } = props.ctx;
  const said = new State('');
  const count = derive(plugin.models.scene.roots, (r) => `${r.length} in the scene`);
  const run = async () => {
    const r = await viewer.run('hello.count');
    said.set(r.ok ? (r.message ?? '') : `${r.detail?.code ?? r.code}: ${r.message}`);
  };
  return (
    <div style="display: grid; gap: var(--msui-space-1); padding: var(--msui-space-2); background: var(--msui-surface); border: 1px solid var(--msui-line); border-radius: var(--msui-radius-md, 6px);">
      <span class="msui-label">{count}</span>
      <Button size="xs" onClick={() => void run()}>
        Count
      </Button>
      <span class="msui-muted" role="status">
        {said}
      </span>
    </div>
  );
}

/** The viewer part: one entry in the top-left corner over the canvas, owned by the extension's id. */
export const HelloViews: StructViewerExtension = {
  id: 'hello',
  places: [
    {
      place: 'canvas-overlay',
      id: 'hello.overlay.count',
      label: 'Hello',
      corner: 'top-left',
      view: domView<StructViewContext>(({ ctx }) => <HelloOverlay ctx={ctx} />),
    },
  ],
};
