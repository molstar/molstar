/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MinimalStructPluginSpec } from '@molstar/struct-plugin';
import { Focus, Hover, LookMenu, Selection } from '@molstar/struct-plugin/default';
import { createStructCanvas } from '@molstar/struct-viewer/canvas';
import { createStructUi } from '@molstar/struct-viewer/ui';

/** The figure, what is in it beside the text, and what is picked beneath it; as it was saved, or a file for the first time. */
export async function embed(file: string, saved?: Uint8Array) {
  const { plugin, loaded } = await createStructCanvas('figure', {
    spec: { features: [...MinimalStructPluginSpec().features!, LookMenu, Selection, Focus, Hover] },
    loads: saved ? [] : [{ kind: 'url', url: file }],
    background: 'var(--paper)',
  });
  const ui = createStructUi(plugin);
  ui.mount('core.tab.scene', 'contents');
  ui.mount('core.scene.inspector', 'details'); // Scene's lower half, here instead of under its rows

  const { commands } = plugin;
  await loaded;
  if (saved) await commands.run('session.open', { data: saved });
  else await commands.run('camera.frame', { target: 'REA' });
  return {
    plugin,
    /** The figure as a file: what is shown and how, and where it is seen from. */
    async save() {
      const r = await commands.run('session.save');
      if (!r.ok) throw new Error(r.message);
      return r.value!.bytes;
    },
    // the plugin's end takes the canvas and both panels with it
    dispose: () => plugin.dispose(),
  };
}
