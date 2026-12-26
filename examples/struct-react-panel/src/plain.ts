/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { createStructCanvas } from '@molstar/struct-viewer/canvas';

/** The canvas in `view`; in `panel` a checkbox for each component of the structure, and a button. */
export async function embed(view: HTMLElement, panel: HTMLElement, file: string) {
  const canvas = await createStructCanvas(view, { loads: [{ kind: 'url', url: file }] });
  const { commands, models } = canvas.plugin;

  const reset = Object.assign(document.createElement('button'), { textContent: 'Reset the camera' });
  reset.onclick = () => commands.run('camera.reset');
  panel.append(reset);

  await canvas.loaded;
  for (const structure of models.scene.roots.value) {
    const boxes = new Map<string, HTMLInputElement>();
    // now, and at every change: a component added, or hidden by something else
    models.scene.children(structure.id).subscribe((components) => {
      for (const { id, label, visible } of components) {
        let box = boxes.get(id);
        if (!box) {
          box = Object.assign(document.createElement('input'), { type: 'checkbox' });
          box.onchange = () => commands.run('scene.set-visibility', { node: id, visible: boxes.get(id)!.checked });
          boxes.set(id, box);
          const row = document.createElement('label');
          row.append(box, label);
          panel.append(row);
        }
        box.checked = visible;
      }
      for (const [id, box] of boxes) {
        if (components.some((c) => c.id === id)) continue;
        box.parentElement!.remove();
        boxes.delete(id);
      }
    });
  }
  return canvas;
}
