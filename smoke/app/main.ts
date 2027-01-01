/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An app as a person writes one: TypeScript, a file of its own, what is drawn told in words (`../run.mjs`, `app`).

import { mount, show, structure } from 'molstar';

const scene = (look: 'cartoon' | 'ball-and-stick') =>
  structure({ url: './1crn.cif', format: 'mmcif' }, show(look, 'polymer'));
const view = mount('picture', scene('cartoon'));

async function say() {
  await view.ready;
  document.querySelector('#said')!.textContent = String(await view.describe());
}
document.querySelector('#sticks')!.addEventListener('click', async () => {
  await view.update(scene('ball-and-stick'));
  await say();
});
void say();
