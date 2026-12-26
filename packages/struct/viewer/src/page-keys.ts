/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The picture by keys, in a page (viewer › Hosts › A scene in a page, Scrolling and keys): the canvas a stop of Tab with a
// name, its keys turning it. The canvas is not changed.

import { Quat } from '@molstar/core/math/linear-algebra/3d/quat';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import type { StructPlugin } from '@molstar/struct-plugin';

/** The canvas in `element`, named, a stop of Tab. */
export function nameCanvas(element: HTMLElement, name: string | undefined): void {
  const canvas = element.querySelector('canvas');
  if (!canvas) return;
  canvas.tabIndex = 0;
  canvas.setAttribute('role', 'img');
  canvas.setAttribute('aria-label', name?.trim() || 'A molecular structure, in 3D');
  canvas.setAttribute('aria-description', 'Arrow keys turn it, plus and minus zoom, 0 shows all of it');
}

/** One press turns this much (radians), or brings the camera this much nearer. */
const Turn = Math.PI / 18;
const Nearer = 0.85;

/** What the keys ask for and the picture does not show yet: all of it first, then turned. */
interface Wanted {
  isReset: boolean;
  right: number;
  down: number;
  distance: number;
}

/** The keys of the picture with the focus: arrows turn it, `+` and `-` zoom, `0` and Home show all of it. */
export function pageKeys(element: HTMLElement, plugin: StructPlugin): () => void {
  let wanted: Wanted | undefined;
  let isMoving = false;
  /** One move at a time, from where the last left the camera; what is pressed meanwhile is one more. */
  const move = async () => {
    if (isMoving) return;
    isMoving = true;
    while (wanted) {
      const now: Wanted = wanted;
      wanted = undefined;
      if (now.isReset)
        await shown(plugin, () => plugin.commands.run('camera.reset', { durationMs: 0 }, { origin: 'person' }));
      if (now.right || now.down || now.distance !== 1) await shown(plugin, () => turn(plugin, now));
    }
    isMoving = false;
  };
  const onKey = (e: KeyboardEvent) => {
    if (!(e.target instanceof HTMLCanvasElement) || e.ctrlKey || e.metaKey || e.altKey || (e.shiftKey && e.key !== '+'))
      return;
    if (!Object.hasOwn(Keys, e.key)) return;
    e.preventDefault();
    wanted ??= { isReset: false, right: 0, down: 0, distance: 1 };
    Keys[e.key](wanted);
    void move();
  };
  element.addEventListener('keydown', onKey);
  return () => element.removeEventListener('keydown', onKey);
}

type Key = (w: Wanted) => void;
const reset: Key = (w) => void Object.assign(w, { isReset: true, right: 0, down: 0, distance: 1 });
const nearer: Key = (w) => void (w.distance *= Nearer);
const Keys: Readonly<Record<string, Key>> = {
  ArrowLeft: (w) => void (w.right -= Turn),
  ArrowRight: (w) => void (w.right += Turn),
  ArrowUp: (w) => void (w.down -= Turn),
  ArrowDown: (w) => void (w.down += Turn),
  '+': nearer,
  '=': nearer,
  '-': (w) => void (w.distance /= Nearer),
  '0': reset,
  Home: reset,
};

/** A move of the camera, and the frame that has it (the camera reads as before until then); not long where none comes. */
async function shown(plugin: StructPlugin, act: () => Promise<unknown>): Promise<void> {
  if (plugin.canvas.value.status !== 'ready') return void (await act());
  let off = () => {};
  let timer: ReturnType<typeof setTimeout> | undefined;
  await act();
  await new Promise<void>((resolve) => {
    off = plugin.on('frame', () => resolve());
    timer = setTimeout(resolve, 250);
  });
  off();
  clearTimeout(timer);
}

/** The camera moved around what it looks at: the picture goes to the `right`, and `down`, by so much. */
async function turn(plugin: StructPlugin, { right, down, distance }: Wanted): Promise<void> {
  const now = await plugin.commands.run('camera.snapshot', {}, { origin: 'person' });
  if (!now.ok || !now.value) return;
  const target = Vec3.create(...now.value.target);
  const up = Vec3.normalize(Vec3(), Vec3.create(...now.value.up));
  const eye = Vec3.sub(Vec3(), Vec3.create(...now.value.position), target);
  const across = Vec3.normalize(Vec3(), Vec3.cross(Vec3(), up, eye));
  const q = Quat.multiply(Quat(), Quat.setAxisAngle(Quat(), up, -right), Quat.setAxisAngle(Quat(), across, -down));
  Vec3.scale(eye, Vec3.transformQuat(eye, eye, q), distance);
  Vec3.transformQuat(up, up, q);
  const position = Vec3.add(Vec3(), target, eye);
  const camera = { position: Vec3.clone(position), up: Vec3.clone(up), target: Vec3.clone(target) };
  await plugin.commands.run('camera.set', { camera: camera as never, durationMs: 0 }, { origin: 'person' });
}
