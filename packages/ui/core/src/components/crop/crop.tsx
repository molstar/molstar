/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A crop over a picture (crop §1): any picture as the children, a box over it drawn, moved and resized by mouse, touch
// and keys, one edit a drag or a held key (field §3). The box's rules are `picture/crop-box`'s.

import { derive } from '@molstar/core/reactive';
import { announce, type Child, type MaybeReactive, observeResize, onCleanup, Show } from '../../dom/index.js';
import {
  clampCrop,
  type CropBox,
  type CropHandle,
  CropHandles,
  cropMin,
  cropPixels,
  croppedTo,
  cropStyle,
  dragCrop,
  drawCrop,
  sameCrop,
  WholeBox,
} from '../../picture/crop-box.js';
import type { PictureSize } from '../../picture/size.js';
import { held, state } from '../../state.js';
import type { FieldGesture } from '../field/field-binding.js';
import { type EditPoint, editDrag, endKey, fieldEdit } from '../field/field-edit.js';
import { classes } from './_generated/crop.module.css.js';
import { pictureIn, pictureRect } from './picture-rect.js';

/** What the crop says to a reader. */
export interface CropLabels {
  readonly name: string;
  /** How it is used: read after the name. */
  readonly keys: string;
  /** The box after a key changed it, in the picture's pixels; none: the whole picture. */
  box(box: CropBox | undefined): string;
}

export const DefaultCropLabels: CropLabels = {
  name: 'Crop',
  keys: 'Drag to crop, drag the box’s edges and corners to resize it. Arrows move it, Alt and an arrow moves its right or bottom edge, Shift: ten pixels; Delete clears it',
  box: (b) => (b ? `${b.width} × ${b.height} px, from ${b.x}, ${b.y}` : 'No crop'),
};

export interface CropProps {
  /** The box, fractions of the picture; none: the whole picture. */
  value: MaybeReactive<CropBox | undefined>;
  onChange(box: CropBox | undefined): void;
  /** The host's edit around a drag or a held key (field §3): one undo step; its `cancel` puts back what was before. */
  gesture?: FieldGesture;
  /** The picture's size in its own pixels, whatever it is shown at: a key's step is one of them. */
  size: MaybeReactive<PictureSize>;
  /** The box's smallest side, the picture's pixels (default 1). */
  minSide?: number;
  /** Whether there is a picture yet (default true): no stop for Tab before. */
  ready?: MaybeReactive<boolean>;
  labels?: Partial<CropLabels>;
  /** The picture's size on the page (`width`, `aspect-ratio`), when the picture does not give it. */
  style?: MaybeReactive<string>;
  /** The app's handles on it (`data-*`). */
  data?: Readonly<Record<string, string>>;
  /** The picture: an image, a canvas, a video or a drawing, in whatever lays it out. None of these: all of the part. */
  children?: Child;
  /** What else lies on the picture, under the box, placed in fractions of it (`cropStyle`). */
  over?: Child;
}

/** The pixels a key moves by, an axis. */
const Arrows: Readonly<Record<string, readonly [number, number]>> = {
  ArrowLeft: [-1, 0],
  ArrowRight: [1, 0],
  ArrowUp: [0, -1],
  ArrowDown: [0, 1],
};

/** A press that goes less far (pixels on the page) draws no box: a click beside the box keeps it. */
const DrawSlop = 4;

/** What a press holds: a part of the box there was, or a place on the picture a new one is drawn from. */
interface Grip {
  readonly from: CropBox | undefined;
  readonly handle: CropHandle | undefined;
  readonly x: number;
  readonly y: number;
}

/**
 * A crop over a picture (crop §1). A drag on the picture draws the box, on its edges and corners resizes it, inside moves
 * it; the arrows move it by a pixel of the picture, Alt and an arrow moves its right or bottom edge (with no box, the
 * picture's own: how a box is begun by keys), Shift ten; Delete clears it. Escape while one is held gives the box back.
 */
export function Crop(props: CropProps) {
  const value = held<CropBox | undefined>(props.value, undefined);
  const size = held<PictureSize>(props.size, { width: 1, height: 1 });
  const ready = held(props.ready, true);
  const labels = { ...DefaultCropLabels, ...props.labels };
  const min = () => cropMin(props.minSide ?? 1, size.value);
  const { gesture } = props;
  let before: CropBox | undefined;
  const edit = fieldEdit<CropBox | undefined>({
    value: () => value.value,
    set: (box) => props.onChange(box),
    equals: sameCrop,
    ...(gesture
      ? {
          gesture: {
            begin: () => {
              before = value.value;
              gesture.begin();
            },
            // the box where it was (a click, a drag out and back): no edit, so the host's own state comes back too
            commit: () => (sameCrop(edit.value(), before) ? gesture.cancel() : gesture.commit()),
            cancel: () => gesture.cancel(),
          },
        }
      : {}),
  });
  // a box that did not move tells nothing, the whole picture's too (told, it would be none)
  const set = (box: CropBox) => void (sameCrop(box, edit.value()) || edit.change(croppedTo(box)));

  // ---- Where the picture is in the part: the box is laid over that, and a press is a place on it ----
  const place = state('');
  const measured = (el: HTMLElement) => {
    const r = el.getBoundingClientRect();
    const p = pictureRect(el, pictureIn(el));
    const within = {
      x: (p.left - r.left) / (r.width || 1),
      y: (p.top - r.top) / (r.height || 1),
      width: p.width / (r.width || 1),
      height: p.height / (r.height || 1),
    };
    if (r.width && r.height) place.set(cropStyle(within));
    return within;
  };
  const followPicture = (el: HTMLElement) => {
    let picture: Element | null = null;
    const sizes = observeResize(el, () => void measured(el));
    const follow = () => {
      const now = pictureIn(el);
      if (now !== picture) {
        if (picture) sizes?.unobserve(picture);
        if (now) sizes?.observe(now);
        picture = now;
      }
      measured(el);
    };
    // another picture of the same size on the page may lie otherwise in it (`object-fit`)
    el.addEventListener('load', follow, true);
    if (typeof MutationObserver === 'undefined') return;
    const observer = new MutationObserver(follow);
    observer.observe(el, { childList: true, subtree: true });
    onCleanup(() => observer.disconnect());
  };

  const draggable = (el: HTMLElement) => {
    followPicture(el);
    // `editDrag` measures over the part and y from the bottom, a box over the picture and from the top
    const on = (at: EditPoint) => {
      const p = measured(el);
      return { x: (at.x - p.x) / (p.width || 1), y: (1 - at.y - p.y) / (p.height || 1) };
    };
    editDrag<Grip>(el, edit, {
      start: (e, at) => {
        const from = edit.value();
        const { x, y } = on(at);
        const pressed = (e.target as Element | null)?.closest?.<HTMLElement>('[data-crop-handle]')?.dataset.cropHandle;
        // beside the picture
        if (!pressed && (x < 0 || x > 1 || y < 0 || y > 1)) return undefined;
        // the press takes no selection and starts no native drag; the focus is moved here
        e.preventDefault();
        el.focus({ preventScroll: true });
        const inside = from && x >= from.x && x <= from.x + from.width && y >= from.y && y <= from.y + from.height;
        return { from, x, y, handle: (pressed as CropHandle | undefined) ?? (inside ? 'move' : undefined) };
      },
      move: ({ from, handle, x, y }, at) => {
        const to = on(at);
        const r = pictureRect(el, pictureIn(el));
        const gone = Math.hypot((to.x - x) * r.width, (to.y - y) * r.height);
        // back where it was pressed: the box there was, as it was
        if (from && handle ? !gone : gone < DrawSlop) return void edit.change(from);
        set(from && handle ? dragCrop(from, handle, to.x - x, to.y - y, min()) : drawCrop({ x, y }, to, min()));
      },
    });
  };

  // ---- Keys: a held one is one edit, and what it did is said when it is let go ----
  const keyUp = endKey(edit);
  let stepped = false;
  const say = (el: HTMLElement) => {
    const box = edit.value();
    announce(labels.box(box && cropPixels(box, size.value)), { from: el });
  };
  const onKeyDown = (e: KeyboardEvent) => {
    if (e.ctrlKey || e.metaKey) return;
    const el = e.currentTarget as HTMLElement;
    if (e.key === 'Delete' || e.key === 'Backspace') {
      if (edit.by === 'pointer') return;
      e.preventDefault();
      // an arrow still down (or its keyup lost) has done its step
      edit.end('commit');
      if (edit.value()) edit.change(undefined);
      // no box to clear, but a host that follows its content is told that none is wanted; no step of an undo
      else props.onChange(undefined);
      say(el);
      return;
    }
    const arrow = Arrows[e.key];
    if (!arrow) return;
    // never the page's scroll, nor (with Alt) its history
    e.preventDefault();
    if (edit.by === 'pointer') return;
    const box = edit.value();
    const { width, height } = size.value;
    // a picture with no size has no pixel to step by
    if ((!box && !e.altKey) || !(width > 0 && height > 0)) return;
    edit.begin('key');
    const step = e.shiftKey ? 10 : 1;
    const dx = (arrow[0] * step) / width;
    const dy = (arrow[1] * step) / height;
    set(dragCrop(clampCrop(box ?? WholeBox, min()), e.altKey ? 'se' : 'move', dx, dy, min()));
    stepped = true;
  };
  const onKeyEnd = (e: Event) => {
    keyUp(e);
    if (!stepped || edit.by) return;
    stepped = false;
    say(e.currentTarget as HTMLElement);
  };

  // the box's elements stay through a drag: a press is on one of them
  const boxed = derive(value, (box) => !!box);
  let last = '';
  const boxPlace = derive(value, (box) => (last = box ? cropStyle(box) : last));
  const data = Object.fromEntries(Object.entries(props.data ?? {}).map(([k, v]) => [`data-${k}`, v]));
  return (
    <div
      {...data}
      class={classes.crop}
      ref={draggable}
      style={props.style}
      role="application"
      aria-label={labels.name}
      aria-description={labels.keys}
      tabIndex={derive(ready, (r) => (r ? 0 : undefined))}
      onKeyDown={onKeyDown}
      onKeyUp={onKeyEnd}
      onBlur={onKeyEnd}
    >
      {props.children}
      <div data-crop-frame="" class={classes.frame} style={place}>
        {props.over}
        <Show when={boxed}>
          {() => (
            <div data-crop-box="" class={classes.box} style={boxPlace}>
              {CropHandles.map((h) => (
                <span data-crop-handle={h} class={classes.handle} />
              ))}
            </div>
          )}
        </Show>
      </div>
    </div>
  );
}
