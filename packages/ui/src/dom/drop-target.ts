/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { on } from './scoped.js';

// A per-element drop target for files (dom §6): the shell's whole-area drop is one overlay over everything, this is one
// element that takes the files dropped on it. It reacts to drags carrying files only; every handler of a drag is made
// once, so a drag over allocates nothing.

/** Whether a drag carries files (a drag of text or a link does not). No array is made: it runs on every drag-over. */
export function dragHasFiles(e: DragEvent): boolean {
  const types = e.dataTransfer?.types;
  if (!types) return false;
  for (let i = 0; i < types.length; i++) if (types[i] === 'Files') return true;
  return false;
}

export interface DropTargetOptions {
  /** The files dropped on the element, in the order the browser gives them: one call a gesture. */
  onDrop(files: File[]): void;
  /** Told when a drag carrying files enters or leaves the element (only when that flips). */
  onOver?(over: boolean): void;
}

/**
 * Makes `el` take dropped files while the current scope lives; returns a function that stops it sooner. While a drag
 * with files is over it (or over what it holds), `el` carries `data-dragging`; the cursor says copy. The drop's default
 * is prevented, so the shell's whole-area drop leaves it alone (it still clears its overlay: the event bubbles on), and
 * so does a target around it: the innermost takes the files.
 */
export function dropTarget(el: HTMLElement, options: DropTargetOptions): () => void {
  let depth = 0;
  const set = (over: boolean) => {
    if (over === el.hasAttribute('data-dragging')) return;
    el.toggleAttribute('data-dragging', over);
    options.onOver?.(over);
  };
  const stops = [
    on<DragEvent>(el, 'dragenter', (e) => {
      if (!dragHasFiles(e)) return;
      depth++;
      set(true);
    }),
    on<DragEvent>(el, 'dragover', (e) => {
      if (!dragHasFiles(e)) return;
      e.preventDefault();
      // a drop opens a copy of the files (the cursor says so), never moves them
      if (e.dataTransfer) e.dataTransfer.dropEffect = 'copy';
    }),
    on<DragEvent>(el, 'dragleave', () => {
      depth = Math.max(0, depth - 1);
      if (depth === 0) set(false);
    }),
    on<DragEvent>(el, 'drop', (e) => {
      if (!dragHasFiles(e)) return;
      depth = 0;
      set(false);
      // a target inside this one took it already (its default is prevented): once
      if (e.defaultPrevented) return;
      e.preventDefault();
      const files = [...(e.dataTransfer?.files ?? [])];
      if (files.length) options.onDrop(files);
    }),
  ];
  return () => {
    for (const stop of stops) stop();
    depth = 0;
    set(false);
  };
}
