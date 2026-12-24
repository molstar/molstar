/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { dragHasFiles, onCleanup, Show } from '../../dom/index.js';
import { classes } from './_generated/file-drop.module.css.js';

/** Files dragged over the parent it is put in: an overlay saying what a drop does; dropped, they go to `onDrop`. */
export function FileDrop(props: { onDrop: (files: File[]) => void; label: string; formats?: string }) {
  const over = new State(false);
  let depth = 0;
  const hasFiles = dragHasFiles;
  const target = () => (anchor.parentElement ?? anchor) as HTMLElement;
  const anchor = (<span hidden />) as HTMLElement;
  queueMicrotask(() => {
    const t = target();
    t.addEventListener('dragenter', enter);
    t.addEventListener('dragover', overHandler);
    t.addEventListener('dragleave', leave);
    t.addEventListener('drop', drop);
  });
  const enter = (e: DragEvent) => {
    if (!hasFiles(e)) return;
    depth++;
    over.set(true);
  };
  const overHandler = (e: DragEvent) => {
    if (!hasFiles(e)) return;
    e.preventDefault();
    // A drop opens a copy of the files (the cursor says so), never moves them.
    if (e.dataTransfer) e.dataTransfer.dropEffect = 'copy';
  };
  const leave = () => {
    depth = Math.max(0, depth - 1);
    if (depth === 0) over.set(false);
  };
  const drop = (e: DragEvent) => {
    if (!hasFiles(e)) return;
    depth = 0;
    over.set(false);
    // A view under the drop that took it (prevented its default) handled it: not this one's too.
    if (e.defaultPrevented) return;
    e.preventDefault();
    const files = [...(e.dataTransfer?.files ?? [])];
    if (files.length) props.onDrop(files);
  };
  onCleanup(() => {
    const t = target();
    t.removeEventListener('dragenter', enter);
    t.removeEventListener('dragover', overHandler);
    t.removeEventListener('dragleave', leave);
    t.removeEventListener('drop', drop);
  });
  return (
    <>
      {anchor}
      <Show when={over}>
        {() => (
          <div class={classes.drop}>
            <div class={classes.dropText}>
              <span>{props.label}</span>
              {props.formats ? <span class={classes.dropFormats}>{props.formats}</span> : null}
            </div>
          </div>
        )}
      </Show>
    </>
  );
}
