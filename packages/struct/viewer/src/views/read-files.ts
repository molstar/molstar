/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';

/**
 * Dropped or picked files as the dispatcher takes them: name and bytes (the engine reads no DOM `File`). A task, so a
 * large file's read shows in the status line before its load does; one that cannot be read (moved, no permission) is
 * told to `failed`, and gives none. It has no Cancel: a `File`'s read does not stop; `signal` gives up waiting for it.
 *
 * Files taken while others are read are given after those, so what the caller runs with them joins the command lane in
 * the order the files came (a small file does not pass a large one).
 */
export function readFiles(
  plugin: Pick<StructPlugin, 'runTask'>,
  files: readonly File[],
  failed: (message: string) => void,
  signal?: AbortSignal,
): Promise<ReadFile[] | undefined> {
  const before = Turns.get(plugin);
  const given = async () => {
    const read = await Promise.race([readAll(plugin, files, failed), stopped(signal)]);
    if (read) await Promise.race([before, stopped(signal)]);
    return signal?.aborted ? undefined : read;
  };
  const mine = given();
  // the next after this one and those before it, however this one ends
  Turns.set(plugin, Promise.allSettled([before, mine]));
  return mine;
}

/** A file read: its name and bytes. */
interface ReadFile {
  name: string;
  bytes: Uint8Array;
}

/** When the files taken so far have been given, by plugin. */
const Turns = new WeakMap<object, Promise<unknown>>();

/** Settles as `signal` aborts; never without one. */
const stopped = (signal: AbortSignal | undefined) =>
  new Promise<undefined>((resolve) => {
    if (signal?.aborted) resolve(undefined);
    else signal?.addEventListener('abort', () => resolve(undefined), { once: true });
  });

/** Files in a few words: the one's name, or how many. */
export const filesWords = (files: readonly { readonly name: string }[]) =>
  files.length === 1 ? files[0].name : `${files.length} files`;

async function readAll(
  plugin: Pick<StructPlugin, 'runTask'>,
  files: readonly File[],
  failed: (message: string) => void,
): Promise<ReadFile[] | undefined> {
  const what = filesWords(files);
  try {
    return await plugin.runTask(
      `Reading ${what}`,
      () => Promise.all(files.map(async (f) => ({ name: f.name, bytes: new Uint8Array(await f.arrayBuffer()) }))),
      { cancellable: false },
    );
  } catch {
    failed(`${what} could not be read`);
    return undefined;
  }
}

/** Says at the status line that files could not be read (the task's own entry is in the Log already). */
export const cannotRead =
  (viewer: { readonly status: { post(text: string, level: 'error', options: { log: false }): void } }) =>
  (message: string) =>
    viewer.status.post(message, 'error', { log: false });
