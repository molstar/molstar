/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { embed } from './embed.js';

const Entry = 'struct-notebook/crabp2';

interface Saved {
  readonly notes: string;
  readonly figure: string;
  readonly at: string;
}

/** The entry of this browser, if it was saved. */
const read = (): Saved | undefined => JSON.parse(localStorage.getItem(Entry) ?? 'null') ?? undefined;
const toText = (bytes: Uint8Array) => btoa(Array.from(bytes, (b) => String.fromCharCode(b)).join(''));
const toBytes = (text: string) => Uint8Array.from(atob(text), (c) => c.charCodeAt(0));

/** The page: an entry whose figure and notes are saved together, and are there when it is opened again. */
export async function start(file = '../../../data/examples/1cbs_full.bcif', theme: 'light' | 'dark' = 'light') {
  const page = document.querySelector<HTMLElement>('.page')!;
  const at = <T extends HTMLElement>(id: string) => page.querySelector<T>(`#${id}`)!;
  const turn = (to: 'light' | 'dark') => {
    page.dataset.page = theme = to;
    at('theme').textContent = to === 'light' ? 'Dark' : 'Light';
  };
  turn(theme);
  at('theme').onclick = () => turn(theme === 'light' ? 'dark' : 'light');

  const saved = read();
  const notes = at<HTMLTextAreaElement>('notes');
  const save = at<HTMLButtonElement>('save');
  const say = (text: string) => void (at('saved').textContent = text);
  const savedAt = (when: string) =>
    say(`Saved ${new Date(when).toLocaleString([], { dateStyle: 'medium', timeStyle: 'short' })}`);
  if (saved) {
    notes.value = saved.notes;
    savedAt(saved.at);
  }

  const figure = await embed(file, saved && toBytes(saved.figure));
  save.disabled = false;
  save.onclick = async () => {
    save.disabled = true;
    try {
      const now: Saved = { notes: notes.value, figure: toText(await figure.save()), at: new Date().toISOString() };
      localStorage.setItem(Entry, JSON.stringify(now));
      savedAt(now.at);
    } catch (e) {
      say(`Not saved: ${e instanceof Error ? e.message : e}`);
    } finally {
      save.disabled = false;
    }
  };
  return [figure];
}
