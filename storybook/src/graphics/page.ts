/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The settings beside a canvas in the Graphics stories, and the page of one canvas with them.

import { Color } from '@molstar/core/util/color';
import { type Backend, Backends, type Scene, Stage } from './stage.js';

function labelled(name: string, ...content: HTMLElement[]) {
  const label = document.createElement('label');
  label.append(name, ...content);
  return label;
}

export function select<T extends string>(name: string, options: Record<T, string>, value: T, set: (v: T) => void) {
  const el = document.createElement('select');
  for (const [k, text] of Object.entries<string>(options)) el.add(new Option(text, k, false, k === value));
  el.addEventListener('change', () => set(el.value as T));
  return labelled(name, el);
}

export function slider(
  name: string,
  [min, max, step]: [number, number, number],
  value: number,
  set: (v: number) => void,
  show = (v: number) => `${v}`,
) {
  const el = document.createElement('input');
  Object.assign(el, { type: 'range', min, max, step, value });
  const out = document.createElement('output');
  out.textContent = show(value);
  el.addEventListener('input', () => {
    out.textContent = show(el.valueAsNumber);
    set(el.valueAsNumber);
  });
  return labelled(name, el, out);
}

export function check(name: string, value: boolean, set: (v: boolean) => void) {
  const el = document.createElement('input');
  Object.assign(el, { type: 'checkbox', checked: value });
  el.addEventListener('change', () => set(el.checked));
  const label = document.createElement('label');
  label.className = 'check';
  label.append(el, name);
  return label;
}

export function color(name: string, value: Color, set: (v: Color) => void) {
  const el = document.createElement('input');
  Object.assign(el, { type: 'color', value: Color.toHexStyle(value) });
  el.addEventListener('input', () => set(Color(parseInt(el.value.slice(1), 16))));
  return labelled(name, el);
}

export function group(name: string, ...content: HTMLElement[]) {
  const set = document.createElement('fieldset');
  const legend = document.createElement('legend');
  legend.textContent = name;
  set.append(legend, ...content);
  return set;
}

const Styles = `
graphics-page { display: block; }
.gs-page { display: grid; grid-template-columns: 1fr 19rem; height: 100vh; background: #f6f6f4; color: #222;
  font: 13px/1.45 system-ui, sans-serif; }
.gs-stage { position: relative; min-width: 0; min-height: 0; overflow: hidden; }
.gs-stage canvas { position: absolute; inset: 0; width: 100%; height: 100%; }
.gs-form { padding: 1rem; background: #fff; border-left: 1px solid #ddd; overflow: auto;
  display: flex; flex-direction: column; gap: .6rem; }
.gs-form h1 { font-size: 1.1rem; margin: 0; }
.gs-form p { margin: 0 0 .4rem; color: #555; }
.gs-form label { display: grid; grid-template-columns: 6.5rem 1fr 3rem; align-items: center; gap: .3rem; }
.gs-form label.check { display: flex; gap: .4rem; }
.gs-form input[type=range], .gs-form select { min-width: 0; }
.gs-form output { text-align: right; color: #666; }
.gs-form fieldset { border: 1px solid #ddd; display: flex; flex-direction: column; gap: .4rem; padding: .4rem .6rem; }
.gs-form .note { min-height: 1.4em; font-weight: 600; color: #222; }
@media (max-width: 760px) {
  .gs-page { grid-template-columns: 1fr; grid-template-rows: 1fr minmax(8rem, 45%); }
  .gs-form { border-left: 0; border-top: 1px solid #ddd; }
}
`;

export function addStyles(id: string, text: string) {
  if (document.getElementById(id)) return;
  const style = document.createElement('style');
  style.id = id;
  style.textContent = text;
  document.head.append(style);
}

export interface Page<S extends object> {
  title: string;
  text: string;
  settings: () => S;
  /** the settings' controls; `changed` after one was moved, `reset` to see the whole scene again */
  controls: (s: S, changed: (reset?: boolean) => void) => HTMLElement[];
  scene: (s: S, stage: Stage) => Scene | Promise<Scene>;
  /** once a canvas is made: what the user does on it; `note` a line of text for it */
  opened?: (stage: Stage, note: HTMLElement, s: S) => void;
}

/** One canvas, the settings beside it */
class PageElement extends HTMLElement {
  page!: Page<object>;
  private stage: Stage | undefined;
  private settings!: object;
  private busy = false;
  private again: { reset: boolean } | undefined;
  private backend: Backend = 'webgl2';
  private readonly note = document.createElement('div');

  connectedCallback() {
    addStyles('gs-styles', Styles);
    this.className = 'gs-page';
    this.settings = this.page.settings();
    const form = document.createElement('div');
    form.className = 'gs-form';
    const title = document.createElement('h1');
    title.textContent = this.page.title;
    const text = document.createElement('p');
    text.textContent = this.page.text;
    this.note.className = 'note';
    form.append(
      title,
      text,
      ...this.page.controls(this.settings, (reset) => void this.update(!!reset)),
      select('Drawn with', Backends, this.backend, (v) => {
        this.backend = v;
        void this.open();
      }),
    );
    if (this.page.opened) form.append(this.note);
    this.append(form);
    void this.open();
  }

  disconnectedCallback() {
    this.stage?.dispose();
    this.stage = undefined;
    this.replaceChildren();
  }

  private async open() {
    this.stage?.dispose();
    this.stage?.el.remove();
    const stage = (this.stage = new Stage());
    this.prepend(stage.el);
    if (!(await stage.start(this.backend))) return;
    this.note.textContent = '';
    this.page.opened?.(stage, this.note, this.settings);
    stage.canvas3d!.animate();
    void this.update(true);
  }

  private async update(reset: boolean) {
    if (this.busy) {
      this.again = { reset: reset || !!this.again?.reset };
      return;
    }
    this.busy = true;
    try {
      const { stage } = this;
      if (stage?.canvas3d) stage.show(await this.page.scene(this.settings, stage), reset);
    } finally {
      this.busy = false;
    }
    const { again } = this;
    this.again = undefined;
    if (again) void this.update(again.reset);
  }
}

if (!customElements.get('graphics-page')) customElements.define('graphics-page', PageElement);

export function renderPage<S extends object>(page: Page<S>) {
  const el = document.createElement('graphics-page') as PageElement;
  el.page = page as unknown as Page<object>;
  return el;
}
