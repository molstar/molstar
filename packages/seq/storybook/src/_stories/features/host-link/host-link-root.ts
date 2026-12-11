/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { DefaultSeqViewerSpec } from '@molstar/seq-viewer/default-spec';
import { createSeqViewer } from '@molstar/seq-viewer/viewer';
import { defineElements, onCleanup } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';
import { type ItemsLink, Items, itemsSpec, linkItems } from './compose.js';

// The host link's story: a Seq* view of a short sequence beside a host's list of items, linked by `linkHost` through
// the host's map. A row of the list lights when Seq* hovers a position of its item and is marked when selected; the
// pointer over a row lights its ranges in Seq*. The log under it lists the messages that cross. The element is a UI
// root, so the theme's tokens apply; the viewer and the link end when Storybook removes the story.

export interface HostLinkStory {
  readonly hint: string;
}

const Box = 'display: grid; gap: var(--msui-space-2); min-width: 0; align-content: start;';
const Title =
  'margin: 0; font-size: var(--msui-text-sm); font-weight: var(--msui-weight-strong); color: var(--msui-text-muted);';
const Row =
  'display: flex; gap: var(--msui-space-3); padding: var(--msui-space-1) var(--msui-space-2); border: 1px solid var(--msui-line); border-radius: var(--msui-radius-sm, 4px); cursor: pointer; user-select: none;';

function titled(title: string, ...body: HTMLElement[]): HTMLElement {
  const el = document.createElement('div');
  el.style.cssText = Box;
  const h = document.createElement('h4');
  h.style.cssText = Title;
  h.textContent = title;
  el.append(h, ...body);
  return el;
}

const span = (ranges: readonly (readonly [number, number])[]) => ranges.map(([s, e]) => `${s + 1}–${e}`).join(' and ');

class HostLinkRoot extends UiElement<HostLinkStory> {
  static readonly tag = 'seq-host-link-root';

  protected render(story: HostLinkStory): HTMLElement {
    const root = document.createElement('div');
    root.style.cssText =
      'display: grid; gap: var(--msui-space-5); padding: var(--msui-space-5); min-height: 100vh; align-content: start; background: var(--msui-bg); color: var(--msui-text); font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);';
    const hint = document.createElement('p');
    hint.style.cssText = 'margin: 0; color: var(--msui-text-muted); max-width: 72ch;';
    hint.textContent = story.hint;
    const canvasHost = document.createElement('div');
    canvasHost.style.cssText = 'min-width: 0;';
    const list = document.createElement('div');
    list.style.cssText = 'display: grid; gap: var(--msui-space-1); max-width: 40ch;';
    const logEl = document.createElement('pre');
    logEl.style.cssText =
      'margin: 0; padding: var(--msui-space-3); min-height: 12em; overflow: auto; font: var(--msui-text-xs) / var(--msui-leading-xs) var(--msui-font-mono); background: var(--msui-surface, transparent); border: 1px solid var(--msui-line);';
    root.append(hint, titled('Seq*', canvasHost), titled('The host’s items', list), titled('Messages', logEl));

    const viewer = createSeqViewer(DefaultSeqViewerSpec(), canvasHost);
    let linked: ItemsLink | undefined;
    const offs: (() => void)[] = [];
    let gone = false;
    onCleanup(() => {
      gone = true;
      for (const off of offs.splice(0)) off();
      linked?.dispose();
      viewer.retire();
    });

    const rows = Items.map((it) => {
      const row = document.createElement('div');
      row.style.cssText = Row;
      row.dataset.item = it.id;
      const name = document.createElement('strong');
      name.textContent = it.name;
      const where = document.createElement('span');
      where.style.cssText = 'color: var(--msui-text-muted);';
      where.textContent = `positions ${span(it.ranges)}`;
      row.append(name, where);
      row.addEventListener('pointerenter', () => linked?.host.hover(it.id));
      row.addEventListener('pointerleave', () => linked?.host.hover(null));
      row.addEventListener('click', (e) => linked?.host.click(it.id, e.metaKey || e.ctrlKey));
      list.append(row);
      return row;
    });

    void (async () => {
      await viewer.load(itemsSpec());
      await viewer.settle();
      if (gone) return;
      const l = (linked = linkItems(viewer));
      const show = () => {
        const lit = l.host.lit.value;
        const selected = l.host.selected.value;
        Items.forEach((it, i) => {
          const r = rows[i];
          r.style.background = lit.includes(it.id) ? 'var(--msui-accent-soft, rgba(80, 140, 255, 0.2))' : '';
          r.style.borderColor = selected.includes(it.id) ? 'var(--msui-accent, #3a6ff0)' : '';
          r.dataset.lit = String(lit.includes(it.id));
          r.dataset.selected = String(selected.includes(it.id));
        });
        logEl.textContent = l.log.value.join('\n');
      };
      show();
      offs.push(l.host.lit.listen(show), l.host.selected.listen(show), l.log.listen(show));
    })();
    return root;
  }
}

defineElements([HostLinkRoot]);

/** A Storybook `render` result: the view and the host's list linked. */
export function hostLinkStory(story: HostLinkStory): HTMLElement {
  const el = document.createElement(HostLinkRoot.tag) as HostLinkRoot;
  el.model = story;
  return el;
}
