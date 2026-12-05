/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The app's part of the mocks: the selection the lists share, the hover a canvas and a list tell each other, a log.

import { type Item, Items } from './data.js';
import type { SelectionPort } from './grammar.js';

export class Store {
  readonly items = new Items();
  private selected = new Set<string>();
  hovered: string | undefined;
  message = '';
  private readonly listeners = new Set<() => void>();

  subscribe(fn: () => void): () => void {
    this.listeners.add(fn);
    return () => this.listeners.delete(fn);
  }
  private emit() {
    for (const fn of [...this.listeners]) fn();
  }

  readonly port: SelectionPort<string> = {
    value: () => this.selected,
    set: (keys) => {
      this.selected = new Set(keys);
      this.emit();
    },
    clear: () => {
      this.selected = new Set();
      this.emit();
    },
  };
  get selection(): ReadonlySet<string> {
    return this.selected;
  }
  /** Written only when it changes (M2). */
  hover(id: string | undefined) {
    if (this.hovered === id) return;
    this.hovered = id;
    this.emit();
  }
  say(text: string) {
    this.message = text;
    this.emit();
  }

  /** Whether the selection holds the item or what holds it (a file in a selected folder). */
  isMember(item: Item): boolean {
    return this.items.path(item.id).some((i) => this.selected.has(i.id));
  }
  /** Whether the hover names the item: itself, its shape or its folder's shapes. */
  isHovered(item: Item): boolean {
    const h = this.hovered;
    if (!h) return false;
    if (h === item.id) return true;
    const hv = this.items.get(h);
    // a row is lit by its shape's hover; a shape by its file's or folder's
    return item.kind === 'shape'
      ? this.items.path(item.id).some((i) => i.id === h)
      : hv.kind === 'shape' && hv.parent === item.id;
  }
}
