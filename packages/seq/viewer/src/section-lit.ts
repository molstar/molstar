/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ResolvedView } from '@molstar/seq-core/view';
import { type Describer, describerFor } from './describe.js';
import type { SeqViewer } from './viewer.js';

// A folded section's lit item (_spec/README.md "ViewModel", Groups: a section's fold; core's "Render", Track groups, A
// folded section): the hover card's title of the item hovered, else of the item the selection was made on, given to
// the frame by section (`FrameInput.lit`) for each folded section on that item's system. One record while the words
// hold: the frame's key is its identity.

export class SectionLit {
  private _selection: unknown;
  /** The title of the item the selection was made on, and its system. */
  private _selected: { title: string; system: string } | undefined;
  private _key = '';
  private _out: Readonly<Record<string, string>> | undefined;
  private _words: Describer | undefined;

  constructor(private readonly viewer: SeqViewer) {}

  /** The lit item's words by folded section; undefined when no section is folded or nothing is lit. */
  of(resolved: ResolvedView): Readonly<Record<string, string>> | undefined {
    const v = this.viewer;
    let any = false;
    for (const s of resolved.sections) if (v.view.isSectionFolded(s.address)) any = true;
    if (!any) return (this._out = undefined);
    const hover = v.hover.active && v.hover.current.element ? v.hover.current : undefined;
    const words = (this._words ??= describerFor({
      spec: v.spec,
      store: v.store,
      addresses: v.addresses,
      view: v.view,
      layout: () => v.frame?.layout,
    }));
    const hovered = hover && words.describe(hover)?.title;
    // the selection made on the hovered item keeps its words; another change (a command, a clear) drops them
    const sel = v.selection.value.value;
    if (sel !== this._selection) {
      this._selection = sel;
      const on =
        hover && sel.elements.keys.some((k) => k.owner === hover.element!.owner && k.key === hover.element!.key);
      this._selected = on && hovered && hover.system ? { title: hovered, system: hover.system } : undefined;
    }
    const lit = hovered && hover?.system ? { title: hovered, system: hover.system } : this._selected;
    let key = '';
    const out: Record<string, string> = {};
    if (lit)
      for (const s of resolved.sections)
        if (v.view.isSectionFolded(s.address) && s.axis.system === lit.system) {
          out[s.address] = lit.title;
          key += `${s.address}\u0000${lit.title}\u0000`;
        }
    if (key === this._key && this._out) return this._out;
    this._key = key;
    return (this._out = key ? out : undefined);
  }
}
