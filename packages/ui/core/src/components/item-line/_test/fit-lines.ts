/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type FitBlock, type FitItem, type LineForm, type LineLayout, lineFit } from '../line-fit.js';

// The lines the fit's tests lay out: a drawing app's tools, activity, selection, fields, chip and view as items.

export const LinePriority = { option: 10, view: 20, subject: 25, tools: 30, activity: 40 } as const;
export type Kind = 'tools' | 'activity' | 'subject' | 'option' | 'view';

export const Blocks = {
  tools: { id: 'tools' },
  activity: { id: 'activity' },
  options: { id: 'options', menu: 28 },
  chip: { id: 'chip', bare: true },
  view: { id: 'view', menu: 72 },
} satisfies Record<string, FitBlock>;
export const blockOf = (kind: Kind): FitBlock =>
  kind === 'subject' || kind === 'option' ? Blocks.options : Blocks[kind];

const Two: readonly LineForm[] = ['full', 'menu'];

/** Plain tools (`tools` buttons), fields (their widths) and view buttons, the view in its menu below `below` px. */
export function plainItems(tools: number, options: readonly number[], view: number, below = 800, chip = 0): FitItem[] {
  const items: FitItem[] = [];
  if (tools > 0)
    items.push({
      block: Blocks.tools,
      priority: LinePriority.tools,
      forms: Two,
      widths: [tools * 28, 0],
      button: true,
    });
  for (const w of options)
    items.push({ block: Blocks.options, priority: LinePriority.option, forms: Two, widths: [w, 0] });
  if (chip) items.push({ block: Blocks.chip, priority: 0, forms: ['full'], widths: [chip] });
  for (let i = 0; i < view; i++)
    items.push({
      block: Blocks.view,
      priority: LinePriority.view,
      forms: ['full', 'icon', 'menu'],
      widths: [28, 28, 0],
      menuBelow: below,
      button: true,
    });
  return items;
}

/** A layout as the drawing app reads it: its name with the view's menu told apart, and how many fields are on the line. */
export function read(items: readonly FitItem[], l: LineLayout) {
  const inMenu = (i: number) => items[i].forms[l.steps[i]] === 'menu';
  const view = items.some((it, i) => it.block.id === 'view' && inMenu(i));
  return {
    fit: l.fit === 'menus' ? (view ? 'view-menu' : 'full') : l.fit,
    shown: items.filter((it, i) => it.block.id === 'options' && it.forms.includes('menu') && !inMenu(i)).length,
    steps: l.steps,
  };
}

export const fitAt = (free: number, items: readonly FitItem[], compact = false) =>
  read(items, lineFit({ free, compact, items }));
