/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The values an attribute, the URL, an option, a method of the host and a command take alike (viewer › Hosts, Values).

import { MinGroupSize } from '@molstar/ui/shell/layout';
import { ThemeNames } from '@molstar/ui/styles/theme';
import { fields, number, oneOf, problemOf } from './shape.js';

/** The panel's states, and the ways its controls show (`view.set-layout`). */
export const PanelStates = ['full', 'collapsed', 'hidden'] as const;
export const ControlsDisplays = ['auto', 'desktop', 'compact'] as const;
export const LayoutModes = [...ControlsDisplays, 'embedded'] as const;
/** The panel's width, px: the shell's least, and the widest a page asks for. */
export const PanelWidths = { min: MinGroupSize, max: 1200 } as const;

export const ThemeShape = oneOf(ThemeNames);
export const PanelShape = oneOf(PanelStates);
export const ControlsShape = oneOf(ControlsDisplays);
export const WidthShape = number(PanelWidths.min, PanelWidths.max);

/** What the host's `setPanel` takes. */
export interface PanelChange {
  readonly panel?: (typeof PanelStates)[number];
  readonly width?: number;
}
export const PanelChangeShape = fields<PanelChange>({ panel: PanelShape, width: WidthShape }, {});
const LayoutArgs = fields<PanelChange & { readonly controls?: (typeof ControlsDisplays)[number] }>(
  { panel: PanelShape, controls: ControlsShape, width: WidthShape },
  {},
);

/** What is wrong with `view.set-layout`'s arguments: the field and why; undefined: nothing. */
export function layoutProblem(args: object): { readonly field: string; readonly message: string } | undefined {
  const p = problemOf(LayoutArgs, args);
  return p && { field: p.at, message: `${p.at}: ${p.why}` };
}

export const themeProblem = (theme: unknown) => problemOf(ThemeShape, theme)?.why;
