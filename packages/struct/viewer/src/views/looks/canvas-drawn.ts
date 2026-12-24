/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas settings as the canvas draws them (viewer › Looks › Canvas settings, What the canvas draws): a row of what
// the canvas does not compose hidden (an effect it does not list, an optional pass its context lacks), a row the device
// cannot draw disabled with why, the display range's row saying what is in effect. Read from `models.canvas.drawn`
// (the plugin's, the canvas's own effects and passes), never the engine. With no canvas every row shows.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { HostHelp } from '@molstar/ui/forms/params/help';
import type { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { CanvasDrawn } from '@molstar/struct-plugin/features/canvas/model';
import { LookEffectIds } from '@molstar/struct-plugin/features/canvas/look';
import type { CanvasLookSection } from '@molstar/struct-plugin/features/canvas/look-params';

/** A feature of the canvas: an effect it lists (by id) or an optional pass its context composes (by kind). */
type Feature = { readonly effect: string } | { readonly pass: string };

/** The look's sections that are a feature: the effects', illumination (a pass). */
const LookFeatures: Partial<Record<CanvasLookSection, Feature>> = {
  ...Object.fromEntries(Object.entries(LookEffectIds).map(([s, id]) => [s, { effect: id }])),
  illumination: { pass: 'illumination' },
};

/** The device's settings that are a feature, by path (a group's row as `group/row`). */
const DeviceFeatures: Readonly<Record<string, Feature>> = {
  multiSample: { pass: 'multiSample' },
  volumeResolutionScale: { pass: 'volume' },
  illuminationBudget: { pass: 'illumination' },
  illuminationPace: { pass: 'illumination' },
  sharpening: { effect: 'sharpening' },
  'postprocessing/antialiasing': { effect: 'antialiasing' },
};

const composed = (d: CanvasDrawn, f: Feature) =>
  'effect' in f ? d.effects.includes(f.effect) : d.passes.includes(f.pass);
const reasonOf = (d: CanvasDrawn, f: Feature) => {
  const r = d.unsupported['effect' in f ? f.effect : f.pass];
  return r ? `${r[0].toUpperCase()}${r.slice(1)}.` : undefined;
};

/** Whether a look section shows: what the canvas composes (every one with no canvas); the order where it has one. */
export function lookSectionShown(drawn: CanvasDrawn | undefined, section: CanvasLookSection): boolean {
  if (section === 'effectOrder') return !!drawn?.order;
  const f = LookFeatures[section];
  return !drawn || !f || composed(drawn, f);
}

/** Rows drawn with a feature that no row of their own names: by section and row, or by device path. */
const LookNotes: Partial<Record<CanvasLookSection, readonly [row: string, id: string]>> = {
  clipping: ['ghost', 'clipGhost'],
};
const DeviceNotes: Readonly<Record<string, readonly string[]>> = {
  transparency: ['wboit', 'dpoit'],
  volumeResolutionScale: ['volume'],
};

/** Where the code of the features `ids` is (a lazy canvas part, plugin › Canvas › Parts): none once it is in. */
function noteOf(drawn: CanvasDrawn | undefined, ids: readonly string[]): string | undefined {
  if (ids.some((id) => drawn?.loading?.includes(id))) return 'Loading…';
  if (ids.some((id) => drawn?.failed?.[id] !== undefined))
    return 'Could not be loaded. Turn it off and on to try again.';
  return undefined;
}

/**
 * Disables a look section's row where the device cannot draw it: its effect's row, illumination's switch row (its rows
 * are behind the switch). A part still loading, or that could not be, is a note under the row, the row as it is.
 */
export function disableLookSection(form: ParamsFormModel, drawn: CanvasDrawn | undefined, section: CanvasLookSection) {
  const note = LookNotes[section];
  if (note) form.note(note[0], noteOf(drawn, [note[1]]));
  const f = LookFeatures[section];
  if (!f) return;
  form.disable(section, drawn ? reasonOf(drawn, f) : undefined);
  form.note(section, noteOf(drawn, ['effect' in f ? f.effect : f.pass]));
}

/** The reason Illumination's device rows (its budget and pace) give while it is off. */
const IlluminationOff = 'Turn on Illumination to change this.';

/**
 * The device's params of a form (`params`, its rows by key) as the canvas draws them: a row of what it does not compose
 * hidden (a group's row in a copy of the group).
 */
export function deviceParamsOf(params: PD.Params, drawn: CanvasDrawn | undefined): PD.Params {
  if (!drawn) return params;
  const out: Record<string, PD.Any> = { ...params };
  for (const [path, f] of Object.entries(DeviceFeatures)) {
    if (composed(drawn, f)) continue;
    const [key, row] = path.split('/');
    const p = out[key];
    if (!p) continue;
    if (!row) out[key] = { ...p, isHidden: true };
    else {
      const group = p as PD.Group<PD.Params>;
      if (group.params[row])
        out[key] = { ...group, params: { ...group.params, [row]: { ...group.params[row], isHidden: true } } };
    }
  }
  // the backends the plugin's canvas may be made with; a choice of one is none
  const { backend } = out;
  const offered = drawn.backends;
  if (backend && offered)
    out.backend = {
      ...backend,
      options: (backend as PD.Select<string>).options.filter(([id]) => (offered as readonly string[]).includes(id)),
      ...(offered.length <= 2 ? { isHidden: true } : {}),
    } as PD.Any;
  return out;
}

/** The device rows that only mean something while Illumination is on (its budget and pace). */
const IlluminationRows: ReadonlySet<string> = new Set(['illuminationBudget', 'illuminationPace']);

/**
 * Disables a device form's rows the device cannot draw, with why (enabled again where it can); `illuminationOn` false:
 * Illumination's budget and pace too (`IlluminationOff`), the device's reason first. A part's loading is a note, as in
 * `disableLookSection`.
 */
export function disableDevice(form: ParamsFormModel, drawn: CanvasDrawn | undefined, illuminationOn = true) {
  const params = form.params as PD.Params;
  for (const [path, f] of Object.entries(DeviceFeatures)) {
    if (!(path.split('/')[0] in params)) continue;
    const off = !illuminationOn && IlluminationRows.has(path) ? IlluminationOff : undefined;
    form.disable(path, (drawn ? reasonOf(drawn, f) : undefined) ?? off);
    if ('effect' in f) form.note(path, noteOf(drawn, [f.effect]));
    else if (path === 'multiSample') form.note(path, noteOf(drawn, [f.pass]));
  }
  for (const [path, ids] of Object.entries(DeviceNotes)) if (path in params) form.note(path, noteOf(drawn, ids));
}

/**
 * What of `drawn` the params depend on (the rows hidden, the order's fields): the forms made again when it changes.
 * Not the display range: its status is the row's help (`displayRangeHelp`), so a screen change replaces no form.
 */
export function drawnParamsKey(drawn: CanvasDrawn | undefined): string {
  if (!drawn) return '';
  const order = Object.keys((drawn.order as PD.Group<PD.Params> | undefined)?.params ?? {});
  // sorted: a lazy part that loaded changes its place in the canvas's list, not the rows
  return JSON.stringify([[...drawn.effects].sort(), [...drawn.passes].sort(), order.sort(), drawn.backends ?? []]);
}

/**
 * The display range row's help: its description, then what is in effect (`drawn.displayRange`, "HDR: off"), followed
 * in place (a screen change, another range asked); none for another row.
 */
export function displayRangeHelp(
  drawn: ReadonlyState<CanvasDrawn | undefined>,
  path: string,
  param: PD.Any,
): HostHelp | undefined {
  if (path !== 'displayRange') return undefined;
  return () =>
    derive(drawn, (d) => ({
      description: d ? `${param.description ?? ''} (${d.displayRange})`.trim() : (param.description ?? ''),
    }));
}
