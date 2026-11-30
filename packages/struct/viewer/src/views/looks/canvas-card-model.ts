/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas settings card's model (viewer › Looks › Canvas settings), with no DOM: the look's sections as the one form
// each (the engine's params, `canvasLookParams`), in the design's order (Background, Lighting and effects, Marking,
// Camera, Clipping), then This device (the device's settings, folded). Every edit is a transaction (ui commands §4.8): a
// look row's on its section of `models.canvas` (`look:<view>/<section>`, `canvas.set`, a drag live, one step), a device
// row's on its setting (`settings.set { area: 'device' }`, a preference, no step). The forms load in place when the look
// changes (committed ⊕ pending: an undo, a session, another view); a row held by its press keeps what is being edited.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { Transaction } from '@molstar/ui/commands/transactions';
import { parsePath, valueAt, withValueAt } from '@molstar/ui/forms/params-paths';
import { settingEdit, through, topName } from '../edit-through.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DeviceParams } from '@molstar/struct-plugin/features/canvas/device';
import { type CanvasLook, patchLook } from '@molstar/struct-plugin/features/canvas/look';
import {
  type CanvasLookSection,
  canvasLookParams,
  canvasLookPatch,
  canvasLookValues,
} from '@molstar/struct-plugin/features/canvas/look-params';

/** The device's groups (the canvas's design: Performance, Graphics backend, XR), then the camera and the controls. */
export const DeviceGroups: readonly (readonly [id: DeviceGroup, title: string, keys: readonly string[]])[] = [
  [
    'performance',
    'Performance',
    [
      'pixelScale',
      'resolutionMode',
      'pickScale',
      'multiSample',
      'sharpening',
      'transparency',
      'hiZ',
      'illuminationBudget',
      'illuminationPace',
      'frameRateCap',
      'renderWhileHidden',
    ],
  ],
  ['backend', 'Graphics backend', ['backend', 'powerPreference']],
  ['xr', 'XR', ['xr', 'stereo']],
  ['controls', 'Camera and controls', ['animate', 'cameraHelper', 'rotateSpeed', 'zoomSpeed', 'reducedMotion']],
];
export type DeviceGroup = 'performance' | 'backend' | 'xr' | 'controls';

/** A part of a card section: one look section's form, or a group of the device's. */
export interface CanvasCardForm {
  readonly id: CanvasLookSection | DeviceGroup;
  readonly title: string;
  readonly form: ParamsFormModel;
}

/** A section of the card: its forms, whether it starts open, whether it is the device's (no undo, not saved). */
export interface CanvasCardSection {
  readonly id: string;
  readonly title: string;
  readonly open: boolean;
  readonly device: boolean;
  readonly forms: readonly CanvasCardForm[];
}

/** The card's sections and the look's sections in each, the design's order. */
export const CanvasCardLayout: readonly {
  id: string;
  title: string;
  open: boolean;
  parts: readonly (readonly [CanvasLookSection, string])[];
}[] = [
  { id: 'background', title: 'Background', open: true, parts: [['background', 'Background']] },
  {
    id: 'lighting',
    title: 'Lighting and effects',
    open: true,
    parts: [
      ['lighting', 'Lighting'],
      ['occlusion', 'Occlusion'],
      ['shadow', 'Shadow'],
      ['outline', 'Outline'],
      ['fog', 'Fog'],
      ['illumination', 'Illumination'],
      ['depthOfField', 'Depth of field'],
      ['bloom', 'Bloom'],
    ],
  },
  { id: 'marking', title: 'Marking', open: false, parts: [['marking', 'Marking']] },
  { id: 'camera', title: 'Camera', open: false, parts: [['camera', 'Camera']] },
  { id: 'clipping', title: 'Clipping', open: false, parts: [['clipping', 'Clipping']] },
];

/**
 * The card's focus (`view.open { section }`): a section's id, and the words of its search after a `|` (Settings' way
 * to a row it found: the card opens that section and shows the row, the same search).
 */
export function lookFocus(section: string, words?: string): string {
  return words ? `${section}|${words}` : section;
}

/** `lookFocus` read back. */
export function readLookFocus(focus: string): { section: string; words?: string } {
  const at = focus.indexOf('|');
  return at < 0 ? { section: focus } : { section: focus.slice(0, at), words: focus.slice(at + 1) };
}

export class CanvasCardModel {
  readonly sections: readonly CanvasCardSection[];
  readonly #look: ReadonlyState<CanvasLook>;
  readonly #forms = new Map<CanvasLookSection, ParamsFormModel>();
  readonly #device = new Map<DeviceGroup, ParamsFormModel>();
  readonly #subs: { unsubscribe(): void }[] = [];

  constructor(
    private readonly plugin: StructPlugin,
    view = 'main',
  ) {
    this.#look = plugin.models.canvas.look(view);
    const params = canvasLookParams();
    const look = this.#look.value;
    const sections: CanvasCardSection[] = CanvasCardLayout.map((s) => ({
      id: s.id,
      title: s.title,
      open: s.open,
      device: false,
      forms: s.parts.map(([id, title]) => {
        const form: ParamsFormModel = new ParamsFormModel(params[id], canvasLookValues(look, id) as never, {
          transactions: { begin: (path) => this.#lookEdit(view, id, form, path) },
        });
        this.#forms.set(id, form);
        return { id, title, form };
      }),
    }));
    const device = plugin.models.settings.device;
    const deviceValues = () => ({ ...PD.getDefaultValues(DeviceParams), ...device.value }) as Record<string, unknown>;
    const all = DeviceParams as unknown as PD.Params;
    const forms: CanvasCardForm[] = DeviceGroups.map(([id, title, keys]) => {
      const params = Object.fromEntries(keys.map((k) => [k, all[k]])) as PD.Params;
      const values = deviceValues();
      const form = new ParamsFormModel(params, Object.fromEntries(keys.map((k) => [k, values[k]])) as never, {
        transactions: { begin: (path) => this.#deviceEdit(path) },
      });
      this.#device.set(id, form);
      return { id, title, form };
    });
    sections.push({ id: 'device', title: 'This device', open: false, device: true, forms });
    this.sections = sections;
    this.#subs.push(
      this.#look.subscribe(() => this.#follow()),
      device.subscribe(() => {
        const values = deviceValues();
        for (const [id, , keys] of DeviceGroups)
          this.#device.get(id)!.load(Object.fromEntries(keys.map((k) => [k, values[k]])) as never);
      }),
    );
  }

  /** A look section's form (a test's handle). */
  form(section: CanvasLookSection | DeviceGroup): ParamsFormModel {
    return (this.#forms.get(section as CanvasLookSection) ?? this.#device.get(section as DeviceGroup))!;
  }

  /**
   * A look row's edit: a transaction on its section of the look (`models.canvas.edit(view, section)`), the section as
   * the row's value makes it (`canvasLookPatch` laid over the look shown), so every reader of the look has it at once.
   */
  #lookEdit(view: string, section: CanvasLookSection, form: ParamsFormModel, path: string): Transaction<unknown> {
    const tx = this.plugin.models.canvas.edit(view, section);
    const steps = parsePath(path);
    return through<unknown, unknown>(
      tx,
      (v) => {
        const look = this.#look.value;
        const values = withValueAt(form.values.value, steps, v);
        return (patchLook(look, canvasLookPatch(section, values as never)) as unknown as Record<string, unknown>)[
          section
        ];
      },
      (s) =>
        s === undefined
          ? undefined
          : valueAt(canvasLookValues({ ...this.#look.value, [section]: s } as CanvasLook, section), steps),
    );
  }

  /** A device row's edit: a transaction on its setting (`settings.set { area: 'device' }`: a preference, no step). */
  #deviceEdit(path: string): Transaction<unknown> {
    const key = topName(path);
    const device = this.plugin.models.settings.device;
    return settingEdit(
      this.plugin,
      'device',
      key,
      derive(device, (d) => (d as Record<string, unknown>)[key]),
    );
  }

  /** The look loaded into the forms, in place (committed ⊕ pending; a held row keeps what is being edited). */
  #follow() {
    const look = this.#look.value;
    for (const [id, form] of this.#forms) form.load(canvasLookValues(look, id) as never);
  }

  dispose() {
    for (const s of this.#subs) s.unsubscribe();
  }
}
