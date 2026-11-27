/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canvas settings card's model (viewer › Looks › Canvas settings), with no DOM: the look's sections as the one form
// each (the engine's params, `canvasLookParams`), in the design's order (Background, Lighting and effects, Marking,
// Camera, Clipping), then This device (the device's settings, folded). A look edit is `canvas.set` (a commit; a drag one
// gesture, one step), a device edit `settings.set { area: 'device' }` (a preference, no step). The forms follow the
// canvas when it changes elsewhere (an undo, a session), never mid-edit (EC-42).

import type { ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import { DeviceParams } from '@molstar/struct-plugin/features/canvas/device';
import type { CanvasLook } from '@molstar/struct-plugin/features/canvas/look';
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

interface PersonRun {
  run(id: string, args: object, options: { origin: 'person'; gesture?: string }): Promise<StructResult>;
}

let gestures = 0;

export class CanvasCardModel {
  readonly sections: readonly CanvasCardSection[];
  readonly #look: ReadonlyState<CanvasLook>;
  readonly #forms = new Map<CanvasLookSection, ParamsFormModel>();
  readonly #device = new Map<DeviceGroup, ParamsFormModel>();
  readonly #subs: { unsubscribe(): void }[] = [];
  /** A press in progress (a slider's drag): its runs are one gesture, one step; a change from elsewhere waits. */
  #gesture: string | undefined;
  #editing = false;
  #pending = false;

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
        const form = new ParamsFormModel(params[id], canvasLookValues(look, id) as never, {
          onChange: (values) => void this.#run('canvas.set', { view, look: canvasLookPatch(id, values as never) }),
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
        onChange: (next, changed) =>
          void this.#run('settings.set', {
            area: 'device',
            values: { [changed]: (next as Record<string, unknown>)[changed] },
          }),
      });
      this.#device.set(id, form);
      return { id, title, form };
    });
    sections.push({ id: 'device', title: 'This device', open: false, device: true, forms });
    this.sections = sections;
    this.#subs.push(
      this.#look.subscribe(() => this.#follow()),
      device.subscribe(() => {
        if (this.#editing) return;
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

  /** A press began (a slider's drag): its runs are one gesture until `endGesture`. */
  beginGesture() {
    this.#gesture = `canvas-card-${++gestures}`;
  }

  endGesture() {
    this.#gesture = undefined;
    if (this.#pending) this.#follow();
  }

  /** The focus is in a form: a change from elsewhere waits until it leaves (EC-42). */
  setEditing(editing: boolean) {
    this.#editing = editing;
    if (!editing && this.#pending) this.#follow();
  }

  #run(id: string, args: object) {
    return (this.plugin.commands as unknown as PersonRun).run(id, args, {
      origin: 'person',
      ...(this.#gesture ? { gesture: this.#gesture } : {}),
    });
  }

  /** The look loaded into the forms, unless an edit is in flight. */
  #follow() {
    if (this.#gesture || this.#editing) {
      this.#pending = true;
      return;
    }
    this.#pending = false;
    const look = this.#look.value;
    for (const [id, form] of this.#forms) form.load(canvasLookValues(look, id) as never);
  }

  dispose() {
    for (const s of this.#subs) s.unsubscribe();
  }
}
