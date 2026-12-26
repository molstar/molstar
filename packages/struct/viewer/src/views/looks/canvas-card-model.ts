/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The canvas settings card's model (viewer › Looks › Canvas settings), with no DOM: the look's sections as the one form
// each (the engine's params, `canvasLookParams`), in the design's order (Background, Lighting and effects, Marking,
// Camera, Clipping), then This device (the device's settings, folded). Every edit is a transaction (ui commands §4.8): a
// look row's on its section of `models.canvas` (`look:<view>/<section>`, `canvas.set`, a drag live, one step), a device
// row's on its setting (`settings.set { area: 'device' }`, a preference, no step). The forms load in place when the look
// changes (committed ⊕ pending: an undo, a session, another view); a row held by its press keeps what is being edited.
// The background's style carries the offered background styles as its presets (plugin › Canvas › Background styles: an
// extension's registry entries), v5's Presets menu over the style: a flat group around the style, unwrapped for the look.
// The rows are what the canvas draws (`canvas-drawn.ts`): what it does not compose hidden, what the device cannot draw
// disabled with why; made again as that changes. The effects' order is one row (Effect order) over its own model
// (`EffectOrderModel`: the list it opens, a move a step), its form only the row searched and drawn.

import type { BackgroundStyle } from '@molstar/struct-plugin/extension';
import { type ReadonlyState, State } from '@molstar/core/reactive';
import { Color } from '@molstar/core/util/color';
import type { Transaction } from '@molstar/ui/commands/transactions';
import { parsePath, valueAt, withValueAt } from '@molstar/ui/forms/params-paths';
import { deviceEdit, deviceValues, through, topName } from '../edit-through.js';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { CanvasDrawn } from '@molstar/struct-plugin/features/canvas/model';
import { DeviceParams } from '@molstar/struct-plugin/features/canvas/device';
import {
  type CanvasLook,
  type LookEffectSection,
  LookEffectIds,
  patchLook,
} from '@molstar/struct-plugin/features/canvas/look';
import {
  type CanvasLookSection,
  canvasLookParams,
  canvasLookPatch,
  canvasLookValues,
  EffectNames,
} from '@molstar/struct-plugin/features/canvas/look-params';
import { deviceParamsOf, disableDevice, disableLookSection, drawnParamsKey, lookSectionShown } from './canvas-drawn.js';
import { EffectOrderModel } from './effect-order.js';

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
      'postprocessing',
      'dpoitIterations',
      'volumeResolutionScale',
      'rendering',
      'checkeredTransparentBackground',
      'pickPadding',
      'pickingAlphaThreshold',
      'userInteractionReleaseMs',
      'stats',
      'interaction',
      'viewport',
      'frameRateCap',
      'renderWhileHidden',
    ],
  ],
  ['backend', 'Graphics backend', ['backend', 'powerPreference', 'displayRange']],
  ['xr', 'XR', ['xr', 'xrView', 'pointer', 'stereo', 'stereoCamera']],
  [
    'controls',
    'Camera and controls',
    ['animate', 'cameraHelper', 'rotateSpeed', 'zoomSpeed', 'trackball', 'cameraReset', 'manualReset', 'reducedMotion'],
  ],
];
export type DeviceGroup = 'performance' | 'backend' | 'xr' | 'controls';

/** A part of a card section: one look section's form, or a group of the device's. */
export interface CanvasCardForm {
  readonly id: CanvasLookSection | DeviceGroup;
  readonly title: string;
  readonly form: ParamsFormModel;
  /** The effects' order (its one row's list), on the `effectOrder` part only. */
  readonly order?: EffectOrderModel;
}

/** The effects' order as one row: what the search reads and the row's label and help (its control is the view's). */
const EffectOrderRow: PD.Params = {
  effectOrder: PD.Text('', {
    label: 'Effect order',
    description:
      'The order the effects run in, first at the top, where their stages leave it open: drag an effect by its grip, or press its up and down arrows',
  }),
};

/** A section of the card: its forms, whether it starts open, whether it is the device's (no undo, not saved). */
export interface CanvasCardSection {
  readonly id: string;
  readonly title: string;
  readonly open: boolean;
  readonly device: boolean;
  readonly forms: readonly CanvasCardForm[];
}

/** An effect section's title: its effect's name (the order's rows are named the same). */
const effectTitle = (section: LookEffectSection) => EffectNames[LookEffectIds[section]];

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
      ['occlusion', effectTitle('occlusion')],
      ['shadow', effectTitle('shadow')],
      ['outline', effectTitle('outline')],
      ['fog', 'Fog'],
      ['illumination', 'Illumination'],
      ['depthOfField', effectTitle('depthOfField')],
      ['bloom', effectTitle('bloom')],
      ['glowLight', effectTitle('glowLight')],
      ['toneMapping', effectTitle('toneMapping')],
      ['effectOrder', 'Effect order'],
    ],
  },
  { id: 'marking', title: 'Marking', open: false, parts: [['marking', 'Marking']] },
  { id: 'camera', title: 'Camera', open: false, parts: [['camera', 'Camera']] },
  { id: 'clipping', title: 'Clipping', open: false, parts: [['clipping', 'Clipping']] },
];

/** The background's style with the offered styles as its presets: a flat group (`styles`) holding the style. */
function backgroundParams(params: PD.Params, styles: readonly BackgroundStyle[]): PD.Params {
  if (!styles.length) return params;
  const { style, ...rest } = params;
  return {
    ...rest,
    styles: PD.Group(
      { style },
      { isFlat: true, label: 'Style', presets: styles.map((s) => [{ style: s.style }, s.label] as const) as never },
    ),
  };
}

/**
 * A section's form values, the background's style inside its presets' group when styles are offered (the effects'
 * order: its one row, no value).
 */
function formValues(look: CanvasLook, id: CanvasLookSection, wrapped: boolean): Record<string, unknown> {
  if (id === 'effectOrder') return { effectOrder: '' };
  const v = canvasLookValues(look, id);
  if (!wrapped || id !== 'background') return v;
  const { style, ...rest } = v;
  return { ...rest, styles: { style } };
}

/** The background's item a form's row edits (its style in its presets' group too); none for the form as a whole. */
function backgroundItem(row: string): 'color' | 'transparent' | 'style' | undefined {
  if (row === 'styles') return 'style';
  return row === 'color' || row === 'transparent' || row === 'style' ? row : undefined;
}

/** A form's values as the look's section reads them (the background's style out of its presets' group). */
function lookValues(values: Record<string, unknown>, id: CanvasLookSection, wrapped: boolean): Record<string, unknown> {
  if (!wrapped || id !== 'background') return values;
  const { styles, ...rest } = values as { styles?: { style?: unknown } };
  return { ...rest, style: styles?.style };
}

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
  readonly #look: ReadonlyState<CanvasLook>;
  /** The background drawn over the look's (the UI theme's), none when the look's shows. */
  readonly #shown: ReadonlyState<number | undefined>;
  readonly #forms = new Map<CanvasLookSection, ParamsFormModel>();
  readonly #device = new Map<DeviceGroup, ParamsFormModel>();
  readonly #subs: { unsubscribe(): void }[] = [];
  /** The background's style is inside its presets' group (styles are offered: the current background form's). */
  #wrapped = false;
  readonly #sections: State<readonly CanvasCardSection[]>;
  readonly #view: string;
  readonly #drawn: ReadonlyState<CanvasDrawn | undefined>;
  readonly #order: EffectOrderModel;
  #drawnKey: string;

  constructor(
    private readonly plugin: StructPlugin,
    view = 'main',
  ) {
    this.#view = view;
    this.#order = new EffectOrderModel(plugin, view);
    this.#look = plugin.models.canvas.look(view);
    this.#shown = plugin.models.canvas.shownBackground(view);
    this.#drawn = plugin.models.canvas.drawn;
    this.#drawnKey = drawnParamsKey(this.#drawn.value);
    const styles = plugin.models.canvas.backgroundStyles;
    this.#wrapped = (styles?.value.length ?? 0) > 0;
    const device = plugin.models.settings.device;
    this.#sections = new State<readonly CanvasCardSection[]>(this.#all(styles?.value ?? []));
    // what the canvas draws followed: the forms made again where their rows change (a canvas attached, another), the
    // device's reasons set again otherwise (another backend)
    this.#subs.push(
      this.#drawn.subscribe((drawn) => {
        const key = drawnParamsKey(drawn);
        if (key !== this.#drawnKey) {
          this.#drawnKey = key;
          this.#forms.clear();
          this.#sections.set(this.#all(styles?.value ?? []));
          return;
        }
        for (const s of this.#sections.value)
          for (const f of s.forms)
            if (s.device) disableDevice(f.form, drawn, this.#illuminationOn());
            else disableLookSection(f.form, drawn, f.id as CanvasLookSection);
      }),
    );
    // the offered background styles followed: the background's section made again with its presets (a style offered
    // or taken while the card is open), the other sections kept
    if (styles)
      this.#subs.push(
        styles.subscribe((list) => {
          this.#wrapped = list.length > 0;
          const layout = CanvasCardLayout.find((l) => l.id === 'background')!;
          this.#sections.set(
            this.#sections.value.map((s) => (s.id === 'background' ? this.#section(layout, list) : s)),
          );
        }),
      );
    this.#subs.push(
      this.#look.subscribe(() => this.#follow()),
      this.#shown.subscribe(() => this.#follow()),
      device.subscribe(() => {
        const values = deviceValues(device.value);
        for (const [id, , keys] of DeviceGroups)
          this.#device.get(id)!.load(Object.fromEntries(keys.map((k) => [k, values[k]])) as never);
      }),
    );
  }

  /** Every section: the look's in the layout's order, then the device's groups, as the canvas draws them now. */
  #all(styles: readonly BackgroundStyle[]): CanvasCardSection[] {
    const sections: CanvasCardSection[] = CanvasCardLayout.map((s) => this.#section(s, styles));
    const device = this.plugin.models.settings.device;
    const all = DeviceParams as unknown as PD.Params;
    const drawn = this.#drawn.value;
    const forms: CanvasCardForm[] = DeviceGroups.map(([id, title, keys]) => {
      const params = deviceParamsOf(Object.fromEntries(keys.map((k) => [k, all[k]])) as PD.Params, drawn);
      const values = deviceValues(device.value);
      const form = new ParamsFormModel(params, Object.fromEntries(keys.map((k) => [k, values[k]])) as never, {
        transactions: { begin: (path) => this.#deviceEdit(path) },
      });
      disableDevice(form, drawn, this.#illuminationOn());
      this.#device.set(id, form);
      return { id, title, form };
    });
    sections.push({ id: 'device', title: 'This device', open: false, device: true, forms });
    return sections;
  }

  /** The card's sections in the design's order, the device's last (the background's made again as styles change). */
  get sections(): readonly CanvasCardSection[] {
    return this.#sections.value;
  }

  /** `sections`, followed: what a view draws. */
  get sectionList(): ReadonlyState<readonly CanvasCardSection[]> {
    return this.#sections.asReadonly;
  }

  /** A look section of the layout, its forms over the look (the background's with the offered styles as presets). */
  #section(s: (typeof CanvasCardLayout)[number], styles: readonly BackgroundStyle[]): CanvasCardSection {
    const drawn = this.#drawn.value;
    const lookParams = canvasLookParams();
    const params = { ...lookParams, background: backgroundParams(lookParams.background, styles) };
    const look = this.#lookShown();
    const wrapped = this.#wrapped;
    const view = this.#view;
    return {
      id: s.id,
      title: s.title,
      open: s.open,
      device: false,
      forms: s.parts
        .filter(([id]) => lookSectionShown(drawn, id))
        .map(([id, title]): CanvasCardForm => {
          if (id === 'effectOrder')
            return {
              id,
              title,
              form: new ParamsFormModel(EffectOrderRow, formValues(look, id, wrapped)),
              order: this.#order,
            };
          const form: ParamsFormModel = new ParamsFormModel(params[id], formValues(look, id, wrapped) as never, {
            transactions: { begin: (path) => this.#lookEdit(view, id, form, path) },
          });
          disableLookSection(form, drawn, id);
          this.#forms.set(id, form);
          return { id, title, form };
        }),
    };
  }

  /** The effects' order: the list its row opens. */
  get order(): EffectOrderModel {
    return this.#order;
  }

  /** A look section's form (a test's handle). */
  form(section: CanvasLookSection | DeviceGroup): ParamsFormModel {
    return (this.#forms.get(section as CanvasLookSection) ?? this.#device.get(section as DeviceGroup))!;
  }

  /** The look as the canvas shows it: the background drawn over the look's in place of its color. */
  #lookShown(): CanvasLook {
    const look = this.#look.value;
    const color = this.#shown.value;
    if (color === undefined || color === look.background.color) return look;
    return { ...look, background: { ...look.background, color: Color(color) } };
  }

  /**
   * A look row's edit: a transaction on its section of the look (`models.canvas.edit(view, section)`), the section as
   * the row's value makes it (`canvasLookPatch` laid over the look shown), so every reader of the look has it at once.
   * A background row's is on its item alone: the color shown may be the theme's, and Transparent never sets it.
   */
  #lookEdit(view: string, section: CanvasLookSection, form: ParamsFormModel, path: string): Transaction<unknown> {
    const item = section === 'background' ? backgroundItem(topName(path)) : undefined;
    const tx = this.plugin.models.canvas.edit(view, item ? `${section}.${item}` : section);
    const steps = parsePath(path);
    return through<unknown, unknown>(
      tx,
      (v) => {
        const look = this.#look.value;
        const values = lookValues(withValueAt(form.values.value, steps, v) as never, section, this.#wrapped);
        const next = patchLook(look, canvasLookPatch(section, values as never));
        return item ? next.background[item] : (next as unknown as Record<string, unknown>)[section];
      },
      (s) => {
        if (s === undefined) return undefined;
        const look = this.#look.value;
        const own = item ? { ...look.background, [item]: s } : s;
        return valueAt(formValues({ ...look, [section]: own } as CanvasLook, section, this.#wrapped), steps);
      },
    );
  }

  /** A device row's edit: a transaction on its setting (`settings.set { area: 'device' }`: a preference, no step). */
  #deviceEdit(path: string): Transaction<unknown> {
    return deviceEdit(this.plugin, topName(path));
  }

  /** The look loaded into the forms, in place (committed ⊕ pending; a held row keeps what is being edited). */
  #follow() {
    const look = this.#lookShown();
    for (const form of this.#device.values()) disableDevice(form, this.#drawn.value, this.#illuminationOn());
    for (const [id, form] of this.#forms) form.load(formValues(look, id, this.#wrapped) as never);
  }

  /** Whether the look draws Illumination (its budget and pace mean nothing otherwise). */
  #illuminationOn(): boolean {
    return this.#look.value.illumination?.on !== false;
  }

  dispose() {
    for (const s of this.#subs) s.unsubscribe();
    this.#order.dispose();
  }
}
