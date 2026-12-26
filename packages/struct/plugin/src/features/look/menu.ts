/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The look's menu (plugin › Presets › Menu), the default spec's: the Preset and Styles groups Scene's toolbar opens the
// command menu at. Preset: a row per representation preset (`structure.apply-preset.<id>`, generated from the registry
// and the saved ones), each with its glyph (the icon registry's, `StructPreset.icon`) and description, greyed with its reason where it does not apply;
// with `config.presets.preview` (off by default) a pure one previews on its row's rest (a transient overlay,
// `PresetPreviewModel`) and counts what it makes, else a row runs on pick; the mode
// (keep mine, replace all, add) is the group's shared argument. Styles: color by, color, palette, layers, the quick
// styles (`structure.apply-style.<id>`) and wiggle. A preset's row takes a target (what the menu was opened for: the
// family's, the viewer's) and runs at once; without one it acts on the current structures.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { CommandGroup } from '@molstar/ui/commands/types';
import type { Cmd } from '../../commands/table.js';
import { nodeOf, optional, Unchanged } from '../../models/scene-edit.js';
import type { GeneratedCommands, GeneratedPrefix } from '../../commands/menu-generated.js';
import type { StructCommand } from '../../commands/types.js';
import type { Ref } from '../../models/scene-types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import type { TargetInput } from '../component/target.js';
import { type PresetApplyMode, structuresFor } from './apply.js';
import type { PresetInfo } from './presets-model.js';
import { legendCut } from './drawn.js';
import { ownLegends, type ThemeLegend, themeLegends } from './legends.js';
import { type PresetPreview, PresetPreviewModel, shownComponents } from './preview.js';
import { LayerValueEntries } from './layers.js';
import { failed, LastStyle, QuickStyles, styleCommands } from './styles.js';
import { uncertaintyEntries } from './wiggle.js';

export type { ThemeLegend } from './legends.js';
export type { PresetPreview } from './preview.js';
export { QuickStyles, type QuickStyleId, type WiggleMode } from './styles.js';

/** `plugin.models.lookMenu`: the preset previewed now, the legends of the themes in use. */
export interface StructLookMenuModel {
  /** The preset whose row rests now, previewed (a transient overlay, never a commit). */
  readonly preview: ReadonlyState<PresetPreview | undefined>;
  /** The legends of the themes the visible representations are colored by (plugin › Themes › Legends). */
  readonly legends: ReadonlyState<readonly ThemeLegend[]>;
  /** The representations whose legend is hidden (`representation.set-legend`): the view's, never saved. */
  readonly hiddenLegends: ReadonlyState<ReadonlySet<Ref>>;
  /** The representations whose legend was asked for by itself: on the canvas also while the others are off. Never saved. */
  readonly shownLegends: ReadonlyState<ReadonlySet<Ref>>;
  /** The legends of `shownLegends` alone, over what those draw. */
  readonly ownLegends: ReadonlyState<readonly ThemeLegend[]>;
  /** Forgets which legends were shown or hidden one by one: a view's Show legends shows all, its Hide legends none. */
  readonly resetLegends: () => void;
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** The look's menu: the preset previewed and the legends (plugin › Presets › Menu). */
    readonly lookMenu: StructLookMenuModel;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** A representation's legend on the canvas: shown, hidden, or toggled (no `show`); the view's, no undo step. */
    'representation.set-legend': Cmd<{ ref: Ref; show?: boolean }, { show: boolean }>;
  }
}

/** The mode, asked once for the Preset group (`@molstar/ui` commands §2.3): its rows and `structure.apply-preset`. */
export const PresetModes: readonly (readonly [PresetApplyMode, string])[] = [
  ['keep-mine', 'Keep mine'],
  ['replace', 'Replace all'],
  ['add', 'Add'],
];

/** The families Scene's Preset and Styles open the command menu at (viewer › Scene › Toolbar). */
export const LookGroups: readonly CommandGroup[] = [
  {
    id: 'preset',
    title: 'Preset',
    icon: 'sparkles',
    shared: { name: 'mode', title: 'Mode', options: PresetModes, default: 'keep-mine' },
  },
  { id: 'styles', title: 'Styles', icon: 'paintbrush' },
];

export const LookGenerated: readonly GeneratedPrefix[] = [
  { prefix: 'structure.apply-preset', key: /^[A-Za-z0-9:_-]+$/ },
  { prefix: 'structure.apply-style', key: /^[a-z-]+$/ },
];

/**
 * The thumbnails' painter (its reference structure, the presets' looks): a chunk of its own, loaded at the feature's
 * init, off the start; a row's picture is read when it is drawn, its icon until the painter is in (no row made again).
 */
type Painter = typeof import('./thumbnails.js');
let painter: Painter | undefined;
let painting: Promise<Painter> | undefined;
/** @internal The painter, loaded once (the feature's init asks; a test awaits it). */
export function loadThumbnails(): Promise<Painter> {
  return (painting ??= import('./thumbnails.js').then((m) => (painter = m)));
}

/** A row's picture read when drawn: painted once the painter is in, then kept; none (its icon) before. */
function lazyPicture(paint: (p: Painter) => string | undefined): () => string | undefined {
  let made: { picture: string | undefined } | undefined;
  return () => {
    if (made) return made.picture;
    if (!painter) return undefined;
    made = { picture: paint(painter) };
    return made.picture;
  };
}

/** `command` with its `thumbnail` read when drawn (`toDefinition` keeps the getter). */
function withPicture(command: StructCommand, picture: () => string | undefined): StructCommand {
  return Object.defineProperty(command, 'thumbnail', { get: picture, enumerable: true, configurable: true });
}

/** A preset row's glyph: its own (a name of the icon registry), else a saved look's or a preset's. */
function presetIcon(info: PresetInfo): StructCommand['icon'] {
  const name: string = info.icon ?? (info.saved ? 'palette' : 'sparkles');
  return name as StructCommand['icon'];
}

/** The rows' source: made again when the catalog or the saved presets change. */
function lookRows(ctx: StructFeatureContext, preview: PresetPreviewModel) {
  const presets = ctx.models.presets;
  let made: readonly PresetInfo[] | undefined;
  const structures = (target?: TargetInput) => structuresFor(ctx, target);
  const row = (info: PresetInfo): StructCommand => {
    const pure = !info.wrapped;
    const args = (a: { mode?: string; target?: TargetInput }) => ({
      preset: info.id,
      ...(a.target !== undefined ? { target: a.target } : {}),
      ...(a.mode ? { mode: a.mode as PresetApplyMode } : {}),
    });
    // a monochrome glyph of the icon registry, as every command's: a colored thumbnail told nothing at a row's size
    return {
      id: `structure.apply-preset.${info.id}`,
      title: info.title,
      category: info.saved ? 'Saved' : (info.group ?? 'Presets'),
      group: 'preset',
      // the presets first, the group's other rows (by target, from a file) below (plugin › Presets › Menu)
      order: -1,
      icon: presetIcon(info),
      description: `${info.description ?? info.title}${info.adds ? ' Adds beside what is there.' : ''}${pure || !ctx.config.presets.preview ? '' : ' Applies on click, no preview.'}`,
      effect: 'view',
      queues: true,
      needs: ['loaded-structure'],
      // picked, it runs at once: the target is the menu's, the mode the group's (commands §2.1)
      ask: false,
      params: () => ({
        target: optional(PD.Value<TargetInput>('')),
        mode: optional(PD.Select<string>('keep-mine', PresetModes)),
      }),
      // greyed with its reason where it does not apply (EC-253)
      when: (_c, given) => {
        let refs: readonly Ref[];
        try {
          refs = structures(given?.target as TargetInput | undefined);
        } catch (e) {
          return e instanceof Error ? e.message : String(e);
        }
        // a target that names no structure there is (one removed meanwhile)
        if (!refs.length) return { message: 'No structure to apply it to', code: 'struct.target.no-structure' };
        for (const s of refs) {
          const applies = presets.offeredNow(s, info.id);
          if (applies !== true) return applies;
        }
        return true;
      },
      ...(pure && ctx.config.presets.preview
        ? {
            preview: (a: object) => ({ show: () => preview.show(args(a)) }),
            // what it makes, under `config.preview.maxAtoms` only (no dry run of a huge structure per hover); a
            // preview over its budget before says so
            count: (a: { target?: TargetInput }) => {
              let n = 0;
              let any = false;
              let coarse = false;
              let large: number | undefined;
              for (const s of structures(a.target)) {
                const data = ctx.models.scene.structureData(s);
                if (!data) continue;
                if (data.elementCount > ctx.config.preview.maxAtoms) {
                  large ??= data.elementCount;
                  continue;
                }
                const slow = preview.slow(info.id, s);
                if (slow) return slow;
                coarse ||= preview.coarse(info.id, s);
                const { result } = presets.resolve(s, info.id);
                if (result) n += shownComponents(ctx, data, result.nodes).length;
                any = true;
              }
              // past the size bound: said, never built per hover
              if (!any && large !== undefined)
                return `No preview: ${large.toLocaleString('en-US')} atoms, over the ${ctx.config.preview.maxAtoms.toLocaleString('en-US')} bound`;
              return any ? `${n} component${n === 1 ? '' : 's'}${coarse ? ' · coarse preview' : ''}` : undefined;
            },
          }
        : {}),
      async run(a, _c, signal) {
        preview.hide();
        const r = await ctx.commands.run('structure.apply-preset', args(a), { signal });
        failed(r);
        // v5's quick styles: the style applied before is applied again (a preset brings its own light)
        const style = LastStyle.get(ctx.config);
        if (style) failed(await ctx.commands.run('structure.apply-style', { style }, { signal }));
        return { message: r.message ?? `Applied ${info.title}`, changed: true };
      },
    };
  };
  const styleRow = (s: (typeof QuickStyles)[number]): StructCommand =>
    withPicture(
      {
        id: `structure.apply-style.${s.id}`,
        title: `Style: ${s.title}`,
        category: 'Quick styles',
        group: 'styles',
        // the quick styles first, color by, palette and layers below (plugin › Presets › Menu)
        order: -1,
        icon: 'paintbrush',
        description: s.description,
        effect: 'view',
        queues: true,
        async run(_a, _c, signal) {
          const r = await ctx.commands.run('structure.apply-style', { style: s.id }, { signal });
          failed(r);
          return { message: r.message ?? `Style: ${s.title}`, changed: true };
        },
      },
      lazyPicture((p) => p.thumbnailOf(s.painted)),
    );
  const source: GeneratedCommands = {
    make() {
      const list = [...presets.catalog.value.filter((p) => p.kind === 'representation'), ...presets.saved.value];
      if (made && made.length === list.length && made.every((p, i) => p === list[i])) return undefined;
      made = list;
      return [...list.map(row), ...QuickStyles.map(styleRow)];
    },
  };
  return source;
}

export const LookMenu: StructFeature = {
  id: 'look-menu',
  title: 'Looks menu',
  depends: ['look', 'canvas'],
  groups: LookGroups,
  generated: LookGenerated,
  models(ctx) {
    const preview = new PresetPreviewModel(ctx, ctx.models.presets);
    const hidden = new State<ReadonlySet<Ref>>(new Set());
    const own = new State<ReadonlySet<Ref>>(new Set());
    Previews.set(ctx.config, { preview, hidden, own });
    const lookMenu: StructLookMenuModel = {
      preview: preview.shown,
      legends: themeLegends(ctx, hidden),
      hiddenLegends: hidden.asReadonly,
      shownLegends: own.asReadonly,
      ownLegends: ownLegends(ctx, own),
      resetLegends() {
        hidden.set(new Set());
        own.set(new Set());
      },
    };
    return { lookMenu };
  },
  commands: (ctx) => [...styleCommands(ctx), legendCommand(ctx)],
  init(ctx) {
    const parts = Previews.get(ctx.config)!;
    // legends over what is drawn, in the theme's words (plugin › Themes › Legends): the default spec's, not the minimal's
    ctx.models.themes.setLegendCut(legendCut);
    // the uncertainty wiggle's levels (v5's), compiled by the layers: a pure function, the same for every plugin
    LayerValueEntries.wiggle = uncertaintyEntries;
    void loadThumbnails();
    const lazy = ctx.generated.register(lookRows(ctx, parts.preview));
    const offs = [
      ctx.models.presets.saved.listen(() => lazy.stale()),
      // the mode changed while a row rests: its preview drawn again in it
      ctx.commands.shared.listen(() => {
        const mode = ctx.commands.sharedValue('preset');
        if (mode) parts.preview.remode(mode as PresetApplyMode);
      }),
    ];
    return () => {
      ctx.models.themes.setLegendCut(undefined);
      for (const off of offs) off();
      lazy.dispose();
      parts.preview.dispose();
      Previews.delete(ctx.config);
    };
  },
};

/** Each plugin's menu parts, by its composed config. */
const Previews = new WeakMap<
  object,
  { preview: PresetPreviewModel; hidden: State<ReadonlySet<Ref>>; own: State<ReadonlySet<Ref>> }
>();

/**
 * `representation.set-legend` (plugin › Themes › Legends): a representation's legend shown or hidden on the canvas, the
 * view's (effect `view`: no undo step, never saved; Scene's row menu "Show legend").
 */
function legendCommand(ctx: StructFeatureContext): StructCommand<{ ref: Ref; show?: boolean }, { show: boolean }> {
  return {
    id: 'representation.set-legend',
    title: 'Show legend',
    category: 'Representation',
    effect: 'view',
    safe: true,
    params: () => ({ ref: PD.Text(''), show: optional(PD.Boolean(true)) }),
    async run(args) {
      nodeOf(ctx.models.scene, args.ref, ['representation'], 'representation');
      // never pruned (plugin › Themes › Legends): an undone Remove comes back with its legend hidden
      const { hidden, own } = Previews.get(ctx.config)!;
      const show = args.show ?? hidden.value.has(args.ref);
      if (show !== hidden.value.has(args.ref) && show === own.value.has(args.ref))
        return { ...Unchanged(`The legend is ${show ? 'shown' : 'hidden'} already`), data: { show } };
      const put = (of: State<ReadonlySet<Ref>>, there: boolean) => {
        const next = new Set(of.value);
        if (there) next.add(args.ref);
        else next.delete(args.ref);
        of.set(next);
      };
      put(hidden, !show);
      put(own, show);
      return { changed: true, data: { show }, message: show ? 'Legend shown' : 'Legend hidden' };
    },
  };
}

/** @internal A plugin's preset preview (its overlay's ports a test replaces), by its composed config. */
export function presetPreviewOf(config: object): PresetPreviewModel | undefined {
  return Previews.get(config)?.preview;
}
