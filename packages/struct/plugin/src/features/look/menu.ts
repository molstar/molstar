/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The look's menu (plugin › Presets › Menu), the default spec's: the Preset and Styles groups Scene's toolbar opens the
// command menu at. Preset: a row per representation preset (`structure.apply-preset.<id>`, generated from the registry
// and the saved ones), each with its painted thumbnail and description, greyed with its reason where it does not apply;
// a pure one previews on its row's rest (a transient overlay, `PresetPreviewModel`) and counts what it makes; the mode
// (keep mine, replace all, add) is the group's shared argument. Styles: color by, color, palette, layers, the quick
// styles (`structure.apply-style.<id>`) and wiggle. The rows act on the menu's scope (the family's target the viewer
// sets when it opens the menu), else the current structures.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { Node } from '@molstar/core/repr/tree';
import type { CommandGroup } from '@molstar/ui/commands/types';
import type { GeneratedCommands, GeneratedPrefix } from '../../commands/menu-generated.js';
import type { StructCommand } from '../../commands/types.js';
import type { Ref } from '../../models/scene-types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import type { TargetInput } from '../component/target.js';
import { type PresetApplyMode, structuresFor } from './apply.js';
import type { PresetInfo } from './presets-model.js';
import { type ThemeLegend, themeLegends } from './legends.js';
import { type PresetPreview, PresetPreviewModel, shownComponents } from './preview.js';
import { failed, QuickStyles, styleCommands } from './styles.js';
import { type PaintedLook, type PaintedPart, PresetLooks, thumbnailOf } from './thumbnails.js';

export type { ThemeLegend } from './legends.js';
export type { PresetPreview } from './preview.js';
export { QuickStyles, type QuickStyleId, type WiggleMode } from './styles.js';

/** `plugin.models.lookMenu`: the scope the rows act on and the preset previewed now. */
export interface StructLookMenuModel {
  /** The family's target (the picked structure); none: the current structures. */
  readonly scope: ReadonlyState<TargetInput | undefined>;
  setScope(target: TargetInput | undefined): void;
  /** The preset whose row rests now, previewed (a transient overlay, never a commit). */
  readonly preview: ReadonlyState<PresetPreview | undefined>;
  /** The legends of the themes the visible representations are colored by (plugin › Themes › Legends). */
  readonly legends: ReadonlyState<readonly ThemeLegend[]>;
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** The look's menu: its scope and the preset previewed (plugin › Presets › Menu). */
    readonly lookMenu: StructLookMenuModel;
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

/** A preset's picture: its own thumbnail, the built-in's, a saved one's from what it keeps. */
function pictureOf(info: PresetInfo, saved: (id: string) => PaintedLook | undefined): string | undefined {
  if (info.thumbnail) return info.thumbnail;
  const look = PresetLooks[info.id] ?? saved(info.id);
  return look ? thumbnailOf(look) : undefined;
}

/** The rows' source: made again when the catalog or the saved presets change. */
function lookRows(
  ctx: StructFeatureContext,
  menu: { scope: State<TargetInput | undefined> },
  preview: PresetPreviewModel,
) {
  const presets = ctx.models.presets;
  let made: readonly PresetInfo[] | undefined;
  const structures = () => structuresFor(ctx, menu.scope.value);
  // a preset without a picture of its own (a saved look, a host's) paints its result on the first structure in scope
  const resultLook = (id: string): PaintedLook | undefined => {
    let nodes: readonly Node[] | undefined;
    try {
      const [s] = structures();
      nodes = s === undefined ? undefined : presets.resolve(s, id).result?.nodes;
    } catch {
      nodes = undefined;
    }
    if (!nodes) return undefined;
    const parts: PaintedPart[] = [];
    for (const c of nodes) {
      if (c.kind !== 'component') continue;
      const query = String(c.params?.query ?? '');
      const part = /ligand|ion|branched|water/.test(query) ? 'ligand' : query === 'all' ? 'all' : 'polymer';
      for (const r of c.children ?? []) {
        const { type, color } = (r.params ?? {}) as { type?: string; color?: string };
        parts.push({ part, type: type ?? 'cartoon', ...(color ? { color } : {}) });
      }
    }
    return { parts };
  };
  const row = (info: PresetInfo): StructCommand => {
    const pure = !info.wrapped;
    const args = (a: { mode?: string }) => ({
      preset: info.id,
      ...(menu.scope.value !== undefined ? { target: menu.scope.value } : {}),
      ...(a.mode ? { mode: a.mode as PresetApplyMode } : {}),
    });
    const thumbnail = pictureOf(info, resultLook);
    return {
      id: `structure.apply-preset.${info.id}`,
      title: info.title,
      category: info.saved ? 'Saved' : (info.group ?? 'Presets'),
      group: 'preset',
      icon: info.saved ? 'palette' : 'sparkles',
      ...(thumbnail ? { thumbnail } : {}),
      description: `${info.description ?? info.title}${info.adds ? ' Adds beside what is there.' : ''}${pure ? '' : ' Applies on click, no preview.'}`,
      effect: 'view',
      queues: true,
      needs: ['loaded-structure'],
      // greyed with its reason where it does not apply (EC-253)
      when: () => {
        let refs: readonly Ref[];
        try {
          refs = structures();
        } catch (e) {
          return e instanceof Error ? e.message : String(e);
        }
        for (const s of refs) {
          const applies = presets.appliesNow(s, info.id);
          if (applies !== true) return applies;
        }
        return true;
      },
      ...(pure && ctx.config.presets.preview
        ? {
            preview: (a: { mode?: unknown }) => ({ show: () => preview.show(args(a as { mode?: string })) }),
            count: (a: { mode?: unknown }) => {
              let n = 0;
              for (const s of structures()) {
                const { result } = presets.resolve(s, info.id);
                const data = ctx.models.scene.structureData(s);
                if (result && data) n += shownComponents(ctx, data, result.nodes).length;
              }
              return `${n} component${n === 1 ? '' : 's'}`;
            },
          }
        : {}),
      async run(a, _c, signal) {
        preview.hide();
        const r = await ctx.commands.run('structure.apply-preset', args(a as { mode?: string }), { signal });
        failed(r);
        return { message: r.message ?? `Applied ${info.title}`, changed: true };
      },
    };
  };
  const styleRow = (s: (typeof QuickStyles)[number]): StructCommand => ({
    id: `structure.apply-style.${s.id}`,
    title: `Style: ${s.title}`,
    category: 'Quick styles',
    group: 'styles',
    icon: 'paintbrush',
    thumbnail: thumbnailOf(s.painted),
    description: s.description,
    effect: 'view',
    queues: true,
    async run(_a, _c, signal) {
      const r = await ctx.commands.run('structure.apply-style', { style: s.id }, { signal });
      failed(r);
      return { message: r.message ?? `Style: ${s.title}`, changed: true };
    },
  });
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
    const scope = new State<TargetInput | undefined>(undefined);
    const preview = new PresetPreviewModel(ctx, ctx.models.presets);
    Previews.set(ctx.config, { scope, preview });
    const lookMenu: StructLookMenuModel = {
      scope: scope.asReadonly,
      setScope: (t) => scope.set(t),
      preview: preview.shown,
      legends: themeLegends(ctx),
    };
    return { lookMenu };
  },
  commands: (ctx) => styleCommands(ctx),
  init(ctx) {
    const parts = Previews.get(ctx.config)!;
    const lazy = ctx.generated.register(lookRows(ctx, parts, parts.preview));
    const offs = [ctx.models.presets.saved.listen(() => lazy.stale())];
    return () => {
      for (const off of offs) off();
      lazy.dispose();
      parts.preview.dispose();
      Previews.delete(ctx.config);
    };
  },
};

/** Each plugin's menu parts, by its composed config. */
const Previews = new WeakMap<object, { scope: State<TargetInput | undefined>; preview: PresetPreviewModel }>();
