/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The themes' commands (plugin › Themes): color by a theme where it applies (EC-310: what it skipped said), the scene's
// palette (one commit re-coloring every categorical theme), and annotations: what a structure carries, applied as
// color (F-ANNOT-1).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { createStructureColorThemeParams } from '@molstar/plugin/state/helpers/structure-representation-params';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import type { PaletteValue } from '../../models/look-config.js';
import { Changed, commitChecked, optional, sameValue, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeatureContext } from '../../spec.js';
import type { TargetInput } from '../component/target.js';
import { representationsOf, representationsUnder } from './targets.js';
import { isCategorical, type PaletteLevel, paletteColors, type StructThemesModel, withPalette } from './themes.js';

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'representation.color-by': Cmd<{ target: TargetInput; theme: string; params?: object }>;
    'representation.set-palette': Cmd<{ palette: PaletteValue }>;
    'annotation.list': Cmd<{ structure: Ref }, readonly { id: string; title: string }[]>;
    'annotation.apply': Cmd<{ structure: Ref; id: string }>;
  }
}

type ReprParams = { type: { name: string }; colorTheme: { name: string; params: Record<string, unknown> } };

export function themeCommands(
  ctx: StructFeatureContext,
  themes: StructThemesModel,
  palette: PaletteLevel,
): StructCommand[] {
  const { engine } = ctx;
  const cells = () => engine.state.data.cells;

  /** A color theme's params over the first current structure (v5's form); none without one or for an unknown theme. */
  const themeParams = (theme: string) => {
    const registry = engine.representation.structure.themes.colorThemeRegistry;
    const ref = ctx.models.scene.current.value[0];
    const structure = ref ? ctx.models.scene.structureData(ref) : undefined;
    if (!structure || !registry.has(theme)) return undefined;
    return PD.Group(registry.get(theme).getParams({ structure }));
  };

  /** Colors the target's representations by `theme` where it applies; the count of structures it skipped. */
  const colorBy = async (target: TargetInput, theme: string, params?: object) => {
    const provider = await themes.ensure(theme);
    if (!provider) throw codedError('struct.theme.unknown', `No color theme '${theme}'`);
    const byStructure = representationsOf(ctx, target);
    const applies = themes.appliesNow([...byStructure.keys()], theme);
    if (applies === 'none') {
      throw codedError('struct.theme.not-applicable', `'${provider.label}' does not apply here`, undefined, undefined, {
        field: 'theme',
      });
    }
    const b = engine.build();
    let changed = 0;
    const updated: Ref[] = [];
    let skipped = 0;
    let found = 0;
    for (const [structure, reprs] of byStructure) {
      const data = ctx.models.scene.structureData(structure);
      if (!data || !provider.isApplicable({ structure: data })) {
        skipped++;
        continue;
      }
      for (const ref of reprs) {
        found++;
        const cell = cells().get(ref)!;
        const p = cell.transform.params as ReprParams;
        const source = (cell.obj?.data as { sourceData?: Structure } | undefined)?.sourceData ?? data;
        const colorTheme = createStructureColorThemeParams(
          engine,
          source,
          p.type.name,
          theme,
          params ?? {},
        ) as ReprParams['colorTheme'];
        const next = {
          ...p,
          colorTheme: {
            name: theme,
            params: withPalette(provider.getParams({ structure: source }), colorTheme.params, palette.palette.value),
          },
        };
        if (sameValue(p, next)) continue;
        b.to(ref).update(next as never);
        updated.push(ref);
        changed++;
      }
    }
    if (found === 0) throw codedError('struct.theme.no-representation', 'Nothing shown there to color');
    if (changed) await commitChecked(engine, b, { updated }, provider.label);
    const note = skipped ? ` (skipped ${skipped} structure${skipped === 1 ? '' : 's'} it does not apply to)` : '';
    if (!changed) return Unchanged(`Already colored by ${provider.label}${note}`);
    // the step says what was done to what (plugin › History, Step labels); its row's target is in the label
    // the step's words, loaded with the first step that needs them (off the app's start)
    const { nodeWords, StepWords, targetWords } = await import('../../commands/step-words.js');
    const label = StepWords.colorBy(targetWords(target, nodeWords(ctx.models.scene)), provider.label);
    return { ...Changed(`Colored by ${provider.label}${note}`), label, target: '' };
  };

  const colorByCommand: StructCommand<{ target: TargetInput; theme: string; params?: object }> = {
    id: 'representation.color-by',
    group: 'styles',
    needs: ['loaded-structure'],
    title: 'Color by',
    category: 'Representation',
    effect: 'commit',
    // the theme's own params as a group (v5's, every one; in the menu's Options fold), made again for another theme
    params: (_c, values) => ({
      target: PD.Value<TargetInput>(''),
      theme: PD.Text('chain-id'),
      params: optional(
        themeParams(typeof values?.theme === 'string' ? values.theme : 'chain-id') ?? PD.Value<object>({}),
      ),
    }),
    reshapes: ['theme'],
    run: (args) => colorBy(args.target, args.theme, args.params),
  };

  const setPalette: StructCommand<{ palette: PaletteValue }> = {
    id: 'representation.set-palette',
    group: 'styles',
    needs: ['loaded-structure'],
    title: 'Set palette',
    category: 'Representation',
    effect: 'commit',
    params: () => ({ palette: PD.Value<PaletteValue>('default') }),
    async run(args) {
      paletteColors(args.palette);
      if (sameValue(args.palette, palette.palette.value)) return Unchanged('The scene already has this palette');
      palette.set(args.palette);
      // every categorical theme on the scene, re-colored in one edit
      const b = engine.build();
      let n = 0;
      for (const root of ctx.models.scene.roots.value) {
        if (root.kind !== 'structure') continue;
        const data = ctx.models.scene.structureData(root.id);
        for (const ref of representationsUnder(ctx.models.scene, root.id)) {
          const p = cells().get(ref)!.transform.params as ReprParams;
          const provider = themes.provider(p.colorTheme.name);
          if (!provider) continue;
          const definition = provider.getParams({ structure: data });
          if (!isCategorical(definition)) continue;
          const params = withPalette(definition, p.colorTheme.params, args.palette);
          if (sameValue(params, p.colorTheme.params)) continue;
          b.to(ref).update({ ...p, colorTheme: { ...p.colorTheme, params } } as never);
          n++;
        }
      }
      if (n) await b.commit();
      return Changed(`Palette: ${Array.isArray(args.palette) ? `${args.palette.length} colors` : args.palette}`);
    },
  };

  const annotations = async (structure: Ref) => {
    const data = ctx.models.scene.structureData(structure);
    if (!data || ctx.models.scene.get(structure)?.kind !== 'structure') {
      throw codedError('struct.scene.not-found', `No structure '${structure}'`);
    }
    const out: { id: string; title: string }[] = [];
    for (const name of ctx.config.themes.annotations) {
      const provider = await themes.ensure(name);
      if (provider?.isApplicable({ structure: data })) out.push({ id: name, title: provider.label });
    }
    return out;
  };

  const annotationList: StructCommand<{ structure: Ref }, readonly { id: string; title: string }[]> = {
    id: 'annotation.list',
    title: 'Annotations',
    category: 'Annotation',
    effect: 'read',
    safe: true,
    params: () => ({ structure: PD.Text('') }),
    async run(args) {
      const data = await annotations(args.structure);
      return { data, message: `${data.length} annotation${data.length === 1 ? '' : 's'}` };
    },
  };

  const annotationApply: StructCommand<{ structure: Ref; id: string }> = {
    id: 'annotation.apply',
    title: 'Apply annotation',
    category: 'Annotation',
    effect: 'commit',
    params: () => ({ structure: PD.Text(''), id: PD.Text('') }),
    async run(args) {
      if (!(await annotations(args.structure)).some((a) => a.id === args.id)) {
        throw codedError(
          'struct.theme.not-applicable',
          `No annotation '${args.id}' on this structure`,
          undefined,
          undefined,
          {
            field: 'id',
          },
        );
      }
      return colorBy(`@${args.structure}`, args.id);
    },
  };

  return [colorByCommand, setPalette, annotationList, annotationApply];
}
