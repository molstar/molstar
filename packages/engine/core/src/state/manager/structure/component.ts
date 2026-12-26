/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Himanshu Raj <himanshuraj6771@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { VisualQualityOptions } from '@molstar/graphics/geo/geometry/base';
import { InteractionsParams } from '@molstar/model/props/computed/interactions/params';
import { Structure, StructureElement, StructureSelection } from '@molstar/model/model/structure';
import {
  structureAreEqual,
  structureAreIntersecting,
  structureIntersect,
  structureSubtract,
  structureUnion,
} from '@molstar/model/model/structure/query/utils/structure-set';
import { setSubtreeVisibility } from '@molstar/engine/behavior/static/state';
import type { PluginContext } from '@molstar/engine/context';
import type { StateBuilder, StateObjectRef, StateTransformer } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import type { SizeTheme } from '@molstar/graphics/theme/size';
import { UUID } from '@molstar/core/util';
import { ColorNames } from '@molstar/core/util/color/names';
import { objectForEach } from '@molstar/core/util/object';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructureRepresentationPresetProvider } from '../../builder/structure/representation-presets/types.js';
import { StatefulPluginComponent } from '../../component.js';
import type { StructureComponentParams } from '../../helpers/structure-component.js';
import { setStructureOverpaint } from '../../helpers/structure-overpaint.js';
import {
  createStructureColorThemeParams,
  createStructureSizeThemeParams,
  isSurfaceRepresentationType,
} from '../../helpers/structure-representation-params.js';
import { current } from '@molstar/engine/state/queries/structure/basic';
import { StructureSelectionQuery } from '@molstar/engine/state/queries/structure/query';
import { StructureRepresentation3D } from '@molstar/engine/state/transforms/structure/representation';
import type {
  StructureHierarchyRef,
  StructureComponentRef,
  StructureRef,
  StructureRepresentationRef,
} from './hierarchy-state.js';
import { Clipping } from '@molstar/graphics/theme/clipping';
import { setStructureClipping } from '../../helpers/structure-clipping.js';
import { setStructureTransparency } from '../../helpers/structure-transparency.js';
import type { StructureFocusRepresentationProps } from '@molstar/engine/behavior/dynamic/selection/structure-focus-representation';
import { StructureFocusRepresentationId } from '@molstar/engine/behavior/dynamic/selection/structure-focus-representation/id';
import { setStructureSubstance } from '../../helpers/structure-substance.js';
import { Material } from '@molstar/core/util/material';
import { Clip } from '@molstar/core/util/clip';
import { RepresentationClip } from '@molstar/engine/state/helpers/representation-clip';
import { setStructureEmissive } from '../../helpers/structure-emissive.js';
import { setStructureWiggle } from '../../helpers/structure-wiggle.js';
import { areInteriorPropsEquals, getInteriorParam } from '@molstar/graphics/geo/geometry/interior';
import { areAnimationPropsEqual, getAnimationParam } from '@molstar/graphics/geo/geometry/animation';

export { StructureComponentManager };

interface StructureComponentManagerState {
  options: StructureComponentManager.Options;
}

class StructureComponentManager extends StatefulPluginComponent<StructureComponentManagerState> {
  readonly events = {
    /** `snapshot`: put there by a snapshot (or an undo), not set by `setOptions`. */
    optionsUpdated: this.ev<'snapshot' | undefined>(),
  };

  get currentStructures() {
    return this.plugin.managers.structure.hierarchy.selection.structures;
  }

  get pivotStructure(): StructureRef | undefined {
    return this.currentStructures[0];
  }

  // To be used only from PluginState.setSnapshot
  _setSnapshotState(options: StructureComponentManager.Options) {
    this.updateState({ options });
    this.events.optionsUpdated.next('snapshot');
  }

  /**
   * Sets the options, the scene-wide defaults of the representations. A changed option reaches the representations that
   * still follow it (their value is the previous default); a representation given a value of its own keeps it (an
   * override, `reprOptionOverrides`). The options in `reset` are written to every representation, overrides included.
   */
  async setOptions(
    options: StructureComponentManager.Options,
    params?: { reset?: readonly StructureComponentManager.ReprOptionKey[] },
  ) {
    const changedOptions = (Object.keys(options) as StructureComponentManager.OptionKey[]).filter(
      (k) => options[k] !== this.state.options[k],
    );
    const previous = this.state.options;
    // The clip objects these options put on every representation, to be replaced by the new ones (a representation's
    // own objects, set by a clipping editor or by code, are kept: RepresentationClip.replaceOwned)
    const previousClip = previous.clipObjects.objects;
    this.updateState({ options });
    this.events.optionsUpdated.next(void 0);

    const update = this.dataState.build();

    for (const s of this.currentStructures) {
      for (const c of s.components) {
        this.updateReprParams(update, c, previous, previousClip, params?.reset ?? []);
      }
    }

    return this.plugin.dataTransaction(async () => {
      await update.commit();
      // the focus representation behavior is optional: update it when present, never insert it
      if (this.plugin.state.hasBehavior(StructureFocusRepresentationId)) {
        await this.plugin.state.updateBehavior<StructureFocusRepresentationProps>(
          StructureFocusRepresentationId,
          (p) => {
            p.ignoreHydrogens = options.hydrogens !== 'all';
            p.ignoreHydrogensVariant = options.hydrogens === 'only-polar' ? 'non-polar' : 'all';
            p.ignoreLight = options.ignoreLight;
            p.material = options.materialStyle;
            p.clip = options.clipObjects;
            p.interior = options.interior;
            p.animation = options.animation;
          },
        );
      }
      for (const key of changedOptions) {
        // copy: a handler may unregister itself
        for (const handler of [...(this.optionHandlers.get(key) ?? [])]) {
          await handler(options[key], this);
        }
      }
    });
  }

  private optionHandlers = new Map<
    StructureComponentManager.OptionKey,
    StructureComponentManager.OptionHandler<any>[]
  >();

  /**
   * Registers a handler that applies an option owned by an optional behavior, for example `interactions`. The option
   * slot always exists and round-trips through snapshots; without a handler a changed value is preserved but ignored.
   * The handler runs from `setOptions` after the options are updated, when the value of its option changed.
   * Returns a function that removes the handler.
   */
  registerOptionHandler<K extends StructureComponentManager.OptionKey>(
    key: K,
    handler: StructureComponentManager.OptionHandler<K>,
  ): () => void {
    const handlers = this.optionHandlers.get(key) ?? [];
    handlers.push(handler);
    this.optionHandlers.set(key, handlers);
    return () => {
      const current = this.optionHandlers.get(key);
      if (!current) return;
      const idx = current.indexOf(handler);
      if (idx >= 0) current.splice(idx, 1);
      if (current.length === 0) this.optionHandlers.delete(key);
    };
  }

  private updateReprParams(
    update: StateBuilder.Root,
    component: StructureComponentRef,
    previous: StructureComponentManager.Options,
    previousClip: readonly RepresentationClip.Object[],
    reset: readonly StructureComponentManager.ReprOptionKey[],
  ) {
    const options = this.state.options;
    const changed = StructureComponentManager.ReprOptionKeys.filter(
      (k) =>
        reset.includes(k) ||
        !PD.isParamEqual(StructureComponentManager.OptionsParams[k] as PD.Any, previous[k], options[k]),
    );
    for (const r of component.representations) {
      if (r.cell.transform.transformer !== StructureRepresentation3D) continue;

      const params = r.cell.transform.params as StateTransformer.Params<StructureRepresentation3D>;
      const nextClip = RepresentationClip.replaceOwned(params.type.params.clip, previousClip, options.clipObjects);
      // what follows the previous default (or is reset) and is not the new one already
      const keys = changed.filter(
        (k) =>
          (reset.includes(k) ||
            StructureComponentManager.reprHasOption(params.type.name, params.type.params, k, previous) === true) &&
          StructureComponentManager.reprHasOption(params.type.name, params.type.params, k, options) === false,
      );
      if (!keys.length && PD.areEqual(Clip.Params, params.type.params.clip, nextClip)) continue;
      update.to(r.cell).update((old) => {
        for (const k of keys) StructureComponentManager.applyReprOption(old.type.name, old.type.params, k, options);
        old.type.params.clip = nextClip;
      });
    }
  }

  applyPreset<P extends StructureRepresentationPresetProvider>(
    structures: ReadonlyArray<StructureRef>,
    provider: P,
    params?: StructureRepresentationPresetProvider.Params<P>,
  ): Promise<any> {
    return this.plugin.dataTransaction(
      async () => {
        for (const s of structures) {
          const preset = await this.plugin.builders.structure.representation.applyPreset(s.cell, provider, params);
          await this.syncPreset(s, preset);
        }
      },
      { canUndo: 'Preset' },
    );
  }

  private syncPreset(root: StructureRef, preset?: StructureRepresentationPresetProvider.Result) {
    if (!preset || !preset.components) return this.clearComponents([root]);

    const keptRefs = new Set<string>();
    objectForEach(preset.components, (c) => {
      if (c) keptRefs.add(c.ref);
    });

    if (preset.representations) {
      objectForEach(preset.representations, (r) => {
        if (r) keptRefs.add(r.ref);
      });
    }

    if (keptRefs.size === 0) return this.clearComponents([root]);

    let changed = false;
    const update = this.dataState.build();

    const sync = (r: StructureHierarchyRef) => {
      if (!keptRefs.has(r.cell.transform.ref)) {
        changed = true;
        update.delete(r.cell);
      }
    };

    for (const c of root.components) {
      sync(c);
      for (const r of c.representations) sync(r);
      if (c.genericRepresentations) {
        for (const r of c.genericRepresentations) sync(r);
      }
    }

    if (root.genericRepresentations) {
      for (const r of root.genericRepresentations) {
        sync(r);
      }
    }

    if (changed) return update.commit();
  }

  clear(structures: ReadonlyArray<StructureRef>) {
    return this.clearComponents(structures);
  }

  selectThis(components: ReadonlyArray<StructureComponentRef>) {
    const mng = this.plugin.managers.structure.selection;
    mng.clear();
    for (const c of components) {
      const loci = Structure.toSubStructureElementLoci(c.structure.cell.obj!.data, c.cell.obj?.data!);
      mng.fromLoci('set', loci);
    }
  }

  canBeModified(ref: StructureHierarchyRef) {
    return this.plugin.builders.structure.isComponentTransform(ref.cell);
  }

  modifyByCurrentSelection(
    components: ReadonlyArray<StructureComponentRef>,
    action: StructureComponentManager.ModifyAction,
  ) {
    return this.plugin.runTask(
      Task.create('Modify Component', async (taskCtx) => {
        const b = this.dataState.build();
        for (const c of components) {
          if (!this.canBeModified(c)) continue;

          const selection = this.plugin.managers.structure.selection.getStructure(c.structure.cell.obj!.data);
          if (!selection || selection.elementCount === 0) continue;
          this.modifyComponent(b, c, selection, action);
        }
        await this.dataState.updateTree(b, { canUndo: 'Modify Selection' }).runInContext(taskCtx);
      }),
    );
  }

  toggleVisibility(components: ReadonlyArray<StructureComponentRef>, reprPivot?: StructureRepresentationRef) {
    if (components.length === 0) return;

    if (!reprPivot) {
      const isHidden = !components[0].cell.state.isHidden;
      for (const c of components) {
        setSubtreeVisibility(this.dataState, c.cell.transform.ref, isHidden);
      }
    } else {
      const index = components[0].representations.indexOf(reprPivot);
      const isHidden = !reprPivot.cell.state.isHidden;

      for (const c of components) {
        // TODO: is it ok to use just the index here? Could possible lead to ugly edge cases, but perhaps not worth the trouble to "fix".
        const repr = c.representations[index];
        if (!repr) continue;
        setSubtreeVisibility(this.dataState, repr.cell.transform.ref, isHidden);
      }
    }
  }

  removeRepresentations(components: ReadonlyArray<StructureComponentRef>, pivot?: StructureRepresentationRef) {
    if (components.length === 0) return;

    const toRemove: StructureHierarchyRef[] = [];
    if (pivot) {
      const index = components[0].representations.indexOf(pivot);
      if (index < 0) return;

      for (const c of components) {
        if (c.representations[index]) toRemove.push(c.representations[index]);
      }
    } else {
      for (const c of components) {
        for (const r of c.representations) {
          toRemove.push(r);
        }
      }
    }

    return this.plugin.managers.structure.hierarchy.remove(toRemove, true);
  }

  updateRepresentations(
    components: ReadonlyArray<StructureComponentRef>,
    pivot: StructureRepresentationRef,
    params: StateTransformer.Params<StructureRepresentation3D>,
  ) {
    if (components.length === 0) return Promise.resolve();

    const index = components[0].representations.indexOf(pivot);
    if (index < 0) return Promise.resolve();

    const update = this.dataState.build();

    for (const c of components) {
      // TODO: is it ok to use just the index here? Could possible lead to ugly edge cases, but perhaps not worth the trouble to "fix".
      const repr = c.representations[index];
      if (!repr) continue;
      if (repr.cell.transform.transformer !== pivot.cell.transform.transformer) continue;

      update.to(repr.cell).update(params);
    }

    return update.commit({ canUndo: 'Update Representation' });
  }

  /**
   * To update theme for all selected structures, use
   *   plugin.dataTransaction(async () => {
   *      for (const s of structure.hierarchy.selection.structures) await updateRepresentationsTheme(s.componets, ...);
   *   }, { canUndo: 'Update Theme' });
   */
  updateRepresentationsTheme<C extends ColorTheme.BuiltIn, S extends SizeTheme.BuiltIn>(
    components: ReadonlyArray<StructureComponentRef>,
    params: StructureComponentManager.UpdateThemeParams<C, S>,
  ): Promise<any> | undefined;
  updateRepresentationsTheme<C extends ColorTheme.BuiltIn, S extends SizeTheme.BuiltIn>(
    components: ReadonlyArray<StructureComponentRef>,
    params: (
      c: StructureComponentRef,
      r: StructureRepresentationRef,
    ) => StructureComponentManager.UpdateThemeParams<C, S>,
  ): Promise<any> | undefined;
  updateRepresentationsTheme(
    components: ReadonlyArray<StructureComponentRef>,
    paramsOrProvider:
      | StructureComponentManager.UpdateThemeParams<any, any>
      | ((
          c: StructureComponentRef,
          r: StructureRepresentationRef,
        ) => StructureComponentManager.UpdateThemeParams<any, any>),
  ) {
    if (components.length === 0) return;

    const update = this.dataState.build();

    for (const c of components) {
      for (const repr of c.representations) {
        const old = repr.cell.transform.params;
        const params: StructureComponentManager.UpdateThemeParams<any, any> =
          typeof paramsOrProvider === 'function' ? paramsOrProvider(c, repr) : paramsOrProvider;

        const colorTheme =
          params.color === 'default'
            ? createStructureColorThemeParams(this.plugin, c.structure.cell.obj?.data, old?.type.name)
            : params.color
              ? createStructureColorThemeParams(
                  this.plugin,
                  c.structure.cell.obj?.data,
                  old?.type.name,
                  params.color,
                  params.colorParams,
                )
              : void 0;
        const sizeTheme =
          params.size === 'default'
            ? createStructureSizeThemeParams(this.plugin, c.structure.cell.obj?.data, old?.type.name)
            : params.size
              ? createStructureSizeThemeParams(
                  this.plugin,
                  c.structure.cell.obj?.data,
                  old?.type.name,
                  params.size,
                  params.sizeParams,
                )
              : void 0;

        if (colorTheme || sizeTheme) {
          update.to(repr.cell).update((prev) => {
            if (colorTheme) prev.colorTheme = colorTheme;
            if (sizeTheme) prev.sizeTheme = sizeTheme;
          });
        }
      }
    }

    return update.commit({ canUndo: 'Update Theme' });
  }

  addRepresentation(components: ReadonlyArray<StructureComponentRef>, type: string) {
    if (components.length === 0) return;

    const {
      hydrogens,
      visualQuality: quality,
      ignoreLight,
      materialStyle: material,
      clipObjects: clip,
      solidSurface,
      interior,
      animation,
    } = this.state.options;
    const ignoreHydrogens = hydrogens !== 'all';
    const ignoreHydrogensVariant = hydrogens === 'only-polar' ? 'non-polar' : 'all';
    const typeParams = {
      ignoreHydrogens,
      ignoreHydrogensVariant,
      quality,
      ignoreLight,
      material,
      clip,
      interior,
      animation,
      ...(isSurfaceRepresentationType(type) && { solidInterior: solidSurface }),
    };

    return this.plugin.dataTransaction(
      async () => {
        for (const component of components) {
          await this.plugin.builders.structure.representation.addRepresentation(component.cell, {
            type: this.plugin.representation.structure.registry.get(type),
            typeParams,
          });
        }
      },
      { canUndo: 'Add Representation' },
    );
  }

  private tryFindComponent(structure: StructureRef, selection: StructureSelectionQuery) {
    if (structure.components.length === 0) return;

    return this.plugin.runTask(
      Task.create('Find Component', async (taskCtx) => {
        const data = structure.cell.obj?.data;
        if (!data) return;
        const sel = StructureSelection.unionStructure(await selection.getSelection(this.plugin, taskCtx, data));

        for (const c of structure.components) {
          const comp = c.cell.obj?.data;
          if (!comp || !c.cell.parent) continue;

          if (structureAreEqual(sel, comp)) return c.cell;
        }
      }),
    );
  }

  async add(params: StructureComponentManager.AddParams, structures?: ReadonlyArray<StructureRef>) {
    return this.plugin.dataTransaction(
      async () => {
        const xs = structures || this.currentStructures;
        if (xs.length === 0) return;

        const {
          hydrogens,
          visualQuality: quality,
          ignoreLight,
          materialStyle: material,
          clipObjects: clip,
          solidSurface,
          interior,
          animation,
        } = this.state.options;
        const ignoreHydrogens = hydrogens !== 'all';
        const ignoreHydrogensVariant = hydrogens === 'only-polar' ? 'non-polar' : 'all';
        const typeParams = {
          ignoreHydrogens,
          ignoreHydrogensVariant,
          quality,
          ignoreLight,
          material,
          clip,
          interior,
          animation,
          ...(isSurfaceRepresentationType(params.representation) && { solidInterior: solidSurface }),
        };

        const componentKey = UUID.create22();
        for (const s of xs) {
          let component: StateObjectRef | undefined = void 0;

          if (params.options.checkExisting) {
            component = await this.tryFindComponent(s, params.selection);
          }

          if (!component) {
            component = await this.plugin.builders.structure.tryCreateComponentFromSelection(
              s.cell,
              params.selection,
              componentKey,
              {
                label: params.options.label || (params.selection === current ? 'Custom Selection' : ''),
              },
            );
          }

          if (params.representation === 'none' || !component) continue;
          await this.plugin.builders.structure.representation.addRepresentation(component, {
            type: this.plugin.representation.structure.registry.get(params.representation),
            typeParams,
          });
        }
      },
      { canUndo: 'Add Selection' },
    );
  }

  async applyTheme(params: StructureComponentManager.ThemeParams, structures?: ReadonlyArray<StructureRef>) {
    return this.plugin.dataTransaction(
      async (ctx) => {
        const xs = structures || this.currentStructures;
        if (xs.length === 0) return;

        const getLoci = async (s: Structure) =>
          StructureSelection.toLociWithSourceUnits(await params.selection.getSelection(this.plugin, ctx, s));
        for (const s of xs) {
          if (params.action.name === 'color') {
            const p = params.action.params;
            await setStructureOverpaint(this.plugin, s.components, p.color, getLoci, params.representations);
          } else if (params.action.name === 'resetColor') {
            await setStructureOverpaint(this.plugin, s.components, -1, getLoci, params.representations);
          } else if (params.action.name === 'transparency') {
            const p = params.action.params;
            await setStructureTransparency(this.plugin, s.components, p.value, getLoci, params.representations);
          } else if (params.action.name === 'emissive') {
            const p = params.action.params;
            await setStructureEmissive(this.plugin, s.components, p.value, getLoci, params.representations);
          } else if (params.action.name === 'material') {
            const p = params.action.params;
            await setStructureSubstance(this.plugin, s.components, p.material, getLoci, params.representations);
          } else if (params.action.name === 'resetMaterial') {
            await setStructureSubstance(this.plugin, s.components, void 0, getLoci, params.representations);
          } else if (params.action.name === 'clipping') {
            const p = params.action.params;
            await setStructureClipping(
              this.plugin,
              s.components,
              Clipping.Groups.fromNames(p.excludeGroups),
              getLoci,
              params.representations,
            );
          } else if (params.action.name === 'wiggle') {
            const p = params.action.params;
            await setStructureWiggle(this.plugin, s.components, p.value, getLoci, params.representations);
          }
        }
      },
      { canUndo: 'Apply Theme' },
    );
  }

  private modifyComponent(
    builder: StateBuilder.Root,
    component: StructureComponentRef,
    by: Structure,
    action: StructureComponentManager.ModifyAction,
  ) {
    const structure = component.cell.obj?.data;
    if (!structure) return;
    if ((action === 'subtract' || action === 'intersect') && !structureAreIntersecting(structure, by)) return;

    const parent = component.structure.cell.obj?.data!;
    const modified =
      action === 'union'
        ? structureUnion(parent, [structure, by])
        : action === 'intersect'
          ? structureIntersect(structure, by)
          : structureSubtract(structure, by);

    if (modified.elementCount === 0) {
      builder.delete(component.cell.transform.ref);
    } else {
      const bundle = StructureElement.Bundle.fromSubStructure(parent, modified);
      const params: StructureComponentParams = {
        type: { name: 'bundle', params: bundle },
        nullIfEmpty: true,
        label: component.cell.obj?.label!,
      };
      builder.to(component.cell).update(params);
    }
  }

  updateLabel(component: StructureComponentRef, label: string) {
    const params: StructureComponentParams = {
      type: component.cell.params?.values.type,
      nullIfEmpty: component.cell.params?.values.nullIfEmpty,
      label,
    };
    this.dataState.build().to(component.cell).update(params).commit();
  }

  private get dataState() {
    return this.plugin.state.data;
  }

  private clearComponents(structures: ReadonlyArray<StructureRef>) {
    const deletes = this.dataState.build();
    for (const s of structures) {
      for (const c of s.components) {
        deletes.delete(c.cell.transform.ref);
      }
    }
    return deletes.commit({ canUndo: 'Clear Selections' });
  }

  constructor(public plugin: PluginContext) {
    super({ options: PD.getDefaultValues(StructureComponentManager.OptionsParams) });
  }
}

namespace StructureComponentManager {
  export const OptionsParams = {
    hydrogens: PD.Select(
      'all',
      [
        ['all', 'Show All'],
        ['hide-all', 'Hide All'],
        ['only-polar', 'Only Polar'],
      ] as const,
      { description: 'Determine display of hydrogen atoms in representations' },
    ),
    visualQuality: PD.Select('auto', VisualQualityOptions, {
      description: 'Control the visual/rendering quality of representations',
    }),
    ignoreLight: PD.Boolean(false, { description: 'Ignore light for stylized rendering of representations' }),
    solidSurface: PD.Boolean(true, {
      description: 'Render a solid cap where the camera near plane or a clip object cuts a surface representation',
    }),
    materialStyle: Material.getParam(),
    clipObjects: PD.Group(Clip.Params),
    interactions: PD.Group(InteractionsParams, { label: 'Non-covalent Interactions' }),
    interior: getInteriorParam(),
    animation: getAnimationParam(),
  };
  export type Options = PD.Values<typeof OptionsParams>;
  export type OptionKey = keyof Options;

  /**
   * The options each representation takes as its own params: scene-wide defaults it follows until it is given a value
   * of its own (an override, kept by `setOptions`). Clip objects are not among them: those of the options and a
   * representation's own are kept apart (`RepresentationClip.replaceOwned`).
   */
  export const ReprOptionKeys = [
    'hydrogens',
    'visualQuality',
    'ignoreLight',
    'materialStyle',
    'solidSurface',
    'interior',
    'animation',
  ] as const satisfies readonly OptionKey[];
  export type ReprOptionKey = (typeof ReprOptionKeys)[number];

  /** The structure representation params an option is written to. */
  type ReprTypeParams = Record<string, any>;

  /**
   * Whether a representation (its type and type params) has the option's value of `options`; undefined when it does not
   * take that option (solid surface on a cartoon, interior on a type without one).
   */
  export function reprHasOption(type: string, p: ReprTypeParams, key: ReprOptionKey, options: Options) {
    switch (key) {
      case 'hydrogens': {
        const ignore = options.hydrogens !== 'all';
        if (!!p.ignoreHydrogens !== ignore) return false;
        // shown, which hydrogens would be hidden does not matter
        return (
          !ignore || (p.ignoreHydrogensVariant ?? 'all') === (options.hydrogens === 'only-polar' ? 'non-polar' : 'all')
        );
      }
      case 'visualQuality':
        return p.quality === options.visualQuality;
      case 'ignoreLight':
        return !!p.ignoreLight === options.ignoreLight;
      case 'materialStyle':
        return !!p.material && Material.areEqual(p.material, options.materialStyle);
      case 'solidSurface':
        return isSurfaceRepresentationType(type) ? p.solidInterior === options.solidSurface : undefined;
      case 'interior':
        return p.interior ? areInteriorPropsEquals(p.interior, options.interior) : undefined;
      case 'animation':
        return p.animation ? areAnimationPropsEqual(p.animation, options.animation) : undefined;
    }
  }

  /** Writes the option's value of `options` into a representation's type params (mutated), where it takes the option. */
  export function applyReprOption(type: string, p: ReprTypeParams, key: ReprOptionKey, options: Options) {
    switch (key) {
      case 'hydrogens':
        p.ignoreHydrogens = options.hydrogens !== 'all';
        p.ignoreHydrogensVariant = options.hydrogens === 'only-polar' ? 'non-polar' : 'all';
        return;
      case 'visualQuality':
        p.quality = options.visualQuality;
        return;
      case 'ignoreLight':
        p.ignoreLight = options.ignoreLight;
        return;
      case 'materialStyle':
        p.material = options.materialStyle;
        return;
      case 'solidSurface':
        if (isSurfaceRepresentationType(type)) p.solidInterior = options.solidSurface;
        return;
      case 'interior':
        if (p.interior) p.interior = options.interior;
        return;
      case 'animation':
        if (p.animation) p.animation = options.animation;
        return;
    }
  }

  /**
   * The options a representation overrides: those it takes with a value other than the options' (its own). For a
   * structure representation's params (`StructureRepresentation3D`).
   */
  export function reprOptionOverrides(type: string, p: ReprTypeParams, options: Options): ReprOptionKey[] {
    return ReprOptionKeys.filter((k) => reprHasOption(type, p, k, options) === false);
  }

  /**
   * A representation's value of an option, in the options' terms (`hydrogens: 'hide-all'`); undefined when it does not
   * take it.
   */
  export function reprOptionValue<K extends ReprOptionKey>(
    type: string,
    p: ReprTypeParams,
    key: K,
  ): Options[K] | undefined {
    switch (key) {
      case 'hydrogens':
        return (
          !p.ignoreHydrogens ? 'all' : p.ignoreHydrogensVariant === 'non-polar' ? 'only-polar' : 'hide-all'
        ) as Options[K];
      case 'visualQuality':
        return p.quality;
      case 'ignoreLight':
        return !!p.ignoreLight as Options[K];
      case 'materialStyle':
        return p.material;
      case 'solidSurface':
        return isSurfaceRepresentationType(type) ? p.solidInterior : undefined;
      case 'interior':
        return p.interior;
      case 'animation':
        return p.animation;
    }
    return undefined;
  }
  /** Applies a changed option value, see `registerOptionHandler`. */
  export type OptionHandler<K extends OptionKey> = (
    value: Options[K],
    manager: StructureComponentManager,
  ) => void | Promise<void>;

  /** The default selection: `current` when it is registered, otherwise the first option. */
  export function getDefaultSelectionQuery(
    options: ReadonlyArray<[StructureSelectionQuery, string, string]>,
  ): StructureSelectionQuery | undefined {
    return options.find((o) => o[0] === current)?.[0] ?? options[0]?.[0];
  }

  /** A select of the registered queries; empty when no query is registered. */
  function getSelectionQuerySelect(plugin: PluginContext, isHidden: boolean | undefined) {
    const { options } = plugin.query.structure.registry;
    return PD.Select<StructureSelectionQuery>(getDefaultSelectionQuery(options) as StructureSelectionQuery, options, {
      isHidden,
    });
  }

  export function getAddParams(
    plugin: PluginContext,
    params?: { pivot?: StructureRef; allowNone: boolean; hideSelection?: boolean; checkExisting?: boolean },
  ) {
    params = {
      pivot: plugin.managers.structure.component.pivotStructure,
      allowNone: true,
      hideSelection: false,
      checkExisting: false,
      ...params,
    };
    return {
      selection: getSelectionQuerySelect(plugin, params?.hideSelection),
      representation: getRepresentationTypesSelect(
        plugin,
        params?.pivot,
        params?.allowNone ? [['none', '< Create Later >']] : [],
      ),
      options: PD.Group({
        label: PD.Text(''),
        checkExisting: PD.Boolean(!!params?.checkExisting, {
          help: () => ({
            description:
              'Checks if a selection with the specifield elements already exists to avoid creating duplicate components.',
          }),
        }),
      }),
    };
  }
  export type AddParams = {
    selection: StructureSelectionQuery;
    options: { checkExisting: boolean; label: string };
    representation: string;
  };

  export function getThemeParams(plugin: PluginContext, pivot: StructureRef | StructureComponentRef | undefined) {
    return {
      selection: getSelectionQuerySelect(plugin, false),
      action: PD.MappedStatic('color', {
        color: PD.Group(
          {
            color: PD.Color(ColorNames.blue, { isExpanded: true }),
          },
          { isFlat: true },
        ),
        resetColor: PD.EmptyGroup({ label: 'Reset Color' }),
        transparency: PD.Group(
          {
            value: PD.Numeric(0.5, { min: 0, max: 1, step: 0.01 }),
          },
          { isFlat: true },
        ),
        emissive: PD.Group(
          {
            value: PD.Numeric(0.5, { min: 0, max: 1, step: 0.01 }),
          },
          { isFlat: true },
        ),
        material: PD.Group(
          {
            material: Material.getParam({ isFlat: true }),
          },
          { isFlat: true },
        ),
        resetMaterial: PD.EmptyGroup({ label: 'Reset Material' }),
        clipping: PD.Group(
          {
            excludeGroups: PD.MultiSelect([] as Clipping.Groups.Names[], PD.objectToOptions(Clipping.Groups.Names)),
          },
          { isFlat: true },
        ),
        wiggle: PD.Group(
          {
            value: PD.Numeric(1, { min: 0, max: 5, step: 0.01 }),
          },
          { isFlat: true },
        ),
      }),
      representations: PD.MultiSelect([], getRepresentationTypes(plugin, pivot), { emptyValue: 'All' }),
    };
  }
  export type ThemeParams = PD.Values<ReturnType<typeof getThemeParams>>;

  export function getRepresentationTypes(
    plugin: PluginContext,
    pivot: StructureRef | StructureComponentRef | undefined,
  ) {
    return pivot?.cell.obj?.data
      ? plugin.representation.structure.registry.getApplicableTypes(pivot.cell.obj?.data!)
      : plugin.representation.structure.registry.types;
  }

  function getRepresentationTypesSelect(
    plugin: PluginContext,
    pivot: StructureRef | undefined,
    custom: [string, string][],
    label?: string,
  ) {
    const types = [...custom, ...getRepresentationTypes(plugin, pivot)] as [string, string][];
    return PD.Select(types[0][0], types, { label });
  }

  export type ModifyAction = 'union' | 'subtract' | 'intersect';

  export interface UpdateThemeParams<C extends ColorTheme.BuiltIn, S extends SizeTheme.BuiltIn> {
    /**
     * this works for any theme name (use 'name as any'), but code completion will break
     */
    color?: C | 'default';
    colorParams?: ColorTheme.BuiltInParams<C>;
    size?: S | 'default';
    sizeParams?: SizeTheme.BuiltInParams<S>;
  }
}
