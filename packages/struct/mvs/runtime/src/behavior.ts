/**
 * Copyright (c) 2023-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Adam Midlik <midlik@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import { CustomStructureProperty } from '@molstar/model/props/common/custom-structure-property';
import type { PluginDragAndDropEntry } from '@molstar/engine/state/manager/drag-and-drop';
import { PluginBehavior } from '@molstar/engine/behavior/behavior';
import { PluginContext } from '@molstar/engine/context';
import { PluginSpec, type PluginRegistryEntry } from '@molstar/engine/spec';
import { StateObject, StateObjectCell, StateTree } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import { fileToDataUri } from '@molstar/core/util/file';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { MVSAnnotationColorThemeProvider } from '@molstar/mvs/components/annotation-color-theme';
import { MVSAnnotationLabelRepresentationProvider } from '@molstar/mvs/components/annotation-label/representation';
import { MVSAnnotationsProvider } from '@molstar/mvs/components/annotation-prop';
import {
  MVSAnnotationTooltipsLabelProvider,
  MVSAnnotationTooltipsProvider,
} from '@molstar/mvs/components/annotation-tooltips-prop';
import { CustomLabelRepresentationProvider } from '@molstar/mvs/components/custom-label/representation';
import { CustomTooltipsLabelProvider, CustomTooltipsProvider } from '@molstar/mvs/components/custom-tooltips-prop';
import { LoadMvsData, MVSJFormatProvider, MVSXFormatProvider, loadMVSX } from '@molstar/mvs/components/formats';
import { IsMVSModelProvider } from '@molstar/mvs/components/is-mvs-model-prop';
import { makeMultilayerColorThemeProvider } from '@molstar/mvs/components/multilayer-color-theme';
import { MVSSplitUniformColorThemeProvider } from '@molstar/mvs/components/split-uniform-color-theme';
import { loadMVS } from '@molstar/mvs/load';
import { MVSData } from '@molstar/mvs-builder/mvs-data';
import { MVS_BEHAVIOR_NAME } from './behavior-id.js';

/** Custom properties of the MVS behavior. They take the `autoAttach` param, which `update()` changes, so they cannot be part of a registry entry. */
interface Registrables {
  customModelProperties: CustomModelProperty.Provider<any, any>[];
  customStructureProperties: CustomStructureProperty.Provider<any, any>[];
}

/**
 * The providers `MolViewSpec` registers, as a registry entry: its representations, color themes, loci labels, the
 * drag-and-drop handler, the MVSJ and MVSX formats, and its action. The multilayer color theme is built from the given
 * registry, which must be the color theme registry of the plugin the entry is registered in.
 */
export function createMVSRegistryEntry(colorThemeRegistry: ColorTheme.Registry): PluginRegistryEntry {
  return {
    structure: {
      representations: [CustomLabelRepresentationProvider, MVSAnnotationLabelRepresentationProvider],
      themes: {
        color: [
          MVSSplitUniformColorThemeProvider,
          MVSAnnotationColorThemeProvider,
          makeMultilayerColorThemeProvider(colorThemeRegistry),
        ],
      },
    },
    formats: [MVSJFormatProvider, MVSXFormatProvider],
    lociLabels: [CustomTooltipsLabelProvider, MVSAnnotationTooltipsLabelProvider],
    dragAndDrop: [MVSDragAndDropHandler],
    actions: [LoadMvsData],
  };
}

/** Registers everything needed for loading MolViewSpec files */
export const MolViewSpec = PluginBehavior.create<{ autoAttach: boolean }>({
  name: MVS_BEHAVIOR_NAME,
  category: 'misc',
  display: {
    name: 'MolViewSpec',
    description: 'MolViewSpec extension',
  },
  ctor: class extends PluginBehavior.Handler<{ autoAttach: boolean }> {
    private readonly registrables: Registrables = {
      customModelProperties: [IsMVSModelProvider, MVSAnnotationsProvider],
      customStructureProperties: [CustomTooltipsProvider, MVSAnnotationTooltipsProvider],
    };
    private undoRegister: (() => void) | undefined;

    register(): void {
      for (const prop of this.registrables.customModelProperties) {
        this.ctx.customModelProperties.register(prop, this.params.autoAttach);
      }
      for (const prop of this.registrables.customStructureProperties) {
        this.ctx.customStructureProperties.register(prop, this.params.autoAttach);
      }
      this.undoRegister = this.ctx.register(
        createMVSRegistryEntry(this.ctx.representation.structure.themes.colorThemeRegistry),
      );

      this.ctx.state.data.registerRefResolver('mvs', (state, ref) => {
        const tagSearch = StateTree.doPreOrder(
          state.tree,
          state.tree.root,
          { ref, ret: undefined as StateObject | undefined },
          (n, _, s) => {
            if (!n.tags) return;
            for (const t of n.tags) {
              if (t.startsWith('mvs-ref:') && t.substring(8) === ref) {
                s.ret = state.cells.get(n.ref)?.obj?.data;
                return false;
              }
            }
          },
        );
        return tagSearch.ret;
      });

      this.ctx.managers.markdownExtensions.registerRefResolver('mvs', (plugin, refs) => {
        const mvsRefs = new Set(refs.map((ref) => `mvs-ref:${ref}`));
        return StateTree.doPreOrder(
          plugin.state.data.tree,
          plugin.state.data.tree.root,
          { mvsRefs, plugin, cells: [] as StateObjectCell[] },
          (n, _, s) => {
            if (!n.tags) return;
            for (const tag of n.tags) {
              if (!s.mvsRefs.has(tag)) continue;
              const cell = s.plugin.state.data.cells.get(n.ref);
              if (cell) {
                s.cells.push(cell);
                break;
              }
            }
          },
        ).cells;
      });

      this.ctx.managers.markdownExtensions.registerUriResolver('mvs', (plugin, uri) => {
        const { assets } = plugin.managers.asset;
        const asset = assets.find((a) => a.file.name === uri);
        if (!asset) {
          return undefined;
        }
        try {
          return fileToDataUri(asset.file);
        } catch (e) {
          console.error(`MVS: Failed to convert asset file to data URI for '${uri}'`, e);
          return undefined;
        }
      });
    }
    update(p: { autoAttach: boolean }) {
      const updated = this.params.autoAttach !== p.autoAttach;
      this.params.autoAttach = p.autoAttach;
      for (const prop of this.registrables.customModelProperties) {
        this.ctx.customModelProperties.setDefaultAutoAttach(prop.descriptor.name, this.params.autoAttach);
      }
      for (const prop of this.registrables.customStructureProperties) {
        this.ctx.customStructureProperties.setDefaultAutoAttach(prop.descriptor.name, this.params.autoAttach);
      }
      return updated;
    }
    unregister() {
      for (const prop of this.registrables.customModelProperties) {
        this.ctx.customModelProperties.unregister(prop.descriptor.name);
      }
      for (const prop of this.registrables.customStructureProperties) {
        this.ctx.customStructureProperties.unregister(prop.descriptor.name);
      }
      this.undoRegister?.();
      this.undoRegister = undefined;
      this.ctx.state.data.removeRefResolver('mvs');
      this.ctx.managers.markdownExtensions.removeRefResolver('mvs');
    }
  },
  params: () => ({
    autoAttach: PD.Boolean(false),
  }),
});

export const MolViewSpecBehavior = PluginSpec.Behavior(MolViewSpec);

/** DragAndDropHandler handler for `.mvsj` and `.mvsx` files */
const MVSDragAndDropHandler: PluginDragAndDropEntry = {
  name: 'mvs-mvsj-mvsx',
  /** Load .mvsj and .mvsx files. Delete previous plugin state before loading.
   * If multiple files are provided, merge their MVS data into one state.
   * Return `true` if at least one file has been loaded. */
  async handle(files: File[], plugin: PluginContext): Promise<boolean> {
    let applied = false;
    for (const file of files) {
      if (file.name.toLowerCase().endsWith('.mvsj')) {
        const task = Task.create('Load MVSJ file', async (ctx) => {
          const data = await file.text();
          const mvsData = MVSData.fromMVSJ(data);
          await loadMVS(plugin, mvsData, { sanityChecks: true, appendSnapshots: applied, sourceUrl: undefined });
        });
        await plugin.runTask(task);
        applied = true;
      }
      if (file.name.toLowerCase().endsWith('.mvsx')) {
        const task = Task.create('Load MVSX file', async (ctx) => {
          const buffer = await file.arrayBuffer();
          const array = new Uint8Array(buffer);
          const parsed = await loadMVSX(plugin, ctx, array);
          await loadMVS(plugin, parsed.mvsData, {
            sanityChecks: true,
            appendSnapshots: applied,
            sourceUrl: parsed.sourceUrl,
          });
        });
        await plugin.runTask(task);
        applied = true;
      }
    }
    return applied;
  },
};
