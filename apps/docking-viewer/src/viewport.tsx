/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { InteractionsRepresentationProvider } from '@molstar/graphics/props/computed/representations/interactions';
import { InteractionTypeColorThemeProvider } from '@molstar/graphics/props/computed/themes/interaction-type';
import {
  presetStaticComponent,
  StructureRepresentationPresetProvider,
} from '@molstar/engine/state/builder/structure/representation-presets/types';
import { StructureSelectionQuery } from '@molstar/engine/state/queries/structure/query';
import { ligand } from '@molstar/engine/state/queries/structure/type';
import type { StructureRef } from '@molstar/engine/state/manager/structure/hierarchy-state';
import { PluginUIComponent } from '@molstar/plugin-ui-v5/base';
import { LociLabels } from '@molstar/plugin-ui-v5/controls';
import { Button } from '@molstar/plugin-ui-v5/controls/common';
import { BackgroundTaskProgress } from '@molstar/plugin-ui-v5/task';
import { Toasts } from '@molstar/plugin-ui-v5/toast';
import { Viewport, ViewportControls } from '@molstar/plugin-ui-v5/viewport';
import { PluginCommands } from '@molstar/engine/commands';
import { PluginConfig } from '@molstar/engine/config';
import { PluginContext } from '@molstar/engine/context';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import { StateObjectRef } from '@molstar/core/state';
import { Color } from '@molstar/core/util/color';
import { Material } from '@molstar/core/util/material';

function shinyStyle(plugin: PluginContext) {
  return PluginCommands.Canvas3D.SetSettings(plugin, {
    settings: {
      renderer: {
        ...plugin.canvas3d!.props.renderer,
      },
      postprocessing: {
        ...plugin.canvas3d!.props.postprocessing,
        occlusion: { name: 'off', params: {} },
        shadow: { name: 'off', params: {} },
        outline: { name: 'off', params: {} },
      },
    },
  });
}

function occlusionStyle(plugin: PluginContext) {
  return PluginCommands.Canvas3D.SetSettings(plugin, {
    settings: {
      renderer: {
        ...plugin.canvas3d!.props.renderer,
      },
      postprocessing: {
        ...plugin.canvas3d!.props.postprocessing,
        outline: {
          name: 'on',
          params: {
            width: 0.001,
            depthGap: 0.015,
            color: Color(0x0000),
            includeTransparent: true,
          },
        },
        shadow: { name: 'off', params: {} },
      },
    },
  });
}

const ligandPlusSurroundings = StructureSelectionQuery(
  'Surrounding Residues (5 \u212B) of Ligand plus Ligand itself',
  MS.struct.modifier.union([
    MS.struct.modifier.includeSurroundings({
      0: ligand.expression,
      radius: 5,
      'as-whole-residues': true,
    }),
  ]),
);

const ligandSurroundings = StructureSelectionQuery(
  'Surrounding Residues (5 \u212B) of Ligand',
  MS.struct.modifier.union([
    MS.struct.modifier.exceptBy({
      0: ligandPlusSurroundings.expression,
      by: ligand.expression,
    }),
  ]),
);

const PresetParams = {
  ...StructureRepresentationPresetProvider.CommonParams,
};

const CustomMaterial = Material({ roughness: 0.2, metalness: 0 });

export const StructurePreset = StructureRepresentationPresetProvider({
  id: 'preset-structure',
  display: { name: 'Structure' },
  params: () => PresetParams,
  async apply(ref, params, plugin) {
    const structureCell = StateObjectRef.resolveAndCheck(plugin.state.data, ref);
    if (!structureCell) return {};

    const components = {
      ligand: await presetStaticComponent(plugin, structureCell, 'ligand'),
      polymer: await presetStaticComponent(plugin, structureCell, 'polymer'),
    };

    const { update, builder, typeParams } = StructureRepresentationPresetProvider.reprBuilder(plugin, params);
    const representations = {
      ligand: builder.buildRepresentation(
        update,
        components.ligand,
        {
          type: 'ball-and-stick',
          typeParams: { ...typeParams, material: CustomMaterial, sizeFactor: 0.35 },
          color: 'element-symbol',
          colorParams: { carbonColor: { name: 'element-symbol', params: {} } },
        },
        { tag: 'ligand' },
      ),
      polymer: builder.buildRepresentation(
        update,
        components.polymer,
        {
          type: 'cartoon',
          typeParams: { ...typeParams, material: CustomMaterial },
          color: 'chain-id',
          colorParams: { palette: (plugin.customState as any).colorPalette } as any,
        },
        { tag: 'polymer' },
      ),
    };

    await update.commit({ revertOnError: true });
    await shinyStyle(plugin);
    plugin.managers.interactivity.setProps({ granularity: 'residue' });

    return { components, representations };
  },
});

export const IllustrativePreset = StructureRepresentationPresetProvider({
  id: 'preset-illustrative',
  display: { name: 'Illustrative' },
  params: () => PresetParams,
  async apply(ref, params, plugin) {
    const structureCell = StateObjectRef.resolveAndCheck(plugin.state.data, ref);
    if (!structureCell) return {};

    const components = {
      ligand: await presetStaticComponent(plugin, structureCell, 'ligand'),
      polymer: await presetStaticComponent(plugin, structureCell, 'polymer'),
    };

    const { update, builder, typeParams } = StructureRepresentationPresetProvider.reprBuilder(plugin, params);
    const representations = {
      ligand: builder.buildRepresentation(
        update,
        components.ligand,
        {
          type: 'spacefill',
          typeParams: { ...typeParams, ignoreLight: true },
          color: 'element-symbol',
          colorParams: { carbonColor: { name: 'element-symbol', params: {} } },
        },
        { tag: 'ligand' },
      ),
      polymer: builder.buildRepresentation(
        update,
        components.polymer,
        {
          type: 'spacefill',
          typeParams: { ...typeParams, ignoreLight: true },
          color: 'illustrative',
          colorParams: { palette: (plugin.customState as any).colorPalette } as any,
        },
        { tag: 'polymer' },
      ),
    };

    await update.commit({ revertOnError: true });
    await occlusionStyle(plugin);
    plugin.managers.interactivity.setProps({ granularity: 'residue' });

    return { components, representations };
  },
});

const SurfacePreset = StructureRepresentationPresetProvider({
  id: 'preset-surface',
  display: { name: 'Surface' },
  params: () => PresetParams,
  async apply(ref, params, plugin) {
    const structureCell = StateObjectRef.resolveAndCheck(plugin.state.data, ref);
    const structure = structureCell?.obj?.data;
    if (!structureCell || !structure) return {};

    const components = {
      ligand: await presetStaticComponent(plugin, structureCell, 'ligand'),
      polymer: await presetStaticComponent(plugin, structureCell, 'polymer'),
    };

    const { update, builder, typeParams } = StructureRepresentationPresetProvider.reprBuilder(plugin, params);
    const representations = {
      ligand: builder.buildRepresentation(
        update,
        components.ligand,
        {
          type: 'ball-and-stick',
          typeParams: { ...typeParams, material: CustomMaterial, sizeFactor: 0.26 },
          color: 'element-symbol',
          colorParams: { carbonColor: { name: 'element-symbol', params: {} } },
        },
        { tag: 'ligand' },
      ),
      polymer: builder.buildRepresentation(
        update,
        components.polymer,
        {
          type: 'molecular-surface',
          typeParams: {
            ...typeParams,
            material: CustomMaterial,
            quality: 'custom',
            resolution: 0.5,
            doubleSided: true,
          },
          color: 'partial-charge',
        },
        { tag: 'polymer' },
      ),
    };

    await update.commit({ revertOnError: true });
    await shinyStyle(plugin);
    plugin.managers.interactivity.setProps({ granularity: 'residue' });

    return { components, representations };
  },
});

const PocketPreset = StructureRepresentationPresetProvider({
  id: 'preset-pocket',
  display: { name: 'Pocket' },
  params: () => PresetParams,
  async apply(ref, params, plugin) {
    const structureCell = StateObjectRef.resolveAndCheck(plugin.state.data, ref);
    const structure = structureCell?.obj?.data;
    if (!structureCell || !structure) return {};

    const components = {
      ligand: await presetStaticComponent(plugin, structureCell, 'ligand'),
      surroundings: await plugin.builders.structure.tryCreateComponentFromSelection(
        structureCell,
        ligandSurroundings,
        `surroundings`,
      ),
    };

    const { update, builder, typeParams } = StructureRepresentationPresetProvider.reprBuilder(plugin, params);
    const representations = {
      ligand: builder.buildRepresentation(
        update,
        components.ligand,
        {
          type: 'ball-and-stick',
          typeParams: { ...typeParams, material: CustomMaterial, sizeFactor: 0.26 },
          color: 'element-symbol',
          colorParams: { carbonColor: { name: 'element-symbol', params: {} } },
        },
        { tag: 'ligand' },
      ),
      surroundings: builder.buildRepresentation(
        update,
        components.surroundings,
        {
          type: 'molecular-surface',
          typeParams: {
            ...typeParams,
            material: CustomMaterial,
            includeParent: true,
            quality: 'custom',
            resolution: 0.2,
            doubleSided: true,
          },
          color: 'partial-charge',
        },
        { tag: 'surroundings' },
      ),
    };

    await update.commit({ revertOnError: true });
    await shinyStyle(plugin);
    plugin.managers.interactivity.setProps({ granularity: 'element' });

    return { components, representations };
  },
});

const InteractionsPreset = StructureRepresentationPresetProvider({
  id: 'preset-interactions',
  display: { name: 'Interactions' },
  params: () => PresetParams,
  async apply(ref, params, plugin) {
    const structureCell = StateObjectRef.resolveAndCheck(plugin.state.data, ref);
    const structure = structureCell?.obj?.data;
    if (!structureCell || !structure) return {};

    const components = {
      ligand: await presetStaticComponent(plugin, structureCell, 'ligand'),
      surroundings: await plugin.builders.structure.tryCreateComponentFromSelection(
        structureCell,
        ligandSurroundings,
        `surroundings`,
      ),
      interactions: await presetStaticComponent(plugin, structureCell, 'ligand'),
    };

    const { update, builder, typeParams } = StructureRepresentationPresetProvider.reprBuilder(plugin, params);
    const representations = {
      ligand: builder.buildRepresentation(
        update,
        components.ligand,
        {
          type: 'ball-and-stick',
          typeParams: { ...typeParams, material: CustomMaterial, sizeFactor: 0.3 },
          color: 'element-symbol',
          colorParams: { carbonColor: { name: 'element-symbol', params: {} } },
        },
        { tag: 'ligand' },
      ),
      ballAndStick: builder.buildRepresentation(
        update,
        components.surroundings,
        {
          type: 'ball-and-stick',
          typeParams: { ...typeParams, material: CustomMaterial, sizeFactor: 0.1, sizeAspectRatio: 1 },
          color: 'element-symbol',
          colorParams: { carbonColor: { name: 'element-symbol', params: {} } },
        },
        { tag: 'ball-and-stick' },
      ),
      interactions: builder.buildRepresentation(
        update,
        components.interactions,
        {
          type: InteractionsRepresentationProvider,
          typeParams: { ...typeParams, material: CustomMaterial, includeParent: true, parentDisplay: 'between' },
          color: InteractionTypeColorThemeProvider,
        },
        { tag: 'interactions' },
      ),
      label: builder.buildRepresentation(
        update,
        components.surroundings,
        {
          type: 'label',
          typeParams: { ...typeParams, material: CustomMaterial, background: false, borderWidth: 0.1 },
          color: 'uniform',
          colorParams: { value: Color(0x000000) },
        },
        { tag: 'label' },
      ),
    };

    await update.commit({ revertOnError: true });
    await shinyStyle(plugin);
    plugin.managers.interactivity.setProps({ granularity: 'element' });

    return { components, representations };
  },
});

export const ShowButtons = PluginConfig.item('showButtons', true);

export class ViewportComponent extends PluginUIComponent {
  async _set(structures: readonly StructureRef[], preset: StructureRepresentationPresetProvider) {
    await this.plugin.managers.structure.component.clear(structures);
    await this.plugin.managers.structure.component.applyPreset(structures, preset);
  }

  set = async (preset: StructureRepresentationPresetProvider) => {
    await this._set(this.plugin.managers.structure.hierarchy.selection.structures, preset);
  };

  structurePreset = () => this.set(StructurePreset);
  illustrativePreset = () => this.set(IllustrativePreset);
  surfacePreset = () => this.set(SurfacePreset);
  pocketPreset = () => this.set(PocketPreset);
  interactionsPreset = () => this.set(InteractionsPreset);

  get showButtons() {
    return this.plugin.config.get(ShowButtons);
  }

  render() {
    const VPControls = this.plugin.spec.components?.viewport?.controls || ViewportControls;

    return (
      <>
        <Viewport />
        {this.showButtons && (
          <div className="msp-viewport-top-left-controls">
            <div style={{ marginBottom: '4px' }}>
              <Button onClick={this.structurePreset}>Structure</Button>
            </div>
            <div style={{ marginBottom: '4px' }}>
              <Button onClick={this.illustrativePreset}>Illustrative</Button>
            </div>
            <div style={{ marginBottom: '4px' }}>
              <Button onClick={this.surfacePreset}>Surface</Button>
            </div>
            {/* <div style={{ marginBottom: '4px' }}>
                    <Button onClick={this.pocketPreset}>Pocket</Button>
                </div> */}
            <div style={{ marginBottom: '4px' }}>
              <Button onClick={this.interactionsPreset}>Interactions</Button>
            </div>
          </div>
        )}
        <VPControls />
        <BackgroundTaskProgress />
        <div className="msp-highlight-toast-wrapper">
          <LociLabels />
          <Toasts />
        </div>
      </>
    );
  }
}
