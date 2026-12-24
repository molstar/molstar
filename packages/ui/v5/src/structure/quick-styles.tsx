/**
 * Copyright (c) 2022-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Adam Midlik <midlik@gmail.com>
 */

import { PostprocessingParams } from '@molstar/graphics/canvas3d/passes/postprocessing';
import { PluginConfig } from '@molstar/engine/config';
import type { PluginContext } from '@molstar/engine/context';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PurePluginUIComponent } from '@molstar/plugin-ui-v5/base';
import { CollapsableControls } from '@molstar/plugin-ui-v5/controls/collapsable';
import { Button } from '@molstar/plugin-ui-v5/controls/common';
import { MagicWandSvg } from '@molstar/plugin-ui-v5/controls/icons';

export class StructureQuickStylesControls extends CollapsableControls {
  defaultState() {
    return {
      isCollapsed: false,
      header: 'Quick Styles',
      brand: { accent: 'gray' as const, svg: MagicWandSvg },
    };
  }

  renderControls() {
    return (
      <>
        <QuickStyles />
      </>
    );
  }
}

type PresetName = 'default' | 'cartoon' | 'spacefill' | 'surface';

/** Fixed preset ids resolved through the preset registry; a button is hidden when its preset is not registered. */
const FixedPresetIds = {
  default: 'preset-structure-representation-auto',
  cartoon: 'preset-structure-representation-polymer-and-ligand',
  spacefill: 'preset-structure-representation-illustrative',
  surface: 'preset-structure-representation-molecular-surface',
} as const satisfies Record<PresetName, string>;

function resolveRepresentationPreset(plugin: PluginContext, preset: PresetName) {
  const builder = plugin.builders.structure.representation;
  if (preset === 'default') {
    const configured = plugin.config.get(PluginConfig.Structure.DefaultRepresentationPreset);
    return (configured && builder.resolveProvider(configured)) || builder.resolveProvider(FixedPresetIds.default);
  }
  return builder.resolveProvider(FixedPresetIds[preset]);
}
type StyleName = 'default' | 'illustrative';

interface QuickStylesState {
  busy: boolean;
  style: StyleName;
}

export class QuickStyles extends PurePluginUIComponent<{}, QuickStylesState> {
  state: QuickStylesState = { busy: false, style: 'default' };

  async applyRepresentation(preset: PresetName) {
    this.setState({ busy: true });
    await applyRepresentationPreset(this.plugin, preset);
    await applyStyle(this.plugin, this.state.style); // reapplying current style is desired because some presets come with weird params (namely spacefill comes with ignoreLight:true)
    this.setState({ busy: false });
  }

  async applyStyle(style: StyleName) {
    this.setState({ busy: true });
    await applyStyle(this.plugin, style);
    this.setState({ busy: false, style });
  }

  private isAvailable(preset: PresetName) {
    return !!resolveRepresentationPreset(this.plugin, preset);
  }

  render() {
    const hasRepresentationPreset = (['default', 'cartoon', 'spacefill', 'surface'] as const).some((p) =>
      this.isAvailable(p),
    );
    return (
      <>
        {hasRepresentationPreset && (
          <NoncollapsableGroup title="Apply Representation">
            <div className="msp-flex-row">
              {this.isAvailable('default') && (
                <Button
                  title="Applies default representation preset (depends on structure size)"
                  onClick={() => this.applyRepresentation('default')}
                  disabled={this.state.busy}
                >
                  Default
                </Button>
              )}
              {this.isAvailable('cartoon') && (
                <Button
                  title="Applies cartoon polymer and ball-and-stick ligand representation preset"
                  onClick={() => this.applyRepresentation('cartoon')}
                  disabled={this.state.busy}
                >
                  Cartoon
                </Button>
              )}
              {this.isAvailable('spacefill') && (
                <Button
                  title="Applies spacefill representation preset"
                  onClick={() => this.applyRepresentation('spacefill')}
                  disabled={this.state.busy}
                >
                  Spacefill
                </Button>
              )}
              {this.isAvailable('surface') && (
                <Button
                  title="Applies molecular surface representation preset"
                  onClick={() => this.applyRepresentation('surface')}
                  disabled={this.state.busy}
                >
                  Surface
                </Button>
              )}
            </div>
          </NoncollapsableGroup>
        )}
        <NoncollapsableGroup title="Apply Style">
          <div className="msp-flex-row">
            <Button
              title="Applies default appearance (no outline, no ignore-light)"
              onClick={() => this.applyStyle('default')}
              disabled={this.state.busy}
            >
              Default
            </Button>
            <Button
              title="Applies illustrative appearance (outline, ignore-light)"
              onClick={() => this.applyStyle('illustrative')}
              disabled={this.state.busy}
            >
              Illustrative
            </Button>
          </div>
        </NoncollapsableGroup>
      </>
    );
  }
}

/** Visually imitates `ControlGroup` but is always expanded */
function NoncollapsableGroup(props: { title: string; children: any }): JSX.Element {
  return (
    <div className="msp-control-group-wrapper">
      <div className="msp-control-group-header">
        <div>
          <b>{props.title}</b>
        </div>
      </div>
      {props.children}
    </div>
  );
}

async function applyRepresentationPreset(plugin: PluginContext, preset: PresetName) {
  const { structures } = plugin.managers.structure.hierarchy.selection;
  const provider = resolveRepresentationPreset(plugin, preset);
  if (!provider) throw new Error(`Representation preset for '${preset}' is not registered in this plugin`);
  await plugin.managers.structure.component.applyPreset(structures, provider);
}

async function applyStyle(plugin: PluginContext, style: StyleName) {
  if (style === 'default') {
    // a style is the scene's: every representation takes it, a preset's own lighting included
    await plugin.managers.structure.component.setOptions(
      { ...plugin.managers.structure.component.state.options, ignoreLight: false },
      { reset: ['ignoreLight'] },
    );

    if (plugin.canvas3d) {
      const p = PD.getDefaultValues(PostprocessingParams);
      plugin.canvas3d.setProps({
        postprocessing: { outline: p.outline, occlusion: p.occlusion, shadow: p.shadow },
      });
    }
  }

  if (style === 'illustrative') {
    // a style is the scene's: every representation takes it, a preset's own lighting included
    await plugin.managers.structure.component.setOptions(
      { ...plugin.managers.structure.component.state.options, ignoreLight: true },
      { reset: ['ignoreLight'] },
    );

    if (plugin.canvas3d) {
      const pp = plugin.canvas3d.props.postprocessing;
      plugin.canvas3d.setProps({
        postprocessing: {
          outline: {
            name: 'on',
            params:
              pp.outline.name === 'on'
                ? pp.outline.params
                : {
                    width: 0.001,
                    color: Color(0x000000),
                    depthGap: 0.015,
                    includeTransparent: true,
                  },
          },
          occlusion: {
            name: 'on',
            params:
              pp.occlusion.name === 'on'
                ? pp.occlusion.params
                : {
                    multiScale: { name: 'off', params: {} },
                    distance: 32,
                    bias: 0.8,
                    blurReach: 0.0065,
                    blurDepthBias: 0.5,
                    samples: 32,
                    resolutionScale: 1,
                    color: Color(0x000000),
                    transparentThreshold: 0.4,
                  },
          },
          shadow: { name: 'off', params: {} },
        },
      });
    }
  }
}
