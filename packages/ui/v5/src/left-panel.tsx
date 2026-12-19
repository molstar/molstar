/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type * as React from 'react';
import { throttleTime } from 'rxjs';
import { Canvas3DContext, type Canvas3DParams, getCanvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import { canvasSettingsKey, limitCanvasSettings } from './viewport/canvas-features.js';
import { PluginCommands } from '@molstar/engine/commands';
import type { LeftPanelTabName } from '@molstar/engine/layout';
import { StateTransform } from '@molstar/core/state';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { PluginUIComponent } from '@molstar/plugin-ui-v5/base';
import { IconButton, SectionHeader } from '@molstar/plugin-ui-v5/controls/common';
import {
  AccountTreeOutlinedSvg,
  DeleteOutlinedSvg,
  HelpOutlineSvg,
  HomeOutlinedSvg,
  SaveOutlinedSvg,
  TuneSvg,
} from '@molstar/plugin-ui-v5/controls/icons';
import { ParameterControls } from '@molstar/plugin-ui-v5/controls/parameters';
import { StateObjectActions } from '@molstar/plugin-ui-v5/state/actions';
import { RemoteStateSnapshots, StateSnapshots } from '@molstar/plugin-ui-v5/state/snapshots';
import { StateTree } from '@molstar/plugin-ui-v5/state/tree';
import { HelpContent } from '@molstar/plugin-ui-v5/viewport/help';

export class CustomImportControls extends PluginUIComponent<{ initiallyCollapsed?: boolean }> {
  componentDidMount() {
    this.subscribe(this.plugin.state.behaviors.events.changed, () => this.forceUpdate());
  }

  render() {
    const controls: JSX.Element[] = [];
    this.plugin.customImportControls.forEach((Controls, key) => {
      controls.push(<Controls initiallyCollapsed={this.props.initiallyCollapsed} key={key} />);
    });
    return controls.length > 0 ? <>{controls}</> : null;
  }
}

export class LeftPanelControls extends PluginUIComponent<{}, { tab: LeftPanelTabName }> {
  state = { tab: this.plugin.behaviors.layout.leftPanelTabName.value };

  componentDidMount() {
    this.subscribe(this.plugin.behaviors.layout.leftPanelTabName, (tab) => {
      if (this.state.tab !== tab) this.setState({ tab });
      if (tab === 'none' && this.plugin.layout.state.regionState.left !== 'collapsed') {
        PluginCommands.Layout.Update(this.plugin, {
          state: { regionState: { ...this.plugin.layout.state.regionState, left: 'collapsed' } },
        });
      }
    });

    this.subscribe(this.plugin.state.data.events.changed, ({ state }) => {
      if (this.state.tab !== 'data') return;
      if (state.cells.size === 1) this.set('root');
    });
  }

  set = (tab: LeftPanelTabName) => {
    if (this.state.tab === tab) {
      this.setState({ tab: 'none' }, () => this.plugin.behaviors.layout.leftPanelTabName.next('none'));
      PluginCommands.Layout.Update(this.plugin, {
        state: { regionState: { ...this.plugin.layout.state.regionState, left: 'collapsed' } },
      });
      return;
    }

    this.setState({ tab }, () => this.plugin.behaviors.layout.leftPanelTabName.next(tab));
    if (this.plugin.layout.state.regionState.left !== 'full') {
      PluginCommands.Layout.Update(this.plugin, {
        state: { regionState: { ...this.plugin.layout.state.regionState, left: 'full' } },
      });
    }
  };

  tabs: { [K in LeftPanelTabName]: JSX.Element } = {
    none: <></>,
    root: (
      <>
        <SectionHeader icon={HomeOutlinedSvg} title="Home" />
        <StateObjectActions
          state={this.plugin.state.data}
          nodeRef={StateTransform.RootRef}
          hideHeader={true}
          initiallyCollapsed={true}
          alwaysExpandFirst={true}
        />
        <CustomImportControls />
        {this.plugin.spec.components?.remoteState !== 'none' && <RemoteStateSnapshots listOnly />}
      </>
    ),
    data: (
      <>
        <SectionHeader
          icon={AccountTreeOutlinedSvg}
          title={
            <>
              <RemoveAllButton /> State Tree
            </>
          }
        />
        <StateTree state={this.plugin.state.data} />
      </>
    ),
    states: <StateSnapshots />,
    settings: (
      <>
        <SectionHeader icon={TuneSvg} title="Plugin Settings" />
        <FullSettings />
      </>
    ),
    help: (
      <>
        <SectionHeader icon={HelpOutlineSvg} title="Help" />
        <HelpContent />
      </>
    ),
  };

  render() {
    const tab = this.state.tab;

    return (
      <div className="msp-left-panel-controls">
        <div className="msp-left-panel-controls-buttons">
          <IconButton
            svg={HomeOutlinedSvg}
            toggleState={tab === 'root'}
            transparent
            onClick={() => this.set('root')}
            title="Home"
          />
          <DataIcon set={this.set} />
          <IconButton
            svg={SaveOutlinedSvg}
            toggleState={tab === 'states'}
            transparent
            onClick={() => this.set('states')}
            title="Plugin State"
          />
          <IconButton
            svg={HelpOutlineSvg}
            toggleState={tab === 'help'}
            transparent
            onClick={() => this.set('help')}
            title="Help"
          />
          <div className="msp-left-panel-controls-buttons-bottom">
            <IconButton
              svg={TuneSvg}
              toggleState={tab === 'settings'}
              transparent
              onClick={() => this.set('settings')}
              title="Settings"
            />
          </div>
        </div>
        <div className="msp-scrollable-container">{this.tabs[tab]}</div>
      </div>
    );
  }
}

class DataIcon extends PluginUIComponent<{ set: (tab: LeftPanelTabName) => void }, { changed: boolean }> {
  state = { changed: false };

  get tab() {
    return this.plugin.behaviors.layout.leftPanelTabName.value;
  }

  componentDidMount() {
    this.subscribe(this.plugin.behaviors.layout.leftPanelTabName, (tab) => {
      if (this.tab === 'data') this.setState({ changed: false });
      else this.forceUpdate();
    });

    this.subscribe(this.plugin.state.data.events.changed, (state) => {
      if (this.tab !== 'data') this.setState({ changed: true });
    });
  }

  render() {
    return (
      <IconButton
        svg={AccountTreeOutlinedSvg}
        toggleState={this.tab === 'data'}
        transparent
        onClick={() => this.props.set('data')}
        title="State Tree"
        style={{ position: 'relative' }}
        extraContent={this.state.changed ? <div className="msp-left-panel-controls-button-data-dirty" /> : void 0}
      />
    );
  }
}

class FullSettings extends PluginUIComponent {
  /**
   * the canvas params of the effects listed (`getCanvas3DParams`), the passes not composed hidden and what the device
   * can't draw disabled (`limitCanvasSettings`), made again when the list, the passes or the backend change
   */
  private params: { key: string; params: typeof Canvas3DParams } | undefined;

  private getParams() {
    const effects = this.plugin.canvas3dEffects;
    const key = `${effects.version}|${canvasSettingsKey(this.plugin)}`;
    if (this.params?.key !== key) {
      const params = getCanvas3DParams(effects);
      limitCanvasSettings(this.plugin, [
        params as unknown as Record<string, PD.Any>,
        params.postprocessing.params as unknown as Record<string, PD.Any>,
      ]);
      this.params = { key, params };
    }
    return this.params.params;
  }

  private setSettings = (p: { param: PD.Base<any>; name: string; value: any }) => {
    PluginCommands.Canvas3D.SetSettings(this.plugin, { settings: { [p.name]: p.value } });
  };

  private setCanvas3DContextProps = (p: { param: PD.Base<any>; name: string; value: any }) => {
    this.plugin.setCanvas3DContextProps({ [p.name]: p.value });
  };

  componentDidMount() {
    this.subscribe(this.plugin.events.canvas3d.settingsUpdated, () => this.forceUpdate());
    this.subscribe(this.plugin.layout.events.updated, () => this.forceUpdate());

    if (this.plugin.canvas3d) {
      this.subscribe(
        this.plugin.canvas3d.camera.stateChanged.pipe(throttleTime(500, undefined, { leading: true, trailing: true })),
        (state) => {
          if (state.radiusMax !== undefined || state.radius !== undefined) {
            this.forceUpdate();
          }
        },
      );
    }
  }

  render() {
    return (
      <>
        {this.plugin.canvas3d && this.plugin.canvas3dContext && (
          <>
            <SectionHeader title="Viewport" />
            <ParameterControls
              params={this.getParams()}
              values={this.plugin.canvas3d.props}
              onChange={this.setSettings}
            />
            <ParameterControls
              params={Canvas3DContext.Params}
              values={this.plugin.canvas3dContext.props}
              onChange={this.setCanvas3DContextProps}
            />
          </>
        )}
        <SectionHeader title="Behavior" />
        <StateTree state={this.plugin.state.behaviors} />
      </>
    );
  }
}

class RemoveAllButton extends PluginUIComponent<{}> {
  componentDidMount() {
    this.subscribe(this.plugin.state.events.cell.created, (e) => {
      if (e.cell.transform.parent === StateTransform.RootRef) this.forceUpdate();
    });

    this.subscribe(this.plugin.state.events.cell.removed, (e) => {
      if (e.parent === StateTransform.RootRef) this.forceUpdate();
    });
  }

  remove = (e: React.MouseEvent<HTMLElement>) => {
    e.preventDefault();
    PluginCommands.State.RemoveObject(this.plugin, { state: this.plugin.state.data, ref: StateTransform.RootRef });
  };

  render() {
    const count = this.plugin.state.data.tree.children.get(StateTransform.RootRef).size;
    if (count === 0) return null;
    return (
      <IconButton
        svg={DeleteOutlinedSvg}
        onClick={this.remove}
        title={'Remove All'}
        style={{ display: 'inline-block' }}
        small
        className="msp-no-hover-outline"
        transparent
      />
    );
  }
}
