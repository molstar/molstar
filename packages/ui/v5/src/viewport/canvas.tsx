/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import * as React from 'react';
import { PluginUIComponent } from '@molstar/plugin-ui-v5/base';

interface ViewportCanvasState {
  noWebGl: boolean;
  showLogo: boolean;
}

export interface ViewportCanvasParams {
  logo?: React.FC;
  noWebGl?: React.FC;

  parentClassName?: string;
  parentStyle?: React.CSSProperties;
  // NOTE: hostClassName/hostStyle no longer in use
  // TODO: remove in 4.0
  hostClassName?: string;
  hostStyle?: React.CSSProperties;
}

export class ViewportCanvas extends PluginUIComponent<ViewportCanvasParams, ViewportCanvasState> {
  private container = React.createRef<HTMLDivElement>();
  private mounted = false;

  state: ViewportCanvasState = {
    noWebGl: false,
    showLogo: true,
  };

  private handleLogo = () => {
    this.setState({ showLogo: !this.plugin.canvas3d?.reprCount.value });
  };

  private async applyMount() {
    try {
      const success = await this.plugin.mountAsync(this.container.current!);
      if (!this.mounted) return;
      if (!success) this.setState({ noWebGl: true });
      // The classic UI shows a transparent background as a checkerboard.
      else this.plugin.setCanvas3DProps({ checkeredTransparentBackground: true });

      this.handleLogo();
      this.subscribe(this.plugin.canvas3d!.reprCount, this.handleLogo);
    } catch (err) {
      console.error(err);
      this.setState({ noWebGl: true });
    }
  }

  componentDidMount() {
    this.mounted = true;

    if (!this.container.current) {
      this.setState({ noWebGl: true });
      return;
    }

    this.applyMount();
  }

  componentWillUnmount() {
    this.mounted = false;

    super.componentWillUnmount();
    this.plugin.unmount();
  }

  renderMissing() {
    if (this.props.noWebGl) {
      const C = this.props.noWebGl;
      return <C />;
    }

    return (
      <div className="msp-no-webgl">
        <div>
          <p>
            <b>WebGL does not seem to be available.</b>
          </p>
          <p>
            This can be caused by an outdated browser, graphics card driver issue, or bad weather. Sometimes, just
            restarting the browser helps. Also, make sure hardware acceleration is enabled in your browser.
          </p>
          <p>
            For a list of supported browsers, refer to{' '}
            <a href="http://caniuse.com/#feat=webgl" target="_blank">
              http://caniuse.com/#feat=webgl
            </a>
            .
          </p>
        </div>
      </div>
    );
  }

  render() {
    if (this.state.noWebGl) return this.renderMissing();

    const Logo = this.props.logo;

    return (
      <div className={this.props.parentClassName || 'msp-viewport'} style={this.props.parentStyle} ref={this.container}>
        {this.state.showLogo && Logo && <Logo />}
      </div>
    );
  }
}
