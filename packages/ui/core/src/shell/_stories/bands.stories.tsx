/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story } from '../../_stories/support.js';
import { Segmented } from '../../components/segmented/segmented.js';
import { Show } from '../../dom/index.js';
import type { ContentCorner } from '../shell-types.js';
import { BandsDemo, type BandsDemoOptions } from './bands.js';

// Bands (shell §2.1, Bands): a view laid along an edge of the content, over it or pushing it, its size its content's,
// little chrome, folded into a corner stack, driving the stage's hover label; placed by a drag or Move to.

const meta: Meta = { title: 'Shell/Bands', parameters: { layout: 'fullscreen' } };
export default meta;

const bandsStory = (options: BandsDemoOptions = {}): StoryObj => ({
  render: () => story(() => <BandsDemo height="100vh" {...options} />),
});

/**
 * Edges. A Track at the top, a Scale at the bottom, a Colour bar at the right, over a scene. Try: open a band's menu (⋯
 * at its end on hover, a right-click on it, or Shift+F10 with the focus in it) and Move to another edge; the edges it
 * may not lie at are greyed with their reason (the Track reads across, the Colour bar stands upright). Hide the Scale;
 * Put back (any band's menu, or a view's) lays it at its edge again.
 */
export const Edges = bandsStory();

/**
 * Stacked. The Track and the Scale both at the top, the Track nearest the edge. Try: the Scale's menu, Nearer the edge:
 * it goes above the Track; Move it to the bottom and back: it comes last at the top again.
 */
export const Stacked = bandsStory({ setup: (s) => s.move('scale', { kind: 'band', edge: 'top' }) });

/**
 * Over or push. Over lays a band on the content (its backdrop the stage's colour at 70 %, fading past its inner edge,
 * a shape under the fade still hovered); the free rectangle (the dashed outline) is inset by it. Pushing it (its menu)
 * makes it a pane at that edge with its hairline, the scene's box shrinking.
 */
export const OverOrPush = bandsStory({ setup: (s) => s.bands.setMode('scale', 'push') });

/**
 * Fit and size. The band takes its content's height: Add a track row grows the Track, up to 0.4 of the main area, then
 * it scrolls inside. Drag its inner edge (or the arrows on it, Shift for 64 px) to set a size it keeps; double-click it
 * to fit its content again.
 */
export const FitAndSize = bandsStory();

/**
 * Little chrome and fold. No header: hover a band (or Tab into it) and its title, its menu and its fold show at its
 * end. Fold it: it takes no room, its icon button joins one stack in the corner the app picks (Folded to), over every
 * band; the app's own Fit button stacks there too.
 */
export const ChromeAndFold: StoryObj = {
  render: () =>
    story(() => {
      const corner = new State<ContentCorner>('top-right');
      return (
        <div style="display: grid; grid-template-rows: auto 1fr; height: 100vh;">
          <div style="padding: 8px;">
            <Segmented
              label="Folded to"
              options={[
                { value: 'top-right', label: 'Top right' },
                { value: 'top-left', label: 'Top left' },
                { value: 'bottom-right', label: 'Bottom right' },
                { value: 'bottom-left', label: 'Bottom left' },
              ]}
              value={corner}
            />
          </div>
          <Show when={corner}>{(c) => <BandsDemo foldTo={c} setup={(s) => s.bands.fold('track', true)} />}</Show>
        </div>
      );
    }),
};

/**
 * Hover. Move the pointer over the Track's cells: the stage's hover label says "Cell 42 · Row 1", where a shape of the
 * scene says its own name; the Scale and the Colour bar say their position and value. Leave the band: the label goes.
 */
export const Hover = bandsStory();

/**
 * By drag and Move to. The Track starts as a tab at the left. Drag it over the content: the compass shows an outer
 * guide at each edge (a band there, "Band at the top"), its left and right greyed (it reads across). Drop on one: it
 * becomes a band there. Its tab's menu, Move to, lists the same edges.
 */
export const ByDrag = bandsStory({ setup: (s) => s.move('track', { kind: 'tab', group: 'left' }) });

/**
 * Wheel. The Track is kept at one line (32 px), less than its two rows. Try: the wheel over it scrolls to the second
 * row: the view's own scroll area, with nothing to scroll, lets it through to the band's.
 */
export const Wheel = bandsStory({ setup: (s) => s.bands.setSize('track', 32) });
