/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { derive } from '@molstar/core/reactive';
import { onCleanup } from '../../../dom/index.js';
import { story } from '../../../_stories/support.js';
import { state } from '../../../state.js';
import { Button } from '../../button/button.js';
import { Popover } from '../../popover/popover.js';
import { installTooltips } from '../../tooltip/tooltip.js';
import { type ContextMenuItem, openContextMenu } from '../context-menu.js';

const meta: Meta = { title: 'Components/Context menu' };
export default meta;

const area =
  'display: grid; place-items: center; height: 240px; margin: var(--msui-space-4); border-radius: var(--msui-radius-lg); background: var(--msui-surface); color: var(--msui-text-muted);';

function Area(props: { items: (ran: (what: string) => void) => readonly ContextMenuItem[]; hint: string }) {
  const ran = state('nothing yet');
  let root!: HTMLElement;
  return (
    <div
      ref={(el: HTMLElement) => {
        root = el;
        onCleanup(installTooltips(el));
      }}
    >
      <div
        style={area}
        onContextMenu={(e: MouseEvent) => {
          e.preventDefault();
          openContextMenu(
            root,
            { x: e.clientX, y: e.clientY },
            props.items((what) => ran.set(what)),
          );
        }}
      >
        {props.hint}
      </div>
      <p style="margin: 0 var(--msui-space-4); color: var(--msui-text-muted);">ran: {ran}</p>
    </div>
  );
}

/**
 * A right-click opens it at the pointer (flipped at the window's edges). Rows are list rows: an icon slot on the inset
 * (kept empty for an item without an icon), the label after it, the key ending on the inner padding. A disabled item
 * shows why in its tooltip; the arrows skip it.
 */
export const WithIcons: StoryObj = {
  render: () =>
    story(() => (
      <Area
        hint="Right-click here"
        items={(ran) => [
          { id: 'focus', label: 'Focus', icon: 'scan', shortcut: 'F', run: () => ran('Focus') },
          { id: 'hide', label: 'Hide', icon: 'eye-off', shortcut: 'H', run: () => ran('Hide') },
          { id: 'snapshot', label: 'Take a snapshot', icon: 'camera', run: () => ran('Snapshot') },
          { id: 'measure', label: 'Measure', run: () => ran('Measure') },
          {
            id: 'units',
            label: 'Units',
            hint: 'As the file says, else the ones the scale bar shows (a long value wraps)',
            run: () => ran('Units'),
          },
          { id: 'remove', label: 'Remove', icon: 'trash-2', disabled: 'Nothing selected', run: () => ran('Remove') },
        ]}
      />
    )),
};

/** Without icons: no slot, the labels on the inset. */
export const Plain: StoryObj = {
  render: () =>
    story(() => (
      <Area
        hint="Right-click here"
        items={(ran) => [
          { id: 'copy', label: 'Copy', shortcut: '⌘C', run: () => ran('Copy') },
          { id: 'paste', label: 'Paste', shortcut: '⌘V', run: () => ran('Paste') },
          { id: 'select-all', label: 'Select all', shortcut: '⌘A', run: () => ran('Select all') },
        ]}
      />
    )),
};

/**
 * A submenu built when it opens (context-menu §2): "Open recent" gives its rows as a function, called each time the
 * submenu opens (its arrow drawn without calling it); the count says how many times it was built.
 */
export const SubmenuBuiltWhenItOpens: StoryObj = {
  render: () =>
    story(() => {
      let built = 0;
      return (
        <Area
          hint="Right-click here, then open Open recent"
          items={(ran) => [
            { id: 'new', label: 'New', run: () => ran('New') },
            {
              id: 'recent',
              label: 'Open recent',
              run: () => {},
              items: () => {
                built++;
                return ['alpha', 'beta', 'gamma'].map((name) => ({
                  id: name,
                  label: `${name} (built ${built}×)`,
                  run: () => ran(name),
                }));
              },
            },
          ]}
        />
      );
    }),
};

/**
 * Menus under a scaled root (styles §10): the root below is shown at 60% by a transform (an app fitted to a frame). A
 * right-click opens a menu with a flyout, and the button a popover, each on its anchor at the root's size.
 */
export const UnderAScaledRoot: StoryObj = {
  render: () =>
    story(() => {
      const open = state(false);
      let anchor!: HTMLElement;
      let root!: HTMLElement;
      return (
        <div style="height: 320px; margin: var(--msui-space-4);">
          <div
            class="msui-root"
            style="width: 600px; transform: scale(0.6); transform-origin: 0 0; border-radius: var(--msui-radius-lg); background: var(--msui-surface);"
            ref={(el: HTMLElement) => {
              root = el;
              onCleanup(installTooltips(el));
            }}
          >
            <div
              style={area}
              onContextMenu={(e: MouseEvent) => {
                e.preventDefault();
                openContextMenu(root, { x: e.clientX, y: e.clientY }, [
                  { id: 'focus', label: 'Focus', icon: 'scan', run: () => {} },
                  {
                    id: 'more',
                    label: 'More',
                    items: [
                      { id: 'a', label: 'Snapshot', run: () => {} },
                      { id: 'b', label: 'Measure', run: () => {} },
                    ],
                    run: () => {},
                  },
                ]);
              }}
            >
              Right-click here
            </div>
            <div style="padding: var(--msui-space-3);">
              <Button
                onClick={(e) => {
                  anchor = e.currentTarget as HTMLElement;
                  open.set(!open.value);
                }}
                title="Settings"
              >
                Settings
              </Button>
              {derive(open, (o) =>
                o ? (
                  <Popover anchor={anchor} onClose={() => open.set(false)} title="Settings" column={null}>
                    <p style="margin: 0;">At the root's size.</p>
                  </Popover>
                ) : null,
              )}
            </div>
          </div>
        </div>
      );
    }),
};
