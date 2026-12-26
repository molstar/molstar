/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Compiled, not run (`tsconfig.json`'s `files`): the parts a spec may name (viewer › Composition, Parts have ids).

import type { StructPlugin } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import type { StructCanvas } from '@molstar/struct-viewer/canvas';
import type {
  PanelSectionPart,
  RailTabPart,
  StructPanelContext,
  StructPartId,
  StructParts,
  StructPieceId,
  StructViewContext,
  StructViewerSpec,
} from '@molstar/struct-viewer';
import type { StructUi, StructUiSpec } from '@molstar/struct-viewer/ui';
import { domView } from '@molstar/ui/dom';

declare module '@molstar/struct-viewer' {
  interface StructParts {
    'probe.tab.one': RailTabPart;
  }
}

/** Every built-in part's place, by its type in `StructParts`: a part of one and not the other fails here or its test. */
export const BuiltInPlaces: {
  readonly [K in Exclude<StructPartId, `probe.${string}` | StructPieceId>]: StructParts[K]['place'];
} = {
  'core.tab.home': 'rail-tab',
  'core.tab.scene': 'rail-tab',
  'core.tab.selection': 'rail-tab',
  'core.tab.snapshots': 'rail-tab',
  'core.tab.export': 'rail-tab',
  'core.tab.history': 'rail-tab',
  'core.tab.settings': 'rail-tab',
  'core.tab.help': 'rail-tab',
  'core.card.story': 'card',
  'core.top.sequence': 'stage-top',
  'core.toolbar.stop': 'canvas-toolbar',
  'core.toolbar.clear-focus': 'canvas-toolbar',
  'core.toolbar.interact': 'canvas-toolbar',
  'core.toolbar.spin': 'canvas-toolbar',
  'core.toolbar.mode': 'canvas-toolbar',
  'core.toolbar.measure': 'canvas-toolbar',
  'core.toolbar.illumination': 'canvas-toolbar',
  'core.toolbar.xr': 'canvas-toolbar',
  'core.toolbar.camera': 'canvas-toolbar',
  'core.toolbar.expand': 'canvas-toolbar',
  'core.toolbar.canvas': 'canvas-toolbar',
  'core.toolbar.export': 'canvas-toolbar',
  'core.toolbar.sequence': 'canvas-toolbar',
  'core.toolbar.fullscreen': 'canvas-toolbar',
  'core.toolbar.show-controls': 'canvas-toolbar',
  'core.toolbar.controls': 'canvas-toolbar',
  'core.rail.commands': 'rail-item',
  'core.rail.theme': 'rail-item',
  'core.other.unit-cell': 'scene-other-row',
};

/** A command whose every argument is optional is run by its id (plugin › Commands, Typed). */
export const runs = [
  (p: StructPlugin) => p.commands.run('camera.reset'),
  (p: StructPlugin) => p.api.camera.reset(),
  (c: StructCanvas) => c.plugin.commands.run('camera.reset'),
  // @ts-expect-error its `node` is not optional
  (p: StructPlugin) => p.commands.run('scene.set-visibility'),
];

export const specs: StructViewerSpec[] = [
  // an extension's id compiles once it added it
  { overrides: { 'core.tab.export': null, 'core.toolbar.camera': { label: 'Fit' }, 'probe.tab.one': null } },
  // the pieces: an action, one of the frame's given its own model, a section ordered, the inspector's form
  {
    overrides: {
      'core.node.focus': { label: 'Zoom', run: (on) => void on.run('camera.frame', { target: on.target }) },
      'core.frame.scale': { view: { mount: (_el, ctx) => ctx.model.perPixel.listen(() => {}) } },
      'core.selection-section.move': { order: 5 },
      'core.inspector.form': { kinds: ['structure'], view: { mount: (_el, ctx) => () => ctx.model.edit('a', 1) } },
    },
  },
  // a `when` said once; a view of the page's own has no registries of the viewer's
  { overrides: { 'core.node.focus': { when: false }, 'core.tab.scene': { when: true } } },
  {
    overrides: {
      // @ts-expect-error the places are the viewer's own
      'core.tab.scene': { view: { mount: (_el, ctx) => void ctx.viewer.places } },
    },
  },
  // @ts-expect-error an open waits for its answer
  { overrides: { 'core.frame.hosts-prompt': null } },
  // @ts-expect-error a section is not replaced
  { overrides: { 'core.selection-section.move': { view: { mount: () => () => {} } } } },
  // @ts-expect-error a piece is no neighbor
  { add: [{ place: 'editor', id: 'x', key: { type: 'x' }, editor: () => null, after: 'core.node.focus' }] },
  // @ts-expect-error no such part
  { overrides: { 'core.tab.exprot': null } },
  // @ts-expect-error no such field
  { overrides: { 'core.tab.scene': { lable: 'x' } } },
  // @ts-expect-error not a tab's
  { overrides: { 'core.tab.scene': { group: 'x' } } },
];

/** An Export section's view needs no more than a panel alone has; one that asks for the viewer's own does not compile. */
export const PanelSections: readonly PanelSectionPart[] = [
  {
    place: 'export-section',
    id: 'a',
    label: 'A',
    view: { mount: (_el, ctx) => () => ctx.viewer.status.post('Done') },
  },
  {
    place: 'export-section',
    id: 'b',
    label: 'B',
    view: domView<StructPanelContext>(() => null),
  },
  {
    place: 'export-output',
    id: 'c',
    label: 'C',
    // @ts-expect-error `controls` are a viewer's
    view: domView<StructViewContext>(() => null),
  },
  { place: 'selection-section', id: 'd', label: 'D', view: domView<StructPanelContext>(() => null) },
  {
    place: 'inspector-section',
    id: 'e',
    label: 'E',
    // @ts-expect-error `controls` are a viewer's
    view: domView<StructViewContext>(() => null),
  },
];

/** The parts of Scene's rows ask no more than a panel alone has either. */
export const SceneParts: StructViewerSpec['places'] = [
  {
    place: 'scene-row-part',
    id: 'f',
    label: 'F',
    // @ts-expect-error `badge` is a viewer's
    view: domView<StructViewContext>(({ ctx }) => ctx.viewer.badge ?? null),
  },
  {
    place: 'scene-other-row',
    id: 'g',
    label: 'G',
    view: { mount: (_el, ctx) => () => ctx.edit('x', { structure: ctx.structure }) },
  },
];

/** What a panel alone takes: the same, in a viewer's spec too. */
export const PanelSpec: StructUiSpec = {
  add: [
    { place: 'export-section', id: 'a', label: 'A', view: domView<StructPanelContext>(() => null) },
    { place: 'selection-section', id: 'b', label: 'B', view: { mount: (_el, ctx) => () => ctx.viewer.run('x') } },
  ],
  overrides: {
    'core.export-section.camera': { order: 1 },
    'core.selection-section.move': null,
    'core.selection.hide': { label: 'Out of sight' },
  },
  selection: { oneOpen: false },
};
export const InAViewer: StructViewerSpec = { add: PanelSections };
export const NotAPanels: StructUiSpec = {
  // @ts-expect-error a tab is no part of a panel alone
  overrides: { 'core.tab.home': null },
};
/** Scene's places take a page's parts; the shell's and the stage's do not compile. */
export const InScene: StructUiSpec = {
  busy: { showAfterMs: 100 },
  add: [{ place: 'inspector-section', id: 'a', label: 'A', view: domView<StructPanelContext>(() => null) }],
};
export const NoRailTab: StructUiSpec = {
  // @ts-expect-error a tab is the viewer's
  add: [{ place: 'rail-tab', id: 'a', label: 'A', icon: 'box', view: domView<StructPanelContext>(() => null) }],
};
export const mounts = [
  (ui: StructUi, el: HTMLElement) => ui.mount('core.tab.selection', el),
  (ui: StructUi, el: HTMLElement) => ui.mount('core.tab.scene', el),
  (ui: StructUi, el: HTMLElement) => ui.mount('core.scene.inspector', el),
];
