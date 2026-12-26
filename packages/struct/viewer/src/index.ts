/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-viewer`: the default UI over `@molstar/struct-plugin` (viewer › Names): `createStructViewer` and its
// spec, the browser page's ports, the playback bar's host pieces, the theme.

export type { ControlsDisplay, PanelState } from './commands.js';
export { type EngineXr, type ViewerXr, withXr, XrPort } from './xr.js';
export type { When } from './guards.js';
export type { SceneNodeKind, SceneRowKind } from './scene-kinds.js';
export type { ViewerBackground } from './page-background.js';
export type {
  ActionContext,
  ActionOverride,
  BuiltInSectionPart,
  FrameContext,
  FrameModels,
  FramePart,
  InspectorFormPart,
  InspectorFormPiece,
  StructPieceId,
  StructPieces,
} from './pieces.js';
export {
  followReducedMotion,
  type PlaybackOptions,
  playbackFold,
  playbackPlace,
  StoryPlaybackBar,
  storyPlayback,
} from './playback.js';
export { type CanvasHostMaker, type DomCanvasOptions, domCanvasHost } from './dom-canvas-host.js';
export { type BrowserStorageOptions, browserStorage } from './browser-storage.js';
export { domMediaPort, domPorts, frameClock } from './ports.js';
export {
  type AddedPart,
  type MenuRowPlace,
  type CanvasOverlayPart,
  type CardPart,
  DefaultStagePaneBox,
  DefaultStructViewerSpec,
  DefaultViewerLayout,
  type HoverLabelPlace,
  type LazyStructViewerExtension,
  hoverPlacement,
  type MenuRowContext,
  type MenuRowPart,
  type OverlayCorner,
  type PlaceContribution,
  type PlaceOrder,
  type RailItemPart,
  type RailTabPart,
  type SceneOtherRowContext,
  type SceneOtherRowOn,
  type SceneOtherRowPart,
  type SceneOtherRowStub,
  type SceneRowPart,
  type ExportOutputContext,
  type SectionOn,
  type SectionPart,
  type SectionPlace,
  type StagePanePart,
  type StageTopPart,
  type StructPartId,
  type StructPartOverrides,
  type StructParts,
  type PanelSectionPart,
  type PanelSectionPlace,
  type PanelViewRenderer,
  type StructPanelContext,
  type StructUiHost,
  type StructViewContext,
  type StructViewHost,
  type StructViewerCanvasSpec,
  type StructViewerExtension,
  type StructViewerLayoutSpec,
  type StructViewerSpec,
  type ToolbarPart,
} from './spec.js';
export {
  pickedTheme,
  setTheme,
  themeState,
  ViewerCss,
  ViewerRoot,
} from './theme.js';
export { createStructViewer, type StructViewer, type StructViewerOptions } from './viewer.js';
export { CornerOverlays } from './overlays.js';
export { DefaultParts } from './views.js';
export { AnimationView } from './views/animation/animation-tab.js';
export { UnitCellRow, UnitCellRowId } from './views/scene/scene-unit-cell.js';
export { mountSequenceBand, sequenceBandShown } from './views/sequence/sequence-band.js';
export {
  openStoryOnLoad,
  StoryCardId,
  storyHeading,
  tellsAStory,
} from './views/story/story-card-view.js';
export {
  CommandMenuModel,
  DefaultMenuPlaces,
  type MenuOpened,
  type MenuOpenResult,
  type MenuPlace,
  type MenuRequest,
  type StructViewerMenuSpec,
} from './views/menu/menu-model.js';
export { CommandMenuLayer } from './views/menu/menu-view.js';
export { DefaultMenuForms, FormColumns, ShowAsForm } from './views/menu/forms.js';
export { ColorByForm, PaletteForm } from './views/looks/forms.js';
export type { StructViewerLegendsSpec } from './views/looks/legends-shown.js';
export { StageLooks } from './views/looks/stage-looks.js';
export { StructScale } from './stage-scale.js';
