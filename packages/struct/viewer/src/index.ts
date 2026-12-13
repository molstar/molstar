/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-viewer`: the default UI over `@molstar/struct-plugin` (viewer › Names): `createStructViewer` and its
// spec, the browser page's ports, the playback bar's host pieces, the theme.

export {
  type ControlsDisplay,
  type PanelState,
  panelState,
  viewerExtension,
  type ViewCommandHost,
} from './commands.js';
export { type EngineXr, type ViewerXr, withXr, XrPort } from './xr.js';
export { layoutStore, type PanePlace, PanePlaces, type PanePlacesOptions } from './layout.js';
export { loadPaneChrome, StagePanes, type StagePanesOptions } from './panes.js';
export { composePlaces, menuRows, partIdsOf, placeEntries, type ResolvedPlaces, resolvePlaces } from './places.js';
export {
  followReducedMotion,
  type PlaybackOptions,
  playbackFold,
  playbackPlace,
  StoryPlaybackBar,
  storyPlayback,
} from './playback.js';
export { backendsOf, type DomCanvasOptions, domCanvasHost } from './dom-canvas-host.js';
export { domMediaPort, domPorts, frameClock } from './ports.js';
export {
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
  type StructViewContext,
  type StructViewerCanvasSpec,
  type StructViewerExtension,
  type StructViewerLayoutSpec,
  type StructViewerSpec,
  type ToolbarPart,
  type UiTheme,
  UiThemes,
} from './spec.js';
export { bindStage, StructStage, storyBarShown, toolbarGroups } from './stage.js';
export { statusBridge } from './status.js';
export {
  forgetStoredTheme,
  keepTheme,
  nextTheme,
  pickedTheme,
  readStoredTheme,
  setTheme,
  ThemeLabels,
  ThemeStorageKey,
  type ThemeStorage,
  themeState,
  ViewerCss,
  ViewerRoot,
  writeStoredTheme,
} from './theme.js';
export { createStructViewer, type StructViewer, type StructViewerOptions } from './viewer.js';
export type { KeptItem } from './views/settings/settings-model.js';
export { CornerOverlays, cornerOverlays } from './overlays.js';
export { DefaultParts } from './views.js';
export { UnitCellRow, UnitCellRowId } from './views/scene/scene-unit-cell.js';
export { loadSequenceBand, mountSequenceBand, sequenceBandShown } from './views/sequence/sequence-band.js';
export { loadSnapshotsPanel } from './views/snapshots/snapshots-tab.js';
export { loadSelectionPanel } from './views/selection/selection-tab.js';
export {
  loadStoryCard,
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
export { CommandMenuLayer, loadCommandMenu } from './views/menu/menu-view.js';
export { DefaultMenuForms, FormColumns, ShowAsForm } from './views/menu/forms.js';
export { ColorByForm, PaletteForm } from './views/looks/forms.js';
export { CanvasCardModel, type CanvasCardSection } from './views/looks/canvas-card-model.js';
export { type StructViewerLegendsSpec, StageLooks } from './views/looks/stage-looks.js';
