/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Refusal } from './move-rules.js';
import type { Home, Side } from './layout-types.js';

/**
 * Every word the shell shows or says (shell §6): its chrome, its menus, its commands. Strings, or functions for the
 * parametrized ones (a view's title in them). The app passes its own (`ShellOptions.labels`), merged once in the
 * model (`shell.labels`), so the view, the menus and the commands read the same words, headless too.
 */
export interface ShellLabels {
  /** The shell's root: its default name, and what it is (`aria-roledescription`). */
  readonly workspace: string;
  readonly workspaceRole: string;
  readonly mainArea: string;
  /** The app's content as a pane, when it gave itself no title. */
  readonly mainTitle: string;
  /** A splitter. */
  readonly resize: string;
  /** The rail (a `nav`). */
  readonly rail: string;
  /** The rail's lists of views (its head, its strip, its foot: tab lists). */
  readonly railViews: string;
  /** The rail's groups of tools (the app's rail items, by group; its foot's; its corner's). */
  readonly railTools: string;
  readonly more: string;
  /** The rail's Hide button (its tip says what it hides: the rail and its views), and the button that shows it again. */
  readonly hideViews: string;
  readonly showViews: string;
  /** A window none of whose views shows. */
  readonly window: string;
  /** The busy overlay's button. */
  readonly cancel: string;
  /** The compact layout's bar. */
  readonly compactBar: string;
  /** The file drop's overlay (`ShellView`'s `dropFormats` goes under it). */
  readonly dropFiles: string;
  /** Folds (shell §3.3): the left edge's toolbar, a header's fold button, ⋯'s Fold row. */
  readonly foldedViews: string;
  readonly foldGroup: (title: string) => string;
  readonly unfoldGroup: (title: string) => string;
  readonly fold: string;
  /** A view and its badge's count, read together (shell §2, badges: "Issues, 3"). */
  readonly badged: (title: string, count: number) => string;
  /** A view changed out of sight, read with its name (shell §3.2, `markChanged`: "Notes, changed"). */
  readonly changed: (name: string) => string;
  /** A frame's ✕ and its ⋯ button. */
  readonly close: (title: string) => string;
  /** A lazy view that could not load (`lazyView`): one line naming what, with a button to try again. */
  readonly loadFailed: (what: string) => string;
  readonly retry: string;
  /** The same where the page was updated since it was opened: no retry brings it, a reload does. */
  readonly pageUpdated: (what: string) => string;
  readonly reload: string;
  readonly layoutMenu: (title: string) => string;
  /** A card's Back, named by the card it returns to (shell §3.6). */
  readonly back: (title: string) => string;
  /** The `view.back` command, and why it cannot run. */
  readonly backTitle: string;
  readonly noBack: string;
  /** Why fullscreen cannot be asked for (`fullscreenAvailable`): headless, no API, not allowed by the page. */
  readonly fullscreenUnavailable: string;
  readonly fullscreenNoApi: string;
  readonly fullscreenNotAllowed: string;
  // The menus (`viewMenu`, `paneMenu`, `railMenu`)
  readonly dock: string;
  readonly moveWithKeyboard: string;
  readonly resizeWithKeyboard: string;
  /** The hint a window shows while it moves or resizes by keys (shell §3.4): the keys, and how it ends. */
  readonly adjustHint: (how: 'move' | 'resize') => string;
  readonly resetPosition: string;
  readonly float: string;
  readonly splitBelow: string;
  readonly splitRight: string;
  readonly moveUp: string;
  readonly moveDown: string;
  readonly dockRight: string;
  /** Into an open window, named by its view's title. */
  readonly moveToWindow: (title: string) => string;
  readonly hide: string;
  /** ⋯'s close row (docking L2: hidden in place), and a hidden view's row back (shell §3.2, Put back). */
  readonly removeFromLayout: string;
  readonly putBack: (title: string) => string;
  /** What the polite status says when the person hides a view: its way back, the Put back button when no frame shows (`alone`). */
  readonly hiddenMessage: (title: string, alone: boolean) => string;
  /** The row (and the control, where no frame shows) that lists every hidden view's Put back (shell §3.1). */
  readonly putBackMenu: string;
  readonly hideRail: string;
  readonly resetLayout: string;
  /** The layout rows (shell D2, D11): Reset location, and Layouts › (the app's named layouts). */
  readonly resetLocation: string;
  readonly layoutsMenu: string;
  /** Move to › (docking L5): its row, a group's splits (`Beside Notes ›`, `Out of its group ›`), the content's sides. */
  readonly moveTo: string;
  readonly moveBeside: (title: string) => string;
  readonly moveOutOfGroup: string;
  readonly moveBesideContent: string;
  /**
   * The placements on the stage (shell §2.1, Placements): a row each (Move to, `view.place`, a view's toolbar item), a
   * side a view does not take, the command and what it says.
   */
  readonly placeReplace: string;
  readonly placeBeside: (side: Side) => string;
  readonly placeOver: string;
  readonly placeOff: string;
  readonly notAtSide: (title: string, side: Side) => string;
  /**
   * A band (shell §2.1, Bands): its row ("Band at the top": Move to, `view.place`, the drag's guide), an edge a view
   * does not take, its menu (Over the content or Pushing it, Move to another edge, Nearer the edge), its fold's button
   * ("Fold Track", "Unfold Track") and its edge's resize bar.
   */
  readonly placeBand: (edge: Side) => string;
  readonly notAtEdge: (title: string, edge: Side) => string;
  readonly bandOver: string;
  readonly bandPush: string;
  readonly bandEdge: (edge: Side) => string;
  readonly bandNearer: string;
  readonly foldBand: (title: string) => string;
  readonly unfoldBand: (title: string) => string;
  readonly resizeBand: (title: string) => string;
  readonly placeViewTitle: string;
  readonly placedMessage: (title: string, where: string) => string;
  /** `view.move`: its title, its param's label, why it cannot run or did not. */
  readonly moveViewTitle: string;
  readonly noSuchPlace: string;
  readonly maximize: string;
  readonly showEveryPane: string;
  readonly arrangeGrid: string;
  readonly closePane: string;
  /** Why a move is refused (`Refusal`, docking L1): a place the view may not take, a join, the layout fixed. */
  readonly cannotMove: (title: string) => string;
  readonly standsAlone: (title: string) => string;
  readonly layoutLocked: string;
  /** What an app is without (shell §2.2), said to who asked for it: a part's id. */
  readonly noPart: (part: string) => string;
  /** Why the person's close is refused (`ShellViewDef.removable: false`). */
  readonly cannotRemove: (title: string) => string;
  // The commands (`shellCommands`): titles, then what they say back
  /** Their category (default; `shellCommands`' own argument replaces it). */
  readonly commandCategory: string;
  readonly expandTitle: string;
  readonly expandedMessage: string;
  readonly notExpandedMessage: string;
  readonly fullscreenTitle: string;
  readonly toggleRailTitle: string;
  readonly viewsShownMessage: string;
  readonly viewsHiddenMessage: string;
  readonly maximizePaneTitle: string;
  /** A pane's label's button (`PaneLabel`): its menu, what the pane shows and the pane's rows. */
  readonly paneOptions: string;
  readonly maximizedMessage: string;
  readonly allPanesMessage: string;
  readonly onePane: string;
  readonly gridTitle: string;
  readonly gridMessage: string;
  readonly closePaneTitle: string;
  readonly nothingToClose: string;
  readonly paneClosedMessage: string;
  readonly resetLayoutTitle: string;
  readonly layoutResetMessage: string;
  /** `view.show` (a hidden view put back, a view shown by its ref): its title, why it cannot run. */
  readonly showViewTitle: string;
  /** Resets (shell §2, Persistence): `view.reset-location`, `view.layouts`, and why a run changes nothing. */
  readonly resetLocationTitle: string;
  readonly locationResetMessage: (title: string) => string;
  /** A view already at its place in the default layout (its row greyed with it). */
  readonly atHome: (title: string) => string;
  readonly noSuchView: string;
  readonly layoutsTitle: string;
  readonly layoutAppliedMessage: (label: string) => string;
  readonly noSuchLayout: string;
  /** A reset or a layout that would leave the layout as it is. */
  readonly layoutUnchanged: string;
  /** `view.undo-layout` (docking L2, Undo): its title, what it says back, why it cannot run. */
  readonly undoLayout: string;
  readonly layoutUndoneMessage: string;
  readonly nothingToUndo: string;
  // The drag (shell §3.10): what each target makes, in words (its preview's pill, Move to's rows), and what a drop says
  /** A new group beside a group: "Split left of Notes", "Split right of Notes", "Above Notes", "Below Notes". */
  readonly dockSplit: (title: string, side: Side) => string;
  /** Into a group's tabs: at the end ("Join Outline"), or before one of them. */
  readonly dockJoin: (title: string) => string;
  readonly dockJoinBefore: (title: string, before: string) => string;
  /** Into the rail's group: at its end, or before one of its views (named by the rail: its column may be folded). */
  readonly dockRail: string;
  readonly dockRailBefore: (before: string) => string;
  /**
   * Onto the shell's edge: a new column there (none yet), a new group in the column or the bottom that is there
   * (`made`), or into the bottom's one group (`joins`).
   */
  readonly dockEdge: (home: Home, made: boolean, joins?: boolean) => string;
  /** Beside the main area's content, on a side. */
  readonly dockContent: (side: Side) => string;
  /** A window (a drop on the content's centre, or outside every target). */
  readonly dockWindow: string;
  /** A group dragged by its header: its open view and how many more. */
  readonly dockGroup: (title: string, more: number) => string;
  /** Why a group offers no split: under its least size. */
  readonly dockTooSmall: (title: string) => string;
  /** A drop (polite): where the view went, in the target's words. */
  readonly moved: (title: string, where: string) => string;
  /** A window's header drag that docked nothing: the window moved. */
  readonly windowMoved: (title: string) => string;
  readonly moveCancelled: string;
  /** A drop on a place that is gone (the layout changed under it). */
  readonly dockNowhere: string;
  /** Why a place is refused with no rule behind it: the view is there already; a split that would leave the edge. */
  readonly dockUnchanged: (title: string) => string;
  readonly dockNoSplit: string;
  /** A grid given views its shape does not take (`ShellModel.grid`): how many it takes. */
  readonly gridViews: (shape: string, views: number) => string;
  // a band's header (shell §2.1, A band's header)
  /** A band header's menu of its edge's bands ("Bands at the top"). */
  readonly bandsAt: (edge: Side) => string;
}

/** The shell's words in English (shell §6). */
/** A part in words (shell §2.2), where its id is not one. */
const PartWords: Readonly<Record<string, string>> = {
  layers: 'cards',
  placements: 'places for a view over its main area',
  compact: 'compact mode',
};

export const DefaultShellLabels: ShellLabels = {
  workspace: 'Workspace',
  workspaceRole: 'workspace',
  mainArea: 'Main area',
  mainTitle: 'Main',
  resize: 'Resize',
  rail: 'Views and tools',
  railViews: 'Views',
  railTools: 'Tools',
  more: 'More',
  hideViews: 'Hide the rail and the views beside it',
  showViews: 'Show controls',
  window: 'Window',
  cancel: 'Cancel',
  compactBar: 'Views',
  dropFiles: 'Drop files to open them',
  foldedViews: 'Folded views',
  foldGroup: (title) => `Fold ${title}`,
  unfoldGroup: (title) => `Unfold ${title}`,
  fold: 'Fold',
  badged: (title, count) => `${title}, ${count}`,
  changed: (name) => `${name}, changed`,
  close: (title) => `Close ${title}`,
  loadFailed: (what) => `${what} could not load`,
  retry: 'Retry',
  pageUpdated: (what) => `${what} could not load: the page was updated since it was opened`,
  reload: 'Reload',
  layoutMenu: (title) => `${title}: layout`,
  back: (title) => `Back to ${title}`,
  backTitle: 'Back to the card it came from',
  noBack: 'This card was not opened from another',
  fullscreenUnavailable: 'Fullscreen is not available here',
  fullscreenNoApi: 'This browser has no fullscreen',
  fullscreenNotAllowed: 'Fullscreen is not allowed here (the page embedding this does not allow it)',
  dock: 'Dock',
  moveWithKeyboard: 'Move with the keyboard',
  resizeWithKeyboard: 'Resize with the keyboard',
  adjustHint: (how) => `Arrow keys ${how} the window, Shift for larger steps, Enter to finish`,
  resetPosition: 'Reset position',
  float: 'Float',
  splitBelow: 'Split below',
  splitRight: 'Split right',
  moveUp: 'Move up',
  moveDown: 'Move down',
  dockRight: 'Dock right',
  moveToWindow: (title) => `Move to the ${title} window`,
  hide: 'Hide',
  removeFromLayout: 'Remove from layout',
  putBack: (title) => `Put back ${title}`,
  hiddenMessage: (title, alone) => `${title} hidden. Put back from ${alone ? 'the eye button' : '⋯'}`,
  putBackMenu: 'Put back',
  hideRail: 'Hide the rail',
  resetLayout: 'Reset layout',
  resetLocation: 'Reset location',
  layoutsMenu: 'Layouts',
  moveTo: 'Move to',
  moveBeside: (title) => `Beside ${title}`,
  moveOutOfGroup: 'Out of its group',
  moveBesideContent: 'Beside the content',
  placeReplace: 'Replace the content',
  placeBeside: (side) => `Beside the content, ${side}`,
  placeOver: 'Over the content',
  placeOff: 'Off',
  notAtSide: (title, side) => `${title} does not sit at the ${side}`,
  placeBand: (edge) => `Band at the ${edge}`,
  notAtEdge: (title, edge) => `${title} does not lie at the ${edge}`,
  bandOver: 'Over the content',
  bandPush: 'Pushing it',
  bandEdge: (edge) => `${edge[0].toUpperCase()}${edge.slice(1)}`,
  bandNearer: 'Nearer the edge',
  foldBand: (title) => `Fold ${title}`,
  unfoldBand: (title) => `Unfold ${title}`,
  resizeBand: (title) => `Resize ${title}`,
  placeViewTitle: 'Place a view on the stage',
  placedMessage: (title, where) => `${title}: ${where}`,
  moveViewTitle: 'Move a view to a place',
  noSuchPlace: 'No such place',
  maximize: 'Maximize',
  showEveryPane: 'Show every pane',
  arrangeGrid: 'Arrange as a grid',
  closePane: 'Close',
  cannotMove: (title) => `${title} cannot go there`,
  standsAlone: (title) => `${title} keeps a group of its own`,
  layoutLocked: 'The layout is locked',
  noPart: (part) => `This app has no ${PartWords[part] ?? part}`,
  cannotRemove: (title) => `${title} cannot be removed`,
  commandCategory: 'View',
  expandTitle: 'Expand the main area',
  expandedMessage: 'Expanded: Escape to come back',
  notExpandedMessage: 'Back from expanded',
  fullscreenTitle: 'Fullscreen',
  toggleRailTitle: 'Show or hide the controls',
  viewsShownMessage: 'Controls shown',
  viewsHiddenMessage: 'Controls hidden',
  maximizePaneTitle: 'Maximize the pane',
  paneOptions: 'Pane options',
  maximizedMessage: 'Maximized: Escape to come back',
  allPanesMessage: 'All panes',
  onePane: 'There is one pane',
  gridTitle: 'Arrange the panes as a grid',
  gridMessage: 'Panes arranged as a grid',
  closePaneTitle: 'Close the pane',
  nothingToClose: 'Nothing to close',
  paneClosedMessage: 'Pane closed',
  resetLayoutTitle: 'Reset the layout',
  layoutResetMessage: 'Layout reset',
  showViewTitle: 'Show a view',
  resetLocationTitle: 'Reset the location of a view',
  locationResetMessage: (title) => `${title} is back at its place`,
  atHome: (title) => `${title} is at its place`,
  noSuchView: 'No such view',
  layoutsTitle: 'Apply a layout',
  layoutAppliedMessage: (label) => `Layout: ${label}`,
  noSuchLayout: 'No such layout',
  layoutUnchanged: 'The layout is already so',
  undoLayout: 'Undo the layout change',
  layoutUndoneMessage: 'Layout change undone',
  nothingToUndo: 'No layout change to undo',
  dockSplit: (title, side) =>
    side === 'top' ? `Above ${title}` : side === 'bottom' ? `Below ${title}` : `Split ${side} of ${title}`,
  dockJoin: (title) => `Join ${title}`,
  dockJoinBefore: (title, before) => `Join ${title}, before ${before}`,
  dockRail: 'Into the rail, at the end',
  dockRailBefore: (before) => `Into the rail, before ${before}`,
  dockEdge: (home, made, joins) =>
    home === 'bottom'
      ? joins
        ? 'Join the bottom group'
        : made
          ? 'New group in the bottom'
          : 'New group at the bottom'
      : made
        ? `New group in the ${home} column`
        : `New column at the ${home}`,
  dockContent: (side) =>
    side === 'top' ? 'Above the content' : side === 'bottom' ? 'Below the content' : `Split ${side} of the content`,
  dockWindow: 'Window',
  dockGroup: (title, more) => (more > 0 ? `${title} and ${more} more` : title),
  dockTooSmall: (title) => `${title} is too small to split`,
  moved: (title, where) => `Moved ${title}: ${where}`,
  windowMoved: (title) => `Moved the ${title} window`,
  moveCancelled: 'Move cancelled',
  dockNowhere: 'Not moved: that place is gone',
  dockUnchanged: (title) => `${title} is already there`,
  dockNoSplit: 'A split on that side would take the edge’s place',
  gridViews: (shape, views) =>
    `A ${shape.replace('x', ' × ')} grid takes ${views === 1 ? 'one view' : `${views} views`} beside the content`,
  // a band's header (shell §2.1, A band's header)
  bandsAt: (edge) => `Bands at the ${edge}`,
};

/** A refusal's reason in the shell's words, `title` the view it is about; none for one that has none (`Refusal`). */
export function refusalWords(t: ShellLabels, r: Refusal, title: string): string | undefined {
  switch (r.refused) {
    case 'layoutLocked':
      return t.layoutLocked;
    case 'cannotMove':
      return t.cannotMove(title);
    case 'standsAlone':
      return t.standsAlone(title);
    case 'cannotRemove':
      return t.cannotRemove(title);
    case 'noPart':
      return t.noPart(r.part ?? '');
    default:
      return undefined;
  }
}
