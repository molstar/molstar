/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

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
  /** The rail's Hide button, and the button that shows it again. */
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
  /** A frame's ✕ and its ⋯ button. */
  readonly close: (title: string) => string;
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
  /** The row (and the control, where no frame shows) that lists every hidden view's Put back (shell §3.1). */
  readonly putBackMenu: string;
  readonly hideRail: string;
  readonly resetLayout: string;
  readonly besideMain: string;
  readonly belowMain: string;
  readonly aboveMain: string;
  readonly overMainTop: string;
  readonly maximize: string;
  readonly showEveryPane: string;
  readonly arrangeGrid: string;
  readonly closePane: string;
  /** Why a move is refused (`Refusal`, docking L1): a place the view may not take, a join, the layout fixed. */
  readonly cannotMove: (title: string) => string;
  readonly standsAlone: (title: string) => string;
  readonly layoutLocked: string;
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
}

/** The shell's words in English (shell §6). */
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
  hideViews: 'Hide controls',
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
  close: (title) => `Close ${title}`,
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
  putBackMenu: 'Put back',
  hideRail: 'Hide the rail',
  resetLayout: 'Reset layout',
  besideMain: 'Beside the main view',
  belowMain: 'Below the main view',
  aboveMain: 'Above the main view',
  overMainTop: 'Over the main view’s top',
  maximize: 'Maximize',
  showEveryPane: 'Show every pane',
  arrangeGrid: 'Arrange as a grid',
  closePane: 'Close',
  cannotMove: (title) => `${title} cannot go there`,
  standsAlone: (title) => `${title} stands alone`,
  layoutLocked: 'The layout is locked',
  commandCategory: 'View',
  expandTitle: 'Expand the main area',
  expandedMessage: 'Expanded: Escape to come back',
  notExpandedMessage: 'Back from expanded',
  fullscreenTitle: 'Fullscreen',
  toggleRailTitle: 'Show or hide the controls',
  viewsShownMessage: 'Controls shown',
  viewsHiddenMessage: 'Controls hidden',
  maximizePaneTitle: 'Maximize the pane',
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
};
