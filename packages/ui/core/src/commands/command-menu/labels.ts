/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The command menu's words (commands §5.7): English by default, any of them the app's (`CommandMenuProps.labels`).
// Find's are its own (`FindLabels`): an app without find has none of them.

export interface CommandMenuLabels {
  /** The menu's name (a dialog). */
  menu: string;
  /** The search box's name. */
  command: string;
  /** The list's name. */
  commands: string;
  placeholder: string;
  /** The box's placeholder inside a group. */
  placeholderIn: (group: string) => string;
  /** The captions of an empty search. */
  suggested: string;
  recent: string;
  browse: string;
  /** Over the list while a picked command's part loads. */
  loading: string;
  /** Said when a search found something. */
  results: (n: number) => string;
  /** Shown and said when a search found nothing; `ask`: there is an assistant to ask. */
  nothing: (ask: boolean) => string;
  /** The assistant's row, what stands after it with nothing typed, and the row without a model. */
  ask: string;
  askWhat: string;
  askSetup: string;
  /** `?`: its title, its placeholder, the app's help. */
  help: string;
  helpWhat: string;
  helpView: string;
  /** Between a command's keys. */
  or: string;
  /** The keys under the list. */
  move: string;
  run: string;
  askKey: string;
  openGroup: string;
  helpKey: string;
  close: string;
  /** The keys under an open command. */
  choose: string;
  nextField: string;
  openPlace: (place: string) => string;
  back: string;
  toCommands: string;
  /** An open command: its fields' name, an empty one, Enter's word, where it lives, what it was proposed from. */
  arguments: (command: string) => string;
  empty: string;
  enter: (action: string) => string;
  openIn: (place: string) => string;
  proposed: (words: string) => string;
  /** The list of a field's choices, what the assistant is reading, what it could read. */
  choices: string;
  reading: (words: string) => string;
  assist: (words: string) => string;
  /** The fold of the options, how many differ, and how a value that does reads. */
  options: string;
  changed: (n: number) => string;
  on: string;
  off: string;
  other: string;
}

export const DefaultCommandMenuLabels: CommandMenuLabels = {
  menu: 'Commands',
  command: 'Command',
  commands: 'Commands',
  placeholder: 'Search commands, or type ? for help',
  placeholderIn: (group) => `Search in ${group}`,
  suggested: 'Suggested',
  recent: 'Recent',
  browse: 'Browse',
  loading: 'Loading…',
  results: (n) => (n === 1 ? '1 result' : `${n} results`),
  nothing: (ask) => (ask ? 'No command matches: ask the assistant.' : 'Nothing matches.'),
  ask: 'Ask the assistant',
  askWhat: 'describe what you want, in your words',
  askSetup: 'Set up an assistant to ask in your words',
  help: 'Help',
  helpWhat: 'Prefixes and keys',
  helpView: 'Keyboard and mouse',
  or: 'or',
  move: 'move',
  run: 'run',
  askKey: 'ask',
  openGroup: 'open group',
  helpKey: 'help',
  close: 'close',
  choose: 'choose',
  nextField: 'next field',
  openPlace: (place) => `open ${place}`,
  back: 'back',
  toCommands: 'commands',
  arguments: (command) => `${command}: arguments`,
  empty: 'empty',
  enter: (action) => `${action}: Enter`,
  openIn: (place) => `Open ${place} (⌥↵)`,
  proposed: (words) => `Proposed from “${words}”: check it, then Enter to run`,
  choices: 'Choices',
  reading: (words) => `Reading “${words}”…`,
  assist: (words) => `Tab: the assistant reads “${words}”`,
  options: 'Options',
  changed: (n) => `${n} changed`,
  on: 'on',
  off: 'off',
  other: 'changed',
};
