/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The open menu's values (plugin › Commands › Menu): what the menu was opened with (a family's target, the viewer's:
// navigation is the app's), given by the menu's model (`StructMenu.setValues`) and read by the rows that run without a
// sentence (`defaults`, the look's Preset and Styles rows). By the plugin's command manager; none while closed.

const Values = new WeakMap<object, Readonly<Record<string, unknown>>>();

export function setMenuValues(commands: object, values: Readonly<Record<string, unknown>> | undefined): void {
  if (values) Values.set(commands, values);
  else Values.delete(commands);
}

/** The values the menu is open with, if any. */
export function menuValues(commands: object): Readonly<Record<string, unknown>> | undefined {
  return Values.get(commands);
}
