/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Design mock: Help (views.md, Help; commands.md, Keys; F-CMD-12 to F-CMD-14). The view is `@molstar/ui`'s `HelpView` over
// a `KeysModel`; the canvas stand-in takes keys, so a remap can be tried where it applies. Crude on purpose: fake data,
// deleted when the built view lands.

import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { mock } from '../../support/mock-frame.js';
import { HelpMockView, type HelpMockOptions } from './help-mock.js';

const meta: Meta = { title: 'Viewer/Design/Mocks/Help', parameters: { layout: 'fullscreen' } };
export default meta;
type Story = StoryObj;

/** The notes every story shares. */
const common = [
  "check: Help is `@molstar/ui`'s `HelpView` over a `KeysModel` on the real plugin's command manager (its 191 commands, the keys it ships); the viewer adds the Basics prose and the canvas bindings. Press a key on the canvas stand-in (click it first): the key runs the real command (strip below; one the scene cannot take, with nothing loaded, says why) and a toast names it; a key remapped here applies there at once.",
  'gap: `HelpView` lists every command with a key flat, in registry order, and shows no area or scope: views.md and the brief want "the keys by area" (Camera, Selection, History) and the canvas-scoped keys told apart from the global ones; the command\'s category is the area and `scope` the scope, neither is drawn.',
  'gap: `HelpView` has no search; the mock puts a TextInput in the view toolbar and narrows the model (`KeysModel.listed` in a subclass) and the bindings it passes. Nothing in the drafts names a search in Help (views.md: "the command keys with Change keys mode"): `question:` is a search wanted, and does it also search the Basics?',
  "gap: a shell view has no head slot above its scroll (`ViewFooter` has one below); the mock registers Help with `fill` (the body is a box the view fills) and puts the search in a `ViewToolbar` over a `ScrollArea` of its own, so the search stays while the keys scroll: the `ScrollArea` is `edge`, so its bar sits at the frame edge. `question:` a `ViewHeader` slot, as the footer has, so the scroll stays the frame's?",
  'gap: a command has one `shortcut` (`CommandDefinition`), but commands.md gives two keys to the command menu (mod+K, shift+mod+P) and to `camera.back` (B, alt+←): the mock lists the first chord only for commands and both for the menu, which is not a command here.',
  "gap: where do the remaps live? `KeysModel` changes `@molstar/ui`'s keymap user layer; the plugin keeps a person's remap in its keys behavior's table (a behaviors update of origin person), which nothing writes from a chord: a remap applies here and is kept nowhere. Should `KeysModel` take a save callback the viewer wires to that update?",
];

function story(options: HelpMockOptions, notes: readonly string[], height?: string): Story {
  return { render: () => mock(() => <HelpMockView {...options} notes={[...notes, ...common]} height={height} />) };
}

export const Keys: Story = story({}, [
  'check: from the top: Basics (Markdown with command links: Home, Select mode, focus, Undo and Redo run `view.open`, `selection.set-mode`, `focus.set`, `history.undo`, `history.redo`: the strip and a toast; `view.open` is not a plugin command, so Home answers with a warning toast, the plugin refusing it, while `selection.set-mode` exists), the canvas bindings (mouse and touch, by mode), the keys that work everywhere, then every command with a key. No conflict, so no warning.',
  'check: "Change keys" is a ghost button at the end of the Commands heading; pressing it shows Change on each row and "Give a key to…" with Reset all below, without moving any row.',
]);

export const Search: Story = story({ query: 'camera' }, [
  'check: "camera" keeps the three Camera commands (by their area and title) and the Camera bindings (rotate, zoom); Basics goes while searching. Try "select", "⌘", "pinch", "z" and an empty result ("xyz": "No key or command matches." with Clear the search). Escape in the field empties it.',
  "question: the search matches the title, the area and the key as shown (`⌘ Z` and `Ctrl+Z` per platform) and the bindings' words; should it also match a command's alias?",
]);

export const Conflict: Story = story({ remap: { 'camera.frame': { key: 'r' } }, editing: true }, [
  'check: the person remapped Frame to R, which Reset camera also has, in the canvas scope: the warning is first, with the key and both commands ("R is used by Frame and Reset camera (in canvas): only the first that can run takes it."). Press R on the canvas stand-in: only one of them runs.',
  'check: the fix is in the row, with Change keys on: Reset on "Frame" (back to F), Change (press another key), Clear, or Change on the other; the warning goes at once and a toast says what the key is now ("Frame: F again.").',
  'question: the warning says the first command takes the key (`HelpView`\'s sentence) but which is "first" is the registry\'s order, not told to the person; should it name the one that runs?',
]);

export const Remap: Story = story({ editing: true, recording: 'camera.back' }, [
  'check: Change keys is on and Previous camera waits for its new key: a key-shaped well in the accent, "Press keys…", focused. Press a chord (⇧M, or ⌘J): it is recorded, the toast says it and a new row Reset appears; Escape cancels and changes nothing; Tab leaves and cancels (a keyboard user is never trapped).',
  'check: press "Give a key to…" and pick "Export image": it waits for a key as a recorder does; choosing a key already in use (try R) says what it now shares ("Export image: R, also used by Reset camera.") and the warning appears at the top.',
  'check: Reset all returns every key at once and says so; pressed twice it says it again.',
  'check: the Remap changes are deliberate: the stand-in command Measure (`tool.set`) does not exist in the plugin, so `camera.back` waits for its key, and 1CRN is loaded first so the canvas commands are available (a plain key with none able to run goes on as a `key` event and shows nothing).',
  'gap: the recorder is `HelpView`\'s own: nothing says whether a key in `canvas` scope also takes a global key (⌘ chords in a text field are the only keys that fire there); the row shows no scope, so the person cannot tell why ⌥ or a plain letter "does nothing" in a text field.',
]);

export const CanvasBindings: Story = story({}, [
  'check: the canvas\'s bindings, by mode: Camera (rotate, zoom), Interact mode (click focuses, a modifier selects), Select mode (click selects, double-click focuses, a click on empty space clears with Restore); each row has its mouse input and, after "or", its touch one (tap, press and hold for the atom menu).',
  "check: the bindings are the matrix of ux-principles.md and the engine's; commands never override them (F-CANVAS-8): they are not remappable, so no Change on their rows.",
  "gap: the drafts give no list of the engine's other camera bindings (move, clip, the movement and spin keys of F-CANVAS-8), so Camera shows rotate and zoom only; `question:` who owns that list, the engine (read from it) or the viewer (written by hand and out of date)?",
  'gap: `InputBinding` has an input and one `or`: Interact mode and Select mode list the same gestures twice, and a gesture whose meaning depends on the mode ("Click") reads as two rows in two groups; the matrix is a table by mode.',
]);
