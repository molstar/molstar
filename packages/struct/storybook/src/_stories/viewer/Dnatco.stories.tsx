/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// DNATCO's NtC views (the extension's `_spec`, Plugin part), over the real plugin with the part lazy as the app composes
// it: 1BNA as DNATCO annotates it (the NtC steps in the file; the repository's `1bna_confal_pyramids.cif`) with the
// confal pyramids and the NtC tube, and 1CRN, a protein with no steps, where the commands refuse and say why. The
// extension has no panel: its themes and presets are the pickers', its commands the palette's.

import type { Meta } from '@storybook/web-components-vite';
import { ExtensionEntries } from '../support/extension-entries.js';
import { type ExtensionContext, extensionStory } from '../support/extension-story.js';

const meta: Meta = { title: 'Viewer/Extensions/DNATCO', parameters: { layout: 'fullscreen' } };
export default meta;

const entry = ExtensionEntries.dnatco;
const bna = { example: '1bna_confal_pyramids.cif' };

const show = (kind?: 'pyramids' | 'tube') => async (c: ExtensionContext) => {
  await c.plugin.extensions.load('dnatco');
  await c.viewer.run('dnatco.show', { structure: c.structure(), ...(kind ? { kind } : {}) });
  await c.tick();
};

/** The confal pyramids over the double helix: a pyramid a step, colored by its conformer class. */
export const Pyramids = extensionStory({ entry, load: bna, steps: show('pyramids') }, [
  'check: a Confal Pyramids component added to 1BNA (Scene: Components), a pyramid between the base pairs of each step, colored by NtC class; one undo step.',
]);

/** The NtC tube. */
export const Tube = extensionStory({ entry, load: bna, steps: show('tube') }, [
  'check: an NtC Tube component along the backbone, colored by the class of each step.',
]);

/** A protein: no NtC steps in its file, the command refused with the reason. */
export const NoSteps = extensionStory({ entry, load: { fixture: '1crn.cif' }, steps: show() }, [
  'check: no component added; the stage\'s status pill says the file carries no NtC steps (the pickers grey the presets for it with "For nucleic acids whose file carries DNATCO’s NtC steps").',
]);

/** Narrow: the sheet. */
export const Narrow = extensionStory({ entry, load: bna, width: '380px', height: '720px', steps: show('pyramids') }, [
  'check: at 380 px the canvas and the panel fit; nothing overflows.',
]);
