/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { refText } from '@molstar/seq-core/lang';
import type { Patch } from '@molstar/core/repr/patch';
import { type Node, resolveAddress } from '@molstar/core/repr/tree';
import { Data, entryLigands, ligand } from '@molstar/seq-examples/complex/data';
import { hiddenData, ligandId } from '@molstar/seq-examples/complex/ligands';
import { plddtColor } from '@molstar/seq-examples/complex/confidence';
import type { Wanter } from '@molstar/seq-core/data';
import { readoutWants, rectReadout } from '@molstar/seq-examples/complex/readout';
import { atpFormPatch } from '@molstar/seq-examples/complex/units';
import type { EditingBehavior } from '@molstar/seq-viewer/behaviors/editing';
import type { SeqViewer } from '@molstar/seq-viewer/viewer';
import type { EditingSession } from '../../features/editing/compose.js';

// The Complex's editing views, each an edit of one patch, one step of the host's stack (Undo and Redo walk them): the
// interface bookmarked as a ref; the confidence palette's bins; the ligands of entries past a resolution hidden (a
// filter in each layer's data); the copies merged or split. And the readout of the grid over the complex, the host's
// panel: the hovered cell and the selected rect named, the rect's PAE summarized. DOM-free: the stories and their
// headless twins call the same functions.

const editing = (s: EditingSession) => s.viewer.behaviors.get('editing') as EditingBehavior;

/** One patch as one step: a preview ended at once. */
async function step(s: EditingSession, label: string, patch: Patch): Promise<string> {
  if (!editing(s).preview(patch)) return 'Refused';
  await editing(s).endPreview(label);
  return label;
}

/** The spec's node at a path of ids (`['views', 'main', 'complex']`), as written. */
export function nodeAt(root: Node, path: readonly string[]): Node | undefined {
  let n: Node | undefined = root;
  for (const id of path) n = n?.children?.find((c) => c.id === id);
  return n;
}

/** Bookmarks 1FIN's interface (both sides' interface residues) as the ref `interface`; said when it is there. */
export function bookmarkInterface(s: EditingSession): Promise<string> {
  if (s.viewer.addresses.refs.value.some((r) => r.id === 'interface')) return Promise.resolve('Already bookmarked');
  return Promise.resolve(
    s.viewer.execute('refs.add', {
      ref: { id: 'interface', to: ['/data/cdk2-interface', '/data/cyclin-interface'], label: 'The interface (1FIN)' },
    }),
  );
}

/** The confidence view's pLDDT layers' bins: AlphaFold's edges, or others (one theme patch over both chains). */
export function setPlddtBins(s: EditingSession, edges: readonly number[]): Promise<string> {
  const ops = (['cdk2', 'cyclin'] as const).map((chain) => ({
    op: 'set' as const,
    at: ['views', 'main', chain, 'plddt', 'plddt'],
    key: 'color',
    value: plddtColor(edges),
  }));
  return step(s, 'Set the confidence bins', { ops });
}

/** The ligands whose entry's resolution is worse than `resolution` (Å) hidden: their layers' data filtered out. */
export function hideLigandsPast(s: EditingSession, resolution: number): Promise<string> {
  const all = [ligand('ATP'), ...entryLigands()];
  const ops = all.map((l) => {
    const pairs = `/data/${ligandId(l.comp)}-contacts`;
    return {
      op: 'set' as const,
      at: ['views', 'main', 'ligands', 'contacts', ligandId(l.comp)],
      key: 'data',
      value: l.resolution > resolution ? hiddenData(pairs) : pairs,
    };
  });
  return step(s, `Hide ligands past ${resolution} Å`, { ops });
}

/** The ligands shown by the spec as shown: those whose layer's data is not filtered out. */
export function shownLigands(s: EditingSession): string[] {
  const track = nodeAt(s.viewer.spec.shown.value, ['views', 'main', 'ligands', 'contacts']);
  return (track?.children ?? [])
    .filter((l) => {
      const data = refText(l.params?.data);
      return data !== undefined && !data.includes('(except');
    })
    .map((l) => l.id as string);
}

/** A section's copies merged (`×N`) or split, one patch. */
export function setCopies(s: EditingSession, section: string, copies: 'merge' | 'each'): Promise<string> {
  return step(s, copies === 'merge' ? 'Merge the copies' : 'Split the copies', {
    ops: [{ op: 'set', at: ['views', 'main', section], key: 'copies', value: copies }],
  });
}

/** Each viewer's want of the letters its readout names (`holdReadout`). */
const readoutWanters = new WeakMap<SeqViewer, Wanter>();

/**
 * Holds the letters the readout names (the chains' read from their files) in the viewer's store, as the host's panel
 * does while it is shown; again after an edit. Returns the release.
 */
export function holdReadout(viewer: SeqViewer): () => void {
  const model = viewer.spec.model.value;
  const view = viewer.view.resolved.value;
  let w = readoutWanters.get(viewer);
  if (!w) readoutWanters.set(viewer, (w = viewer.store.store.wanter()));
  if (view) w.want(readoutWants({ model, view }));
  return () => {
    readoutWanters.get(viewer)?.dispose();
    readoutWanters.delete(viewer);
  };
}

/**
 * What the readout panel shows: the selected rect and its PAE ('' when none). The hovered cell is the viewer's hover
 * card's (both residues, their chains, the value), so the panel says what the card does not: the selection.
 */
export function readout(viewer: SeqViewer): { readonly rect: string } {
  const layout = viewer.frame?.layout;
  const model = viewer.spec.model.value;
  const view = viewer.view.resolved.value;
  if (!layout || !model || !view) return { rect: '' };
  holdReadout(viewer);
  const v = { model, view, data: viewer.store.store };
  return { rect: rectReadout(v, viewer.selection.value.value.location) };
}

/** The data the views hold, for a story's text (the chains, their copies). */
export const ComplexData = Data;

/** The complex's first ATP form as the spec has it (`whole` when the block writes none). */
export function atpForm(s: EditingSession): 'whole' | 'atoms' {
  const block = resolveAddress(s.viewer.spec.root.value, ['views', 'main', 'complex', 'atp-a']);
  return (block?.params?.form as 'whole' | 'atoms' | undefined) ?? 'whole';
}

/** The complex's first ATP as a chip or by its heavy atoms: one patch (its block's `form`). */
export async function toggleAtpForm(s: EditingSession): Promise<string> {
  const next = atpForm(s) === 'whole' ? 'atoms' : 'whole';
  const editing = s.viewer.behaviors.get('editing') as EditingBehavior;
  if (!editing.preview(atpFormPatch(next))) return 'Refused';
  await editing.endPreview(next === 'atoms' ? 'ATP by its atoms' : 'ATP as a chip');
  return next === 'atoms' ? 'Atoms' : 'Chip';
}
