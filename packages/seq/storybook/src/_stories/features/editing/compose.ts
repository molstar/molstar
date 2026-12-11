/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { printSexpr } from '@molstar/core/repr/codecs/sexpr';
import type { Patch } from '@molstar/core/repr/patch';
import { type Node, resolveAddress } from '@molstar/core/repr/tree';
import type { SeqPorts } from '@molstar/seq-core/context';
import type { ExampleView } from '@molstar/seq-examples';
import type { EditingBehavior } from '@molstar/seq-viewer/behaviors';
import { SeqLanguage } from '@molstar/seq-core/lang';
import { DefaultSeqViewerSpec } from '@molstar/seq-viewer/default-spec';
import type { SeqViewerSpec } from '@molstar/seq-viewer/viewer-spec';
import { HistoryParticipants, hostHistory } from '@molstar/seq-viewer/ui-history';
import { toolbarWithHiddenTracks } from '../../support/toolbar.js';
import { createSeqViewer, type SeqViewer } from '@molstar/seq-viewer/viewer';
import { HistoryModel } from '@molstar/ui/history/history-model';

// The editing story's composition, DOM-free: the story and its headless twin call these. A stand-in host owns one undo
// stack (`HistoryModel` over `HistoryParticipants`) with two participants: the viewer's spec (through `hostHistory`)
// and a stand-in structure state the host's own command changes. Every edit goes through the viewer's commands or
// its editing behavior's preview, never around them.

export const Section = '/views/main/protein';
export const Tracks = ['letters', 'domains', 'conservation'] as const;
export const track = (id: string) => `${Section}/${id}`;
/** The section's address as the patches' path of ids. */
export const SectionPath: readonly string[] = Section.split('/').filter(Boolean);

export interface EditingSession {
  readonly viewer: SeqViewer;
  /** The host's stack: Undo and Redo for both participants. */
  readonly stack: HistoryModel<Readonly<Record<string, unknown>>>;
  /** The stand-in structure's color: the host's own state, a participant of the same stack. */
  readonly structure: State<string>;
  dispose(): void;
}

export interface ComposeOptions {
  readonly target?: HTMLElement;
  readonly ports?: SeqPorts;
  /** The delay of the view's delayed sources (the view's own pacing when absent). */
  readonly delayMs?: number;
  /** Behaviors besides the default spec's (a host's choice the story shows on: `links.hover`). */
  readonly behaviors?: SeqViewerSpec['behaviors'];
  /** `false`: the viewer's own legend is not mounted (the host places the part itself). */
  readonly legends?: boolean;
}

export function composeEditing(view: ExampleView, options: ComposeOptions = {}): EditingSession {
  const participants = new HistoryParticipants();
  const stack = new HistoryModel<Readonly<Record<string, unknown>>>(participants);
  const structure = new State('grey');
  const removeStructure = participants.add('structure', {
    checkpoint: () => structure.value,
    restore: async (c: string) => structure.set(c),
  });
  const base = DefaultSeqViewerSpec();
  const viewer = createSeqViewer(
    {
      ...base,
      ui: options.target
        ? { ...base.ui, toolbar: toolbarWithHiddenTracks, ...(options.legends === false ? { legends: undefined } : {}) }
        : undefined,
      registry: [
        ...(base.registry ?? []),
        ...(view.registry?.(options.delayMs !== undefined ? { delayMs: options.delayMs } : {}) ?? []),
      ],
      history: hostHistory(stack, participants),
      ...(options.behaviors ? { behaviors: [...base.behaviors, ...options.behaviors] } : {}),
      ...(options.ports ? { ports: options.ports } : {}),
    },
    options.target,
  );
  return {
    viewer,
    stack,
    structure,
    dispose() {
      viewer.retire();
      removeStructure();
      stack.dispose();
    },
  };
}

const editing = (s: EditingSession) => s.viewer.behaviors.get('editing') as EditingBehavior;

/** The protein section's node (`Section`) in the spec's root, or the spec shown (a preview included). */
export function proteinSection(s: EditingSession, shown = false): Node | undefined {
  return resolveAddress(shown ? s.viewer.spec.shown.value : s.viewer.spec.root.value, SectionPath);
}

/** Whether a track is hidden (its own `hidden`). */
export function trackHidden(s: EditingSession, id: string): boolean {
  return proteinSection(s)?.children?.find((c) => c.id === id)?.params?.hidden === true;
}

/** Hides or shows a whole track: one patch, one step. */
export function toggleTrack(s: EditingSession, id: string): Promise<string> {
  const command = trackHidden(s, id) ? 'track.show' : 'track.hide';
  return Promise.resolve(s.viewer.execute(command, { address: track(id) }));
}

/** Moves a track first among its siblings: one patch. */
export function moveFirst(s: EditingSession, id: string): Promise<string> {
  return Promise.resolve(s.viewer.execute('track.move', { address: track(id), after: null }));
}

/** Sets the domains' theme color: one patch. */
export function setDomainsColor(s: EditingSession, color: string): Promise<string> {
  return Promise.resolve(s.viewer.execute('layer.color', { address: `${track('domains')}/ranges`, color }));
}

/** Bookmarks the region shown: one patch. */
export function bookmarkView(s: EditingSession): Promise<string> {
  const to = s.viewer.addresses.shownAddress();
  if (to === undefined) return Promise.resolve('Nothing shown');
  const taken = new Set(s.viewer.addresses.refs.value.map((r) => r.id));
  let n = 1;
  while (taken.has(`view-${n}`)) n++;
  return Promise.resolve(s.viewer.execute('refs.add', { ref: { id: `view-${n}`, to, label: `View ${n}` } }));
}

/** The host's own step: the stand-in structure recolored. */
export async function recolorStructure(s: EditingSession, color: string): Promise<void> {
  await s.stack.run('Recolor the structure', { kind: 'person' }, async () => s.structure.set(color));
}

const heightPatch = (id: string, height: number): Patch => ({
  ops: [{ op: 'set', at: [...SectionPath, id], key: 'height', value: height }],
});

/** A drag resizing a track: a preview each move, replacing the last. */
export function dragHeight(s: EditingSession, id: string, height: number): boolean {
  return editing(s).preview(heightPatch(id, height));
}

/** The drag's end: its one patch, one step. */
export async function endDrag(s: EditingSession): Promise<void> {
  await editing(s).endPreview('Resize a track');
}

/** Esc: the drag ends in nothing. */
export function cancelDrag(s: EditingSession): string {
  return s.viewer.runCommand('preview.cancel', {});
}

/** The stack's steps, newest first, and what Redo would put back. */
export function historyRows(s: EditingSession): { readonly done: string[]; readonly redo: string[] } {
  return {
    done: s.stack.steps.value.map((x) => x.label),
    redo: s.stack.redoable.value.map((x) => x.label),
  };
}

/** What the last Undo or Redo did, as the status line says it (`Undid Hide a track`); empty before any. */
export function lastMove(s: EditingSession): string {
  const m = s.stack.lastMove.value;
  return m ? `${m.kind === 'undo' ? 'Undid' : 'Redid'} ${m.steps.map((x) => x.label).join(', ')}` : '';
}

/** The spec shown (the preview included), without its data: the views and the refs, printed. */
export function printedSpec(root: Node): string {
  const kept = (root.children ?? []).filter((c) => c.id !== 'data');
  // with the language: refs bare, as the spec is written
  return printSexpr({ ...root, children: kept }, { language: SeqLanguage });
}

/** The id of the track `addTrack` adds. */
export const AddedTrack = 'domains-2';

/**
 * Adds a second domains track after the first, a copy of it with its own id and label, through `track.add`: one patch,
 * so one step of the host's stack. A second call finds the id taken and says so.
 */
export async function addTrack(s: EditingSession): Promise<string> {
  const section = proteinSection(s);
  const domains = section?.children?.find((c) => c.id === 'domains');
  if (!section || !domains) return 'No domains track to copy';
  if (section.children?.some((c) => c.id === AddedTrack)) return 'Already added';
  const node: Node = { ...domains, id: AddedTrack, params: { ...domains.params, label: 'Domains (added)' } };
  return Promise.resolve(s.viewer.execute('track.add', { address: Section, node, after: 'domains' }));
}

/** The track ids of the protein section, in order. */
export function trackOrder(s: EditingSession): string[] {
  return (proteinSection(s)?.children ?? []).map((c) => c.id as string);
}

/** A track's height as the spec shown says (a preview included), else as laid out; undefined before a layout. */
export function trackHeight(s: EditingSession, id: string): number | undefined {
  const set = proteinSection(s, true)?.children?.find((c) => c.id === id)?.params?.height;
  if (typeof set === 'number') return set;
  const laid = s.viewer.frame?.layout.sections.flatMap((x) => x.tracks).find((t) => t.track.address === track(id));
  return laid?.box.height;
}
