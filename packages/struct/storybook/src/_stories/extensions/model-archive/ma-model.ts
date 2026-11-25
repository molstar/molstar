/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Model Archive mock's context: the fake plugin with a scene of predicted models (each with its "Other" group and
// the PAE row), the extension's stand-in commands (`pae.*`, named as commands.md lists the extension's family), the
// highlight channels, and the PAE pane's own state. Every person action runs one of these through `commands.run`.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { StatusModel } from '@molstar/ui/status/status-model';
import {
  type CommandResult,
  FakeStructPlugin,
  type SceneNode,
  type SelectionSummary,
  type Target,
} from '../../support/fake-plugin.js';
import { boxMean, keysOf, type MaStructure, residueName, targetOf } from './ma-data.js';

export type PaeState = 'loaded' | 'fetchable' | 'fetching';
export type Range = readonly [number, number];
export interface PaeBox {
  readonly structure: string;
  readonly rows: Range;
  readonly cols: Range;
  readonly mean: number;
}

/** The color themes the mock's inspector offers: built in, then the extension's two (registry entries). */
export const ThemeIds = {
  chain: 'chain-id',
  ss: 'secondary-structure',
  uniform: 'uniform',
  plddt: 'ext:plddt-confidence',
  qmean: 'ext:qmean-score',
} as const;
export const themeName = (t: string) =>
  ({
    'chain-id': 'Chain ID',
    'secondary-structure': 'Secondary structure',
    uniform: 'Uniform',
    'ext:plddt-confidence': 'Confidence',
    'ext:qmean-score': 'QMEAN',
  })[t] ?? t;

export interface MaMockOptions {
  structures: readonly MaStructure[];
  /** The polymer's color theme at start (the extension's auto preset: pLDDT, else QMEAN). */
  theme?: string;
  /** The first fetch fails (the next works). */
  failFirstFetch?: boolean;
  /** A box drawn on the plot at start. */
  box?: { rows: Range; cols: Range };
  /** The person's selection at start (residues of the first structure). */
  personSelection?: Range;
  picked?: string;
  open?: readonly string[];
}

const node = (n: Partial<SceneNode> & Pick<SceneNode, 'id' | 'kind' | 'label'>): SceneNode => ({
  tags: [],
  visible: true,
  state: 'ok',
  ...n,
});

/** The scene the auto preset makes: per structure its Components (the polymer's cartoon) and Other (the PAE row). */
function sceneOf(structures: readonly MaStructure[], theme: string): SceneNode[] {
  return structures.flatMap((s) => [
    node({
      id: s.id,
      kind: 'structure',
      label: s.label,
      facts: `${s.n} residues · ${s.chains.length} chain${s.chains.length === 1 ? '' : 's'}`,
    }),
    node({ id: `${s.id}/components`, kind: 'group', parent: s.id, label: 'Components' }),
    node({ id: `${s.id}/polymer`, kind: 'component', parent: `${s.id}/components`, label: 'Polymer' }),
    node({
      id: `${s.id}/polymer/cartoon`,
      kind: 'representation',
      parent: `${s.id}/polymer`,
      label: 'Cartoon',
      repr: { type: 'cartoon', theme: s.qmean || theme !== ThemeIds.qmean ? theme : ThemeIds.plddt, params: {} },
    }),
    node({ id: `${s.id}/other`, kind: 'group', parent: s.id, label: 'Other' }),
    node({ id: `${s.id}/pae`, kind: 'ext:pae', parent: `${s.id}/other`, label: 'PAE' }),
  ]);
}

export function createMaMock(options: MaMockOptions) {
  const { structures } = options;
  const plugin = new FakeStructPlugin({ scene: sceneOf(structures, options.theme ?? ThemeIds.plddt) });
  const ok = (changed = true): CommandResult => ({ ok: true, changed });
  const structure = (id: string | undefined) => structures.find((s) => s.id === id);
  /** The stage's status line: a command that ran and failed is an error there, with its hint and Retry (B9). */
  const status = new StatusModel();

  const pae = new Map(structures.map((s) => [s.id, new State<PaeState>(s.paeAtStart ? 'loaded' : 'fetchable')]));
  const paeOf = (id: string) => pae.get(id)!;
  let failures = options.failFirstFetch ? 1 : 0;

  // The pane's state: which structure it shows, the strips, the pointer's cell, the box being drawn and the one drawn.
  const shown = new State<string>(structures[0].id);
  const strips = new State(true);
  const hoverCell = new State<{ i: number; j: number } | undefined>(undefined);
  /** A residue the pane is asked to show (the atom menu's "Show in PAE"): its row and column lit until the pointer moves. */
  const pinned = new State<number | undefined>(undefined);
  const drawing = new State<PaeBox | undefined>(undefined);
  const box = new State<PaeBox | undefined>(undefined);

  // The channels: `preview` (the plot's pointer), the box's two marks (`pae:aligned`, `pae:scored`), as residue keys.
  // gap: a mark names no tone; the mock marks each range under its own owner and paints it by the owner.
  const preview = new State<ReadonlySet<string>>(new Set());
  const marks = {
    'pae:aligned': new State<ReadonlySet<string>>(new Set()),
    'pae:scored': new State<ReadonlySet<string>>(new Set()),
  };
  type MarkOwner = keyof typeof marks;
  const isMarkOwner = (o: string): o is MarkOwner => o in marks;

  // gap: models.selection has no target; the mock keeps the residues of each summary it made.
  const selected = new WeakMap<SelectionSummary, readonly string[]>();
  const summaryOf = (s: MaStructure, ranges: readonly Range[]): SelectionSummary => {
    const keys = keysOf(structures, targetOf(s, ranges));
    const summary: SelectionSummary = {
      label: keys.length === 1 ? residueName(s, ranges[0][0]) : `${keys.length} residues`,
      perStructure: [{ structure: s.id, label: s.label, count: keys.length }],
      empty: false,
    };
    selected.set(summary, keys);
    return summary;
  };
  const selection = derive(plugin.models.selection, (s) => new Set(selected.get(s) ?? []));
  const hovered = derive(plugin.models.hover, (h) => new Set(keysOf(structures, h?.target)));

  plugin.register('highlight.set', (a: { channel: string; target: Target }) => {
    if (a.channel !== 'preview') return { ok: false, class: 'invalid', message: `No channel '${a.channel}'.` };
    preview.set(new Set(keysOf(structures, a.target)));
    return ok();
  });
  plugin.register('highlight.mark', (a: { owner: string; target: Target }) => {
    if (!isMarkOwner(a.owner)) return { ok: false, class: 'invalid', message: `Unknown owner '${a.owner}'.` };
    marks[a.owner].set(new Set(keysOf(structures, a.target)));
    return ok();
  });
  plugin.register('highlight.clear', (a: { channel?: string; owner?: string }) => {
    if (a.channel === 'preview') {
      if (!preview.value.size) return ok(false);
      preview.set(new Set());
    } else if (a.owner === 'pae') {
      // The owner's family: both of the box's marks.
      if (!marks['pae:aligned'].value.size && !marks['pae:scored'].value.size && !box.value) return ok(false);
      for (const m of Object.values(marks)) m.set(new Set());
      box.set(undefined);
    } else return { ok: false, class: 'invalid', message: 'Name a channel or an owner.' };
    return ok();
  });

  /** After a fetch: what to run once the PAE is there (the row's Open, the atom menu's Show in PAE). */
  const afterFetch = new Map<string, () => void>();
  plugin.register('pae.fetch', (a: { structure: string }) => {
    const s = structure(a.structure);
    if (!s) return { ok: false, class: 'not-found', message: `No structure '${a.structure}'.` };
    const st = paeOf(s.id);
    if (st.value === 'loaded') return ok(false);
    if (s.service !== 'AlphaFold DB') {
      return { ok: false, class: 'unavailable', message: `${s.label} is not an AlphaFold DB entry.` };
    }
    // gap: commands.run is synchronous in the fake; the busy state is the row's and the pane's, read from this state.
    st.set('fetching');
    setTimeout(() => {
      if (failures > 0) {
        failures--;
        st.set('fetchable');
        afterFetch.delete(s.id);
        status.post(`Could not fetch the PAE of ${s.label}: AlphaFold DB did not answer.`, 'error', {
          detail: 'Check the network, and that AlphaFold DB has a PAE for the entry.',
          actions: [{ label: 'Retry', run: () => plugin.commands.run('pae.fetch', { structure: s.id }) }],
        });
        return;
      }
      st.set('loaded');
      const then = afterFetch.get(s.id);
      afterFetch.delete(s.id);
      then?.();
    }, 1200);
    return ok();
  });
  plugin.register('pae.set-strips', (a: { on: boolean }) => {
    if (strips.value === a.on) return ok(false);
    strips.set(a.on);
    return ok();
  });
  // The pane's structure (its picker): the box and its marks belong to the structure they were drawn on.
  plugin.register('pae.show', (a: { structure: string; target?: Target }) => {
    const s = structure(a.structure);
    if (!s) return { ok: false, class: 'not-found', message: `No structure '${a.structure}'.` };
    if (shown.value !== s.id && box.value) plugin.commands.run('highlight.clear', { owner: 'pae' });
    shown.set(s.id);
    const first = keysOf(structures, a.target)[0];
    pinned.set(first === undefined ? undefined : Number(first.slice(s.id.length + 1)));
    return ok();
  });

  /** A box drawn, moved or resized (on the release): its two ranges marked, each in its tone, then kept. */
  function markBox(b: PaeBox) {
    const s = structure(b.structure)!;
    const r1 = plugin.commands.run('highlight.mark', { owner: 'pae:aligned', target: targetOf(s, [b.rows]) });
    const r2 = plugin.commands.run('highlight.mark', { owner: 'pae:scored', target: targetOf(s, [b.cols]) });
    if (r1.ok && r2.ok) box.set(b);
  }

  /**
   * What the canvas and the band mark, per residue: a box being dragged (live, before its release runs the commands),
   * else the two channels. A residue in both ranges takes the aligned tone.
   */
  const keysIn = (b: PaeBox, r: Range) => keysOf(structures, targetOf(structure(b.structure)!, [r]));
  const tones = derive(
    [drawing, marks['pae:aligned'], marks['pae:scored']],
    (d, aligned, scored): ReadonlyMap<string, 'aligned' | 'scored'> => {
      const out = new Map<string, 'aligned' | 'scored'>();
      for (const k of d ? keysIn(d, d.cols) : scored) out.set(k, 'scored');
      for (const k of d ? keysIn(d, d.rows) : aligned) out.set(k, 'aligned');
      return out;
    },
  );
  const marked = derive(tones, (t) => t.size > 0);

  if (options.personSelection) {
    const s = structures[0];
    plugin.commands.run('selection.set', { summary: summaryOf(s, [options.personSelection]) });
  }
  if (options.box) {
    const s = structures[0];
    markBox({ structure: s.id, ...options.box, mean: boxMean(s, options.box.rows, options.box.cols) });
  }
  if (options.picked) plugin.commands.run('scene.pick', { node: options.picked });

  return {
    plugin,
    structures,
    structure,
    status,
    pae: paeOf,
    afterFetch,
    shown,
    strips,
    hoverCell,
    pinned,
    drawing,
    box,
    preview: preview as ReadonlyState<ReadonlySet<string>>,
    tones,
    marked,
    markBox,
    selection,
    hovered,
    summaryOf,
    open: new State<ReadonlySet<string>>(new Set(options.open ?? structures.flatMap((s) => [s.id, `${s.id}/other`]))),
    /** The polymer representation's theme of a structure (the canvas and the legend follow it). */
    themeOf: (id: string) =>
      derive(plugin.models.scene, (nodes) => nodes.find((n) => n.id === `${id}/polymer/cartoon`)?.repr?.theme ?? ''),
  };
}

export type MaMock = ReturnType<typeof createMaMock>;
