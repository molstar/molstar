/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Kinemage panel's model (the package's `_spec`, Viewer part), DOM-free: the loaded kinemages (the plugin part's
// model) as one tree's rows: a kinemage ("3 groups · 5 masters · 4 views"), its Views (a press goes to one), each
// sequence's Frames (the frame shown; its groups with eyes, a press shows that frame), its Masters ("4 of 5 on", each
// with an eye) and its other groups with their subgroups (eyes). What the open rows are, the picked row, the work under
// way per row (`Pending`), each row's menu and Next frame. Every action is a `kinemage.*` command, run as the person's.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Pending } from '@molstar/ui/components/button/pending';
import { type FlatNode, flattenTree, keepRows } from '@molstar/ui/components/virtual-list/virtual-list';
import {
  type FrameSequence,
  KinemageCommandIds as Ids,
  type KinemageFramesInfo,
  type KinemageGroupInfo,
  type KinemageInfo,
  type KinemageSubgroupInfo,
} from './types.js';

interface RowBase {
  readonly key: string;
  /** The kinemage's ref. */
  readonly kinemage: string;
  readonly label: string;
  readonly description?: string;
  readonly level: number;
  readonly expandable: boolean;
  readonly posinset: number;
  readonly setsize: number;
}

/** A row of the panel's tree. `visible` is a row's eye (none: no eye). */
export type KinemageRow = RowBase &
  (
    | { readonly type: 'kinemage' | 'views' | 'masters' }
    | { readonly type: 'view'; readonly view: string }
    | { readonly type: 'frames'; readonly sequence: FrameSequence }
    | {
        readonly type: 'master';
        readonly name: string;
        readonly visible: boolean;
        /** An `indent` master: a level deeper (v5's panel indented it). */
        readonly indent?: boolean;
      }
    | {
        readonly type: 'group';
        readonly group: string;
        readonly visible: boolean;
        /** A frame's group: its sequence and its number (from 0). */
        readonly frame?: { readonly sequence: FrameSequence; readonly index: number };
      }
    | { readonly type: 'subgroup'; readonly subgroup: string; readonly visible: boolean }
  );

type RowData = KinemageRow extends infer R
  ? R extends KinemageRow
    ? Omit<R, 'level' | 'posinset' | 'setsize' | 'expandable'>
    : never
  : never;
interface Node {
  readonly row: RowData;
  readonly children: readonly Node[];
}

/** What a row's menu offers (ui's `ContextMenuItem`'s fields). */
export interface KinemageMenuItem {
  readonly id: string;
  readonly label: string;
  readonly icon?: string;
  run(): void;
}

/** A frame sequence Next frame steps: one a kinemage and sequence. */
export interface FrameStep {
  readonly id: string;
  readonly label: string;
  readonly kinemage: string;
  readonly sequence: FrameSequence;
}

/** Runs a command as the person's (the viewer's `run`). */
export type KinemageRun = (id: string, args: object) => Promise<unknown>;

const count = (n: number, one: string) => `${n} ${one}${n === 1 ? '' : 's'}`;
const sequenceLabel = (s: FrameSequence) => (s === 'animate' ? 'Frames' : 'Frames (2animate)');

/** A kinemage's row: what it holds ("3 groups · 5 masters · 4 views"). */
export function kinemageDescription(k: KinemageInfo): string {
  const masters = k.masters.filter((m) => m.listed).length;
  const parts = [count(k.groups.filter((g) => g.listed).length, 'group')];
  if (masters) parts.push(count(masters, 'master'));
  if (k.views.length) parts.push(count(k.views.length, 'view'));
  return parts.join(' · ');
}

/** A sequence's row: the frame shown ("1crn · 1 of 2"). */
export function framesDescription(f: KinemageFramesInfo): string {
  return `${f.groups[f.current] ?? '?'} · ${f.current + 1} of ${f.groups.length}`;
}

/** The rows' tree of one kinemage (v5's panel: no `nobutton` group or subgroup, a dominant group's subgroups none). */
function kinemageNode(k: KinemageInfo): Node {
  const ref = k.ref;
  const id = (s: string) => `${ref}\n${s}`;
  const subgroup = (s: KinemageSubgroupInfo): Node => ({
    row: {
      type: 'subgroup',
      key: id(`subgroup:${s.key}`),
      kinemage: ref,
      label: s.name,
      subgroup: s.key,
      visible: s.visible,
    },
    children: [],
  });
  const group = (g: KinemageGroupInfo, frame?: { sequence: FrameSequence; index: number }): Node => {
    const subgroups = g.subgroups.filter((s) => s.listed);
    return {
      row: {
        type: 'group',
        key: id(`group:${g.key}`),
        kinemage: ref,
        label: g.name,
        ...(subgroups.length ? { description: count(subgroups.length, 'subgroup') } : {}),
        group: g.key,
        visible: g.visible,
        ...(frame ? { frame } : {}),
      },
      children: subgroups.map(subgroup),
    };
  };
  const byName = new Map(k.groups.map((g) => [g.key, g]));
  const children: Node[] = [];
  if (k.views.length) {
    children.push({
      row: { type: 'views', key: id('views'), kinemage: ref, label: 'Views', description: `${k.views.length} saved` },
      children: k.views.map((v) => ({
        row: { type: 'view', key: id(`view:${v.key}`), kinemage: ref, label: v.name, view: v.key },
        children: [],
      })),
    });
  }
  for (const f of k.frames) {
    children.push({
      row: {
        type: 'frames',
        key: id(`frames:${f.sequence}`),
        kinemage: ref,
        label: sequenceLabel(f.sequence),
        description: framesDescription(f),
        sequence: f.sequence,
      },
      children: f.groups.flatMap((name, index) => {
        const g = byName.get(name);
        return g ? [group(g, { sequence: f.sequence, index })] : [];
      }),
    });
  }
  const masters = k.masters.filter((m) => m.listed);
  if (masters.length) {
    children.push({
      row: {
        type: 'masters',
        key: id('masters'),
        kinemage: ref,
        label: 'Masters',
        description: `${masters.filter((m) => m.on).length} of ${masters.length} on`,
      },
      children: masters.map((m) => ({
        row: {
          type: 'master',
          key: id(`master:${m.name}`),
          kinemage: ref,
          label: m.name,
          name: m.name,
          visible: m.on,
          ...(m.indent ? { indent: true } : {}),
        },
        children: [],
      })),
    });
  }
  // a `nobutton` group has no row; its subgroups do (v5's panel), at its place
  for (const g of k.groups) {
    if (g.frames) continue;
    if (g.listed) children.push(group(g));
    else for (const sg of g.subgroups) if (sg.listed) children.push(subgroup(sg));
  }
  for (const s of k.subgroups) if (s.listed) children.push(subgroup(s));
  return {
    row: { type: 'kinemage', key: ref, kinemage: ref, label: k.title, description: kinemageDescription(k) },
    children,
  };
}

/** Open until the person closes them: the kinemages, Views, Frames, Masters; groups closed until opened. */
const OpenAtStart = new Set<KinemageRow['type']>(['kinemage', 'views', 'frames', 'masters']);

const sameRow = (a: KinemageRow, b: KinemageRow) => JSON.stringify(a) === JSON.stringify(b);

export class KinemagePanelModel {
  /** Rows the person opened (closed at start) or closed (open at start). */
  readonly #toggled = new State<ReadonlySet<string>>(new Set());
  /** The shown rows, flattened by what is open, kept by key (`keepRows`). */
  readonly rows: ReadonlyState<readonly KinemageRow[]>;
  /** The open rows' keys. */
  readonly expanded: ReadonlyState<ReadonlySet<string>>;
  readonly picked = new State<string | undefined>(undefined);
  /** The work a row's control started, by its key (and `next-frame` for the toolbar's). */
  readonly pending = new Pending<string>();
  /** The frame sequences Next frame steps (one: a press steps it; several: it asks which). */
  readonly steps: ReadonlyState<readonly FrameStep[]>;
  readonly empty: ReadonlyState<boolean>;

  constructor(
    readonly kinemages: ReadonlyState<readonly KinemageInfo[]>,
    readonly run: KinemageRun,
  ) {
    const trees = derive(kinemages, (ks) => ks.map(kinemageNode));
    const isOpen = (r: RowData, toggled: ReadonlySet<string>) => OpenAtStart.has(r.type) !== toggled.has(r.key);
    const keep = keepRows<KinemageRow>((r) => r.key, sameRow);
    this.rows = derive([trees, this.#toggled], (ts, toggled) =>
      keep(
        flattenTree(
          ts,
          (n) => n.children,
          (n) => isOpen(n.row, toggled),
        ).map(
          (f: FlatNode<Node>) =>
            ({
              ...f.node.row,
              level: f.depth + (f.node.row.type === 'master' && f.node.row.indent ? 1 : 0),
              expandable: f.node.children.length > 0,
              posinset: f.posinset,
              setsize: f.setsize,
            }) as KinemageRow,
        ),
      ),
    );
    this.expanded = derive([trees, this.#toggled], (ts, toggled) => {
      const open = new Set<string>();
      const walk = (n: Node) => {
        if (n.children.length && isOpen(n.row, toggled)) open.add(n.row.key);
        n.children.forEach(walk);
      };
      ts.forEach(walk);
      return open;
    });
    this.steps = derive(kinemages, (ks) =>
      ks.flatMap((k) =>
        k.frames.map((f) => ({
          id: `${k.ref}\n${f.sequence}`,
          label: ks.length > 1 ? `${k.title} › ${sequenceLabel(f.sequence)}` : sequenceLabel(f.sequence),
          kinemage: k.ref,
          sequence: f.sequence,
        })),
      ),
    );
    this.empty = derive(kinemages, (ks) => ks.length === 0);
  }

  /** The person opened or closed a row. */
  setOpen(row: KinemageRow, open: boolean) {
    const now = this.expanded.value.has(row.key);
    if (now === open) return;
    const next = new Set(this.#toggled.value);
    if (next.has(row.key)) next.delete(row.key);
    else next.add(row.key);
    this.#toggled.set(next);
  }

  /** Whether the row has an eye. */
  hasEye(row: KinemageRow): row is KinemageRow & { visible: boolean } {
    return row.type === 'master' || row.type === 'group' || row.type === 'subgroup';
  }

  /** Its eye pressed (Space): shown or hidden, a step; busy until the command settles. */
  toggle(row: KinemageRow): Promise<unknown> | undefined {
    if (!this.hasEye(row)) return undefined;
    return this.#run(row.key, ...this.#show(row, !row.visible));
  }

  /**
   * A press: a view is gone to, a frame's group shown as the frame; any row is picked. Returns the work it started.
   */
  pick(row: KinemageRow): Promise<unknown> | undefined {
    this.picked.set(row.key);
    return this.activate(row);
  }

  /** Enter, a double-click: what a press does, without picking. */
  activate(row: KinemageRow): Promise<unknown> | undefined {
    if (row.type === 'view') return this.#run(row.key, Ids.goToView, { view: row.view, kinemage: row.kinemage });
    if (row.type === 'group' && row.frame) return this.#run(row.key, ...this.#frame(row));
    return undefined;
  }

  /** Next frame: the one sequence, or the one given (a choice of `steps`). */
  nextFrame(step?: FrameStep): Promise<unknown> | undefined {
    const s = step ?? (this.steps.value.length === 1 ? this.steps.value[0] : undefined);
    if (!s) return undefined;
    return this.#run('next-frame', Ids.nextFrame, { sequence: s.sequence, kinemage: s.kinemage });
  }

  /** The row's menu (its "…", a right-click): what its press, its eye and its sequence's steps do. */
  menu(row: KinemageRow): KinemageMenuItem[] {
    const items: KinemageMenuItem[] = [];
    const add = (id: string, label: string, icon: string, work: () => unknown) =>
      items.push({ id, label, icon, run: () => void work() });
    if (row.type === 'view') add('go', 'Go to the view', 'camera', () => this.activate(row));
    if (row.type === 'frames') {
      const args = { sequence: row.sequence, kinemage: row.kinemage };
      add('previous', 'Previous frame', 'step-back', () => this.#run(row.key, Ids.previousFrame, args));
      add('next', 'Next frame', 'step-forward', () => this.#run(row.key, Ids.nextFrame, args));
    }
    if (row.type === 'group' && row.frame) add('frame', 'Show this frame', 'film', () => this.activate(row));
    if (this.hasEye(row)) {
      const label = row.type === 'master' ? (row.visible ? 'Turn off' : 'Turn on') : row.visible ? 'Hide' : 'Show';
      add('eye', label, row.visible ? 'eye-off' : 'eye', () => this.toggle(row));
    }
    return items;
  }

  #show(row: KinemageRow, on: boolean): [string, object] {
    if (row.type === 'master') return [Ids.setMaster, { name: row.name, on, kinemage: row.kinemage }];
    const name = row.type === 'group' ? row.group : row.type === 'subgroup' ? row.subgroup : '';
    return [Ids.setGroup, { name, visible: on, kinemage: row.kinemage }];
  }

  #frame(row: KinemageRow & { type: 'group' }): [string, object] {
    const f = row.frame!;
    return [Ids.setFrame, { frame: row.group, sequence: f.sequence, kinemage: row.kinemage }];
  }

  #run(key: string, id: string, args: object) {
    return this.pending.run(key, () => this.run(id, args));
  }
}
