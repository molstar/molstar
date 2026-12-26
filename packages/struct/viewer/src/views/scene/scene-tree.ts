/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's tree as data (viewer › Scene › Tree), headless: the rows of `plugin.models.scene` flattened by what is open
// (each structure with its trajectory row, Entities (lazy), Sequence, Components with their representations, Other
// with its extensions' rows; then Volumes, Particles (each list with its frame row), Shapes, Measurements, Focus), the
// first few of a long list and "Show all (N)", a Loading row in a lazy group, the search's matches; each row's label,
// facts, eye, own-look dot and menu, every action a command run as the person's. The view draws it (`scene-view.tsx`).

import { SceneCode } from './scene-code.js';
import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { OwnAction } from '@molstar/ui/components/action/action';
import {
  type Ref,
  type SceneNode,
  type StructPlugin,
  type StructResult,
  sceneDisplayLabels,
} from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';
import { FocusKey, hasFocus, SceneFocus } from './scene-focus.js';
import { loadOf, LoadPlaces } from './scene-load.js';
import { placeKey, placeOf, SceneOther, type OtherItem, type SceneOtherHost, sameItem } from './scene-other.js';
import { bandShownFor, hasSequenceNode, sequenceFacts, toggleBand } from '../sequence/sequence-menu.js';
import { FramedStructures } from '../trajectory/frame-rows.js';
import { GroupIcons, GroupLabels, isEntitiesRow, nodeIcon, SectionLabels, Sections } from './scene-labels.js';
import { densityKey } from '../volume/volume-words.js';
import { SceneVolumes } from './scene-density.js';
import { SceneParticles } from '../particles/scene-particles.js';
import type { TxField, TxSent, TxSpec } from '@molstar/ui/commands/transactions';
import { SceneRowActions } from './row-action-parts.js';
import { changedParts, RowActions, type RowItem, rowKind, type RowsOn } from './row-actions.js';
import { DefaultPieces, type Pieces } from '../../pieces.js';
import { sayGesture } from '../../gesture-words.js';
import { inCascade, SceneCascade } from './scene-cascade.js';
import { delayed, type WaitTimers } from '../delayed.js';
import { BusyAfterMs } from '../../status.js';
import type { Reveal } from '../reveal-row.js';
import { pickedOf, ScenePicking } from './scene-pick.js';
import type { SceneGroup, SceneRow } from './scene-row.js';
import type { EditRunOptions } from '../run-options.js';

export { GroupLabels, nodeIcon, SectionLabels } from './scene-labels.js';

export type { SceneGroup, SceneRow, SceneSection } from './scene-row.js';

export interface SceneTreeHost extends SceneOtherHost {
  readonly plugin: StructPlugin;
  /** Runs a command as the person's (the viewer's `run`). */
  run(id: string, args?: object, options?: EditRunOptions): Promise<StructResult>;
  /** The first children of a long list shown before Show all (default 8, EC-35). */
  readonly showAllAfter?: number;
  /** Extensions' actions on a row, after its own (viewer › Places, Menu rows). */
  rows?(row: SceneRow, node: SceneNode | undefined): readonly RowItem[];
  /** The rows' actions as the host's overrides leave them (viewer › Composition, Pieces). */
  readonly pieces?: Pieces;
  /** How long a node is pending before its row says "loading" (the status bridge's `busyAfterMs`, 1,000 ms). */
  readonly pendingAfterMs?: number;
  /** The timers that wait runs on (a test's fake ones). */
  readonly timers?: WaitTimers;
}

/**
 * Rows open until the person closes them: a structure, its Components and Extras, each component, a section, a volume, a particle
 * list, a Density.
 */
const OpenByDefault = (r: SceneRow) =>
  (r.type === 'section' && r.section !== 'focus') ||
  (r.type === 'group' && (r.group === 'components' || r.group === 'other')) ||
  (r.type === 'node' && r.level === 0) ||
  (r.type === 'node' && (r.kind === 'component' || r.kind === 'volume' || r.kind === 'particles')) ||
  r.type === 'density';

const sameRow = (a: SceneRow, b: SceneRow) =>
  a.type === b.type &&
  a.level === b.level &&
  a.expandable === b.expandable &&
  a.count === b.count &&
  a.recent?.key === b.recent?.key &&
  sameItem(a.place, b.place);

const count = (n: number) => n.toLocaleString('en-US');
const plural = (n: number, one: string, many = `${one}s`) => `${count(n)} ${n === 1 ? one : many}`;

/** The tree's model (viewer › Scene › Tree). */
export class SceneTreeModel {
  readonly #rows = new State<readonly SceneRow[]>([]);
  readonly #expanded = new State<ReadonlySet<string>>(new Set());
  readonly #labels = new State<ReadonlyMap<Ref, string>>(new Map());
  /** The rows the person opened or closed (others take their default). */
  readonly #open = new Map<string, boolean>();
  readonly #showAll = new Set<string>();
  /** The structures come while others load: a row each until all are there. */
  readonly #folded = new Set<Ref>();
  /** The structures shown by the last pass. */
  #shown: ReadonlySet<Ref> | undefined;
  /** The loads' rows, those that ended kept while others load. */
  readonly #loadPlaces = new LoadPlaces();
  /** What a flatten read: told, the rows are made again (one pass for a burst of changes). */
  readonly #watched = new Map<ReadonlyState<unknown>, () => void>();
  readonly #lists = new Map<string, ReadonlyState<readonly SceneNode[]>>();
  readonly #factStates = new Map<Ref, ReturnType<SceneTreeModel['factsOf']>>();
  /** Which structures have frames (the frame row's), followed per structure and let go when one goes. */
  readonly framed: FramedStructures;
  /** What the flatten in progress read: the rest is let go after it. */
  #touched = new Set<ReadonlyState<unknown>>();
  readonly #kept = new Map<string, SceneRow>();
  /** The top-level nodes and the focus's row of the last pass (`#followMade`). */
  #seen: ReadonlySet<string> = new Set();
  /** The list each lazy row (an entity, a chain) came from: such rows are no scene model nodes. */
  readonly #lazyLists = new Map<Ref, ReadonlyState<readonly SceneNode[]>>();
  readonly #lazyNodes = new Map<Ref, ReadonlyState<SceneNode | undefined>>();
  readonly #types = new State<readonly { value: string; label: string }[]>([]);
  /** The types a component's Add representation offers (read once from a representation's definition). */
  readonly types = this.#types.asReadonly;
  /** What the rows' menus and the inspector's bar read (viewer › Scene › Tree › Actions). */
  readonly #actions: RowActions;
  #typesAsked = false;
  #dirty = false;
  #disposed = false;

  /** The shown rows. */
  readonly rows: ReadonlyState<readonly SceneRow[]> = this.#rows.asReadonly;
  /** The open rows' keys (the chevrons follow it). */
  readonly expanded: ReadonlyState<ReadonlySet<string>> = this.#expanded.asReadonly;
  /** The search's text: non-empty, the rows are its matches (EC-36: what a lazy group computed too). */
  readonly query = new State('');
  /** The search field shows in the toolbar's place. */
  readonly searching = new State(false);
  /** The component whose label is being edited. */
  readonly renaming = new State<Ref | undefined>(undefined);
  /** The picked row: the node the inspector shows. The view's state (per Scene view), never the plugin's. */
  readonly picked: ReadonlyState<Ref | undefined>;
  readonly #picking: ScenePicking;
  /** Nothing loaded, or a search with no match: the view's empty states. */
  readonly empty: ReadonlyState<'nothing' | 'no-match' | undefined>;
  /** The focus, with the focus feature (viewer › Scene › Focus). */
  readonly focus: SceneFocus | undefined;
  /** The row kinds' chunks, and what says one did not load. */
  readonly code: SceneCode;
  /** The volume and Density rows, from their chunks (viewer › Volume › Rows). */
  readonly volumes: SceneVolumes;
  /** The particle rows, from their chunk, and the lists' frame rows (viewer › Particles › Rows). */
  readonly particles: SceneParticles;
  /** The extensions' rows of each Other group, from their chunk (viewer › Scene › Other rows). */
  readonly other: SceneOther;
  /** The parent rows' eyes as a cascade (viewer › Scene › Tree). */
  readonly #cascade = new SceneCascade();

  constructor(readonly host: SceneTreeHost) {
    const { scene } = host.plugin.models;
    this.#actions = new RowActions(changedParts(SceneRowActions, host.pieces ?? DefaultPieces));
    this.focus = hasFocus(host.plugin) ? new SceneFocus(host) : undefined;
    // a chunk arrived: every row drawn anew (its words, facts and marks are the chunk's from now on)
    const arrived = () => {
      this.#kept.clear();
      this.#invalidate();
    };
    this.code = new SceneCode(host.plugin);
    this.volumes = new SceneVolumes(host, this.code, arrived);
    this.particles = new SceneParticles(host, this.code, arrived);
    this.other = new SceneOther(host, this.code, arrived);
    this.framed = new FramedStructures(host.plugin);
    this.#picking = new ScenePicking(this);
    this.picked = this.#picking.picked;
    this.pickedLabel = derive([this.picked, this.#rows, this.#labels, scene.roots], (picked) => {
      const row = picked === undefined ? undefined : this.rowOf(picked);
      return row && this.label(row).value;
    });
    this.empty = derive([scene.roots, this.#rows, this.query], (roots, rows, q) =>
      roots.length === 0 && !rows.length && !q.trim()
        ? 'nothing'
        : rows.length === 0 && q.trim()
          ? 'no-match'
          : undefined,
    );
    this.#flatten();
    this.#madeRows.clear();
    this.#runs = host.plugin.events.command.subscribe((e) => {
      // a read ends no run that makes a row
      if (!e.result.ok || !e.result.result?.changed) return;
      this.#byPerson = e.origin === 'person';
      // its row is listed already, or comes with the pass that waits
      if (!this.#dirty) this.#tellMade();
    });
  }

  get #scene() {
    return this.host.plugin.models.scene;
  }

  #watch(state: ReadonlyState<unknown>) {
    this.#touched.add(state);
    if (this.#watched.has(state)) return;
    this.#watched.set(
      state,
      listen(state, () => this.#invalidate()),
    );
  }

  #invalidate() {
    if (this.#dirty || this.#disposed) return;
    this.#dirty = true;
    queueMicrotask(() => {
      this.#dirty = false;
      if (!this.#disposed) this.#flatten();
    });
  }

  /** The children list of a node (a group's), its state cached (a lazy group starts on its first read). */
  #children(id: Ref, group?: string): readonly SceneNode[] {
    const key = group ? `${id}\0${group}` : id;
    let list = this.#lists.get(key);
    if (!list) {
      list = this.#scene.children(id, group);
      this.#lists.set(key, list);
    }
    this.#watch(list);
    if (group === 'entities' || this.#lazyLists.has(id)) for (const n of list.value) this.#lazyLists.set(n.id, list);
    return list.value;
  }

  isOpen(row: SceneRow): boolean {
    // Focus opens by itself while something is focused (closed, its entries are not read)
    const focused = row.section === 'focus' && !!this.focus?.current.value;
    return this.#open.get(row.key) ?? (focused || (OpenByDefault(row) && !this.#folded.has(row.key)));
  }

  /** The rows again, now (the view and the tests call it after a change they made). */
  #flatten() {
    const { loads } = this.host.plugin.models;
    const all = this.#scene.roots.value;
    // what a load builds is not here until it is over: its row is the place of it (viewer › Scene › Tree, Loads)
    const roots = loads.shown(all);
    this.#watch(loads.state);
    this.#watch(this.#scene.roots);
    if (!roots) return;
    const loadPlaces = this.#loadPlaces.next(loads.state.value, this.#foldCome(roots));
    this.#touched = new Set([loads.state, this.#scene.roots]);
    // a node gone takes its pending wait with it (its subscription and timer), not kept until dispose
    for (const [id, p] of this.#pendings) if (!this.#scene.node(id).value && this.#pendings.delete(id)) p.stop();
    const out: SceneRow[] = [];
    const open = new Set<string>();
    const labels = new Map<Ref, string>();
    const scene = this.#scene;
    this.volumes.need(all);
    this.particles.need(all);
    const q = this.query.value.trim().toLowerCase();
    const row = (r: SceneRow) => {
      const old = this.#kept.get(r.key);
      const kept = old && sameRow(old, r) ? old : r;
      out.push(kept);
      if (kept.expandable && this.isOpen(kept)) open.add(kept.key);
      return kept.expandable && this.isOpen(kept);
    };
    const name = (list: readonly SceneNode[]) => {
      for (const [id, label] of sceneDisplayLabels(list)) labels.set(id, label);
    };
    /** A list under `key`, its first few unless shown in full, each node and what is under it. */
    const list = (key: string, nodes: readonly SceneNode[], level: number, under: (n: SceneNode) => void) => {
      name(nodes);
      const first = this.host.showAllAfter ?? 8;
      const all = this.#showAll.has(key);
      const limit = all ? nodes.length : first;
      for (let i = 0; i < nodes.length && i < limit; i++) under(nodes[i]);
      if (nodes.length > limit)
        row({ type: 'show-all', key: `${key}:all`, level, expandable: false, list: key, count: nodes.length });
      // shown in full: the way back to its first few (the author: "now ability to collapse subtree once show more was
      // clicked")
      else if (all && nodes.length > first)
        row({
          type: 'show-all',
          key: `${key}:fewer`,
          level,
          expandable: false,
          list: key,
          count: nodes.length,
          fewer: true,
        });
    };
    const node = (n: SceneNode, level: number) => {
      if (n.kind === 'representation') this.#askTypes(n.id);
      const kids = n.kind === 'structure' ? [] : this.#children(n.id);
      // a particle list's frame row first under it, while it has frames (viewer › Particles › Rows)
      const framed = n.kind === 'particles' && this.particles.hasFrames(n.id, (st) => this.#watch(st));
      const expandable = n.kind === 'structure' || kids.length > 0 || framed;
      if (!row({ type: 'node', key: n.id, id: n.id, kind: n.kind, level, expandable })) return;
      if (framed) group(n.id, 'frames', level + 1, false);
      if (n.kind === 'structure') structure(n, level + 1);
      else list(n.id, kids, level + 1, (c) => node(c, level + 1));
    };
    const group = (structure: Ref, g: SceneGroup, level: number, expandable: boolean) =>
      row({ type: 'group', key: `${structure}/${g}`, level, expandable, group: g, structure });
    const structure = (s: SceneNode, level: number) => {
      const facts = this.#facts(s.id);
      // the frame row first, while it has frames (viewer › Trajectory; EC-110: one frame, no row)
      if (this.framed.has(s.id, (st) => this.#watch(st))) group(s.id, 'trajectory', level, false);
      if (group(s.id, 'entities', level, true)) {
        const state = scene.group(s.id, 'entities');
        this.#watch(state);
        const entities = this.#children(s.id, 'entities');
        if (state.value.state !== 'ready' && entities.length === 0) {
          row({ type: 'loading', key: `${s.id}/entities:loading`, level: level + 1, expandable: false });
        } else list(`${s.id}/entities`, entities, level + 1, (e) => node(e, level + 1));
      }
      if (hasSequenceNode(this.host.plugin, facts)) group(s.id, 'sequence', level, false);
      const components = this.#children(s.id, 'components');
      if (group(s.id, 'components', level, components.length > 0)) {
        list(`${s.id}/components`, components, level + 1, (c) => node(c, level + 1));
      }
      // a structure's Density (viewer › Volume › Rows): offered, on or failed; its channels under it
      const all = this.#children(s.id, 'other');
      const places = this.other.items(s.id, (st) => this.#watch(st));
      // the node a row owns is that row (viewer › Scene › Other rows, One row), not listed again
      const mine = this.other.owned(s.id, places, (st) => this.#watch(st));
      const listed = mine.size ? all.filter((n) => !mine.has(n.id)) : all;
      const { other, density, streamed } = this.volumes.density?.split(
        s,
        listed,
        facts !== 'pending' && !!facts.densityMap,
        (st) => this.#watch(st),
      ) ?? {
        other: listed,
        streamed: false,
      };
      if ((other.length || streamed || places.length) && group(s.id, 'other', level, true)) {
        list(`${s.id}/other`, other, level + 1, (c) => node(c, level + 1));
        if (streamed) {
          const channels = density ? this.#children(density.id) : [];
          const d = {
            type: 'density',
            key: densityKey(s.id),
            level: level + 1,
            expandable: channels.length > 0,
            structure: s.id,
          } as const;
          if (row(density ? { ...d, id: density.id } : d))
            list(density!.id, channels, level + 2, (c) => node(c, level + 2));
        }
        for (const p of places) {
          const key = placeKey(s.id, p.entry.id);
          // a tree row is data, nothing under it (viewer › Scene › Other rows)
          row({ type: 'place', key, expandable: false, level: level + 1, structure: s.id, place: p });
        }
      }
    };
    if (q) {
      this.#search(
        q,
        roots,
        (n) => row({ type: 'node', key: n.id, id: n.id, kind: n.kind, level: 0, expandable: false }),
        name,
        (s, p) =>
          row({ type: 'place', key: placeKey(s, p.entry.id), level: 0, expandable: false, structure: s, place: p }),
      );
    } else {
      const structures = roots.filter((n) => n.kind === 'structure');
      name(structures);
      for (const s of structures) node(s, 0);
      // what loads, where it will be (viewer › Scene › Tree, Loads)
      for (const { id, ended } of loadPlaces) {
        const type = ended === undefined ? 'load' : 'load-ended';
        row({ type, key: `${type}:${id}`, level: 0, expandable: false, load: id });
      }
      for (const [section, , kinds] of Sections) {
        // a shape a row owns (the unit cell) is that row's, not listed again
        const members = roots.filter((n) => kinds.includes(n.kind) && !n.owned);
        if (!members.length) continue;
        const key = `section:${section}`;
        if (row({ type: 'section', key, level: 0, expandable: true, section, count: members.length })) {
          list(key, members, 1, (m) => node(m, 1));
        }
      }
      this.focus?.rows({ row, watch: (s) => this.#watch(s) });
    }
    this.#syncCascade(roots);
    this.#kept.clear();
    for (const r of out) this.#kept.set(r.key, r);
    this.#followMade(roots, out);
    this.framed.keep(roots.map((n) => n.id));
    this.other.keep(roots.filter((n) => n.kind === 'structure').map((n) => n.id));
    this.particles.keep(roots);
    // what this pass did not read (a closed group, a removed node) is let go
    for (const [state, stop] of this.#watched) {
      if (this.#touched.has(state)) continue;
      stop();
      this.#watched.delete(state);
    }
    for (const [key, list] of this.#lists) if (!this.#touched.has(list)) this.#lists.delete(key);
    for (const [key, facts] of this.#factStates) if (!this.#touched.has(facts)) this.#factStates.delete(key);
    this.#labels.set(labels);
    this.#expanded.set(open);
    this.#rows.set(out);
    if (!q) this.other.rows?.keep(new Set(this.#kept.keys()));
    // an other row gone (its `when` false, its structure removed): unpicked, its body unmounts (EC-222, EC-224)
    const picked = this.picked.value;
    if (!q && placeOf(picked) && !this.#kept.has(picked!)) this.pickNode(undefined);
  }

  /**
   * A structure come while others load is one row, opened when none is on its way: its rows would push the others' ✕
   * from under the pointer. Answers how many came.
   */
  #foldCome(roots: readonly SceneNode[]): number {
    const structures = roots.filter((n) => n.kind === 'structure').map((n) => n.id);
    const isLoading = this.host.plugin.models.loads.state.value.some((l) => l.state !== 'failed');
    if (!isLoading) this.#folded.clear();
    const came = this.#shown ? structures.filter((id) => !this.#shown!.has(id)) : [];
    if (isLoading) for (const id of came) this.#folded.add(id);
    this.#shown = new Set(structures);
    return came.length;
  }

  /** What rows this pass added that a person's act makes; a structure come with them (a load, a session) makes none. */
  #followMade(roots: readonly SceneNode[], rows: readonly SceneRow[]) {
    if (this.query.value.trim()) return;
    const ids = new Set<string>();
    let loaded = false;
    for (const n of roots) {
      ids.add(n.id);
      if (n.kind === 'structure' && !this.#seen.has(n.id)) loaded = true;
      if (n.kind === 'measurement' && !this.#seen.has(n.id)) this.#madeRows.add(n.id);
    }
    if (rows.some((r) => r.key === FocusKey)) {
      ids.add(FocusKey);
      if (!this.#seen.has(FocusKey)) this.#madeRows.add(FocusKey);
    }
    this.#seen = ids;
    if (loaded) this.#madeRows.clear();
    if (this.#byPerson) this.#tellMade();
  }

  /** The row a person's run made told once, when it is one; a script's forgotten. */
  #tellMade() {
    const [key, more] = this.#madeRows;
    this.#madeRows.clear();
    if (this.#byPerson && key !== undefined && more === undefined) this.made.set({ key });
    this.#byPerson = false;
  }

  /** The cascade of the parent rows' eyes, from the lists and nodes this pass watches. */
  #syncCascade(roots: readonly SceneNode[]) {
    this.#cascade.sync(roots, {
      children: (id, group) => this.#children(id, group),
      node: (id) => {
        const state = this.node(id);
        this.#watch(state);
        return state.value;
      },
    });
  }

  /** The matches of a search, in tree order: every node, and the rows a lazy group computed (EC-36). */
  #search(
    q: string,
    roots: readonly SceneNode[],
    hit: (n: SceneNode) => void,
    name: (list: readonly SceneNode[]) => void,
    place: (structure: Ref, item: OtherItem) => void,
  ) {
    const visit = (nodes: readonly SceneNode[]) => {
      name(nodes);
      for (const n of nodes) {
        if (n.label.toLowerCase().includes(q)) hit(n);
        const kids = this.#children(n.id);
        if (n.kind === 'structure') {
          const places = this.other.items(n.id, (st) => this.#watch(st));
          const mine = this.other.owned(n.id, places, (st) => this.#watch(st));
          visit(kids.filter((k) => !mine.has(k.id)));
          for (const p of places) if ((p.entry.label ?? '').toLowerCase().includes(q)) place(n.id, p);
        } else visit(kids);
        if (n.kind === 'structure' && this.#lists.has(`${n.id}\0entities`)) visit(this.#children(n.id, 'entities'));
      }
    };
    visit(roots);
  }

  #facts(structure: Ref) {
    let facts = this.#factStates.get(structure);
    if (!facts) {
      facts = this.factsOf(structure);
      this.#factStates.set(structure, facts);
    }
    this.#watch(facts);
    return facts.value;
  }

  /** A structure's facts (counted off the frame; `pending` until then). */
  factsOf(structure: Ref) {
    return this.#scene.facts(structure);
  }

  // --- the person's actions ---

  setOpen(row: SceneRow, open: boolean) {
    if (this.isOpen(row) === open) return;
    this.#open.set(row.key, open);
    this.#flatten();
  }

  /** Show all of a long list (it stays open after a search). */
  showAll(list: string) {
    this.#showAll.add(list);
    this.#flatten();
  }

  /** Show fewer: a list shown in full back to its first few. */
  showFewer(list: string) {
    if (!this.#showAll.delete(list)) return;
    this.#flatten();
  }

  search(text: string) {
    if (text === this.query.value) return;
    this.query.set(text);
    this.#flatten();
  }

  closeSearch() {
    this.searching.set(false);
    this.search('');
  }

  /** A click on a row: it is picked (the inspector shows it), and stays so on another click; Show all shows the rest. */
  pick(row: SceneRow) {
    const id = pickedOf(row);
    if (id !== undefined) {
      this.pickNode(id);
      if (row.type === 'place') this.other.rows?.picked(row);
    } else if (row.type === 'show-all') {
      if (row.fewer) this.showFewer(row.list!);
      else this.showAll(row.list!);
    } else if (row.focus === 'recent-fold') this.setOpen(row, !this.isOpen(row));
  }

  /** Picks a node by id (`undefined`: none); it is unpicked when it goes (EC-37). */
  pickNode(id: Ref | undefined) {
    this.#picking.pickNode((id && this.other.rowOf(id)) ?? id);
  }

  /**
   * The row a person's act added below the structures (a measurement, the focus): one, by one run. The view brings it
   * into view unless the person is at the tree (viewer › Scene › Tree). A load's or a script's rows are none.
   */
  readonly made = new State<{ readonly key: string } | undefined>(undefined);
  /** A person's run ended with a pass waiting: the row that pass lists is its. */
  #byPerson = false;
  /** Such rows added since the last run ended. */
  readonly #madeRows = new Set<string>();
  readonly #runs: { unsubscribe(): void };

  /** The row to bring into view (one picked from elsewhere, not pressed). */
  readonly reveal: Reveal = new State<{ readonly key: string } | undefined>(undefined);

  /** The words of the picked row (what Back returns to), none while it has no row. */
  readonly pickedLabel: ReadonlyState<string | undefined>;

  /** Picks a node from elsewhere (the state tree): its row is brought into view. */
  pickAndReveal(id: Ref) {
    this.pickNode(id);
    const key = this.picked.value;
    if (key !== undefined) this.reveal.set({ key });
  }

  /** Escape: nothing picked. */
  unpick() {
    this.pickNode(undefined);
  }

  /**
   * A double-click (never Enter, which picks): the camera to the row's target (`focus.set`); a row with no target, its
   * own view.
   */
  activate(row: SceneRow) {
    this.#picking.activate(row);
  }

  /** The row of a key among the shown ones (the view's one pointer listener finds a row by it). */
  rowOf(key: string): SceneRow | undefined {
    return this.#kept.get(key);
  }

  /**
   * What the command menu's families act on: the picked node's structure, none for all (viewer › Scene › Toolbar).
   */
  familyTarget(group: string): string | undefined {
    return this.#picking.familyTarget(group);
  }

  /** The types a component's Add representation offers: a representation's definition read once (`scene.read-node`). */
  #askTypes(ref: Ref) {
    if (this.#typesAsked || !this.#has('scene.read-node')) return;
    this.#typesAsked = true;
    const commands = this.host.plugin.commands as unknown as {
      run(id: string, args: object): Promise<StructResult<{ definition: Record<string, unknown> } | null>>;
    };
    void commands.run('scene.read-node', { node: ref }).then((r) => {
      const type = r.ok
        ? (r.value?.definition.type as { select?: { options: [string, string][] } } | undefined)
        : undefined;
      if (type?.select) this.#types.set(type.select.options.map(([value, label]) => ({ value, label })));
      else this.#typesAsked = false;
    });
  }

  /** The plugin has this command. */
  has(id: string) {
    return this.#has(id);
  }

  #has(id: string) {
    return this.host.plugin.commands.get(id) !== undefined;
  }

  /** The atoms a row stands for, as a target (`@<node>`; a representation's: its component's). */
  target(row: SceneRow): string | undefined {
    if (row.type === 'group' && row.group === 'components') return `@${row.structure}`;
    if (row.type !== 'node') return undefined;
    const n = this.#get(row.id!);
    if (!n) return undefined;
    if (n.kind === 'representation' && n.parent) return `@${n.parent}`;
    if (n.kind === 'structure' || n.kind === 'component' || isEntitiesRow(n.kind)) return `@${n.id}`;
    return undefined;
  }

  /** The pointer over a row lights what it stands for (`hover.set` on the scene's surface); none, cleared. */
  hover(row: SceneRow | undefined) {
    const target = row && this.target(row);
    if (target) void this.host.run('hover.set', { target, surface: 'scene' });
    else void this.host.run('hover.clear', { surface: 'scene' });
  }

  // --- what a row shows ---

  /** A row's node, a lazy row's too (read from its list). */
  node(id: Ref): ReadonlyState<SceneNode | undefined> {
    const list = this.#lazyLists.get(id);
    if (!list) return this.#scene.node(id);
    let state = this.#lazyNodes.get(id);
    if (!state) {
      state = derive(list, (l) => l.find((n) => n.id === id));
      this.#lazyNodes.set(id, state);
    }
    return state;
  }

  #get(id: Ref): SceneNode | undefined {
    return this.node(id).value;
  }

  /** Why the place of a load that ended still stands ("stopped"). */
  endedOf(row: SceneRow): string {
    return this.#loadPlaces.get(row.load!)?.ended ?? '';
  }

  /** The label as the row shows it: same names told apart (EC-32, EC-33). */
  label(row: SceneRow): ReadonlyState<string> {
    if (row.type === 'focus') return this.focus!.label(row);
    if (row.type === 'group') return new State(GroupLabels[row.group!]);
    if (row.type === 'section') return new State(SectionLabels[row.section!]);
    if (row.type === 'show-all') return new State(row.fewer ? 'Show fewer' : `Show all (${count(row.count!)})`);
    if (row.type === 'loading') return new State('Loading…');
    if (row.type === 'load') return derive(loadOf(this.host.plugin, row.load!), (l) => l?.label ?? '');
    if (row.type === 'load-ended') return new State(this.#loadPlaces.get(row.load!)?.label ?? '');
    if (row.type === 'density') return new State('Density');
    if (row.type === 'place') return new State(row.place!.entry.label ?? '');
    const node = this.node(row.id!);
    return (
      this.particles.label(row) ??
      this.volumes.label(row, node) ??
      derive([this.#labels, node], (labels, n) => labels.get(row.id!) ?? n?.label ?? '')
    );
  }

  /** The label with a structure's number before it, while numbers are of use (plugin › Scene › Numbers). */
  numbered(row: SceneRow): ReadonlyState<string> {
    const label = this.label(row);
    if (row.type !== 'node' || row.kind !== 'structure') return label;
    const scene = this.#scene;
    return derive([label, scene.numbersShown, scene.roots], (l, shown) => {
      const number = shown ? scene.numberOf(row.id!) : undefined;
      return number === undefined ? l : `#${number} ${l}`;
    });
  }

  /**
   * What a row's eye names: the label, with the parent's after it where the parent is no structure (a representation's
   * label repeats under each component: "Ball & Stick, Ligand"), and, while there are several structures, the
   * structure's (its display label, which tells same names apart: "Polymer, 1CBS (2)"), so no two eyes share a name.
   */
  eyeName(row: SceneRow): ReadonlyState<string> {
    const label = this.label(row);
    const node = row.type === 'node' && row.id ? this.#get(row.id) : undefined;
    const parent = node?.parent;
    const parentNode = parent ? this.#get(parent) : undefined;
    const viaParent = parent && parentNode?.kind !== 'structure' ? this.node(parent) : undefined;
    // the structure above: a group's, an Other row's and Density's own, a node's up its chain
    let structure: Ref | undefined = node ? undefined : row.structure;
    for (
      let up: SceneNode | undefined = parentNode;
      !structure && up;
      up = up.parent ? this.#get(up.parent) : undefined
    )
      if (up.kind === 'structure') structure = up.id;
    if (!viaParent && !structure) return label;
    const structureState = structure ? this.node(structure) : undefined;
    return derive(
      [label, this.#labels, viaParent ?? this.#scene.roots, structureState ?? this.#scene.roots, this.#scene.roots],
      (l, labels, p, st, roots) => {
        const parts = [l];
        const up = viaParent ? (p as SceneNode | undefined) : undefined;
        const named = up && parent ? (labels.get(parent) ?? up.label) : undefined;
        if (named) parts.push(named);
        const many = (roots as readonly SceneNode[]).filter((n) => n.kind === 'structure').length > 1;
        if (many && structure) {
          const s = labels.get(structure) ?? (st as SceneNode | undefined)?.label;
          if (s) parts.push(s);
        }
        return parts.join(', ');
      },
    );
  }

  /** The facts on the label's line (B6): a structure's counts, a group's size, a node's state. */
  facts(row: SceneRow): ReadonlyState<string> {
    if (row.type === 'focus' || (row.type === 'section' && row.section === 'focus')) return this.focus!.facts(row);
    if (row.type === 'section') return new State(count(row.count!));
    if (row.type === 'group' && row.group === 'trajectory') {
      return derive(this.factsOf(row.structure!), (f) => (f === 'pending' ? '' : plural(f.models, 'model')));
    }
    if (row.type === 'group' && row.group === 'components') {
      return derive(this.#scene.children(row.structure!, 'components'), (c) => (c.length ? count(c.length) : ''));
    }
    if (row.type === 'group' && row.group === 'sequence') {
      return sequenceFacts(this.host.plugin, this.host.plugin.models.sequence, row.structure!);
    }
    const own = this.particles.facts(row) ?? this.volumes.facts(row);
    if (own || row.type !== 'node') return own ?? new State('');
    const node = this.#scene.node(row.id!);
    if (node.value?.kind === 'structure') {
      return derive([this.factsOf(row.id!), node], (f, n) =>
        n?.state === 'error'
          ? 'failed'
          : f === 'pending'
            ? ''
            : [plural(f.atoms, 'atom'), plural(f.chains.length, 'chain')].join(' · '),
      );
    }
    // pending says "loading" only past the wait (a hide, a show, a quick update never flash it)
    const loading = this.#pending(row.id!);
    return derive([node, loading], (n, l) =>
      n?.fetch
        ? `${n.fetch.label} · ${n.fetch.state}`
        : n?.state === 'error'
          ? 'failed'
          : n?.state === 'pending' && l
            ? 'loading'
            : '',
    );
  }

  readonly #pendings = new Map<Ref, { readonly state: ReadonlyState<boolean>; stop(): void }>();

  /** Whether a node has been pending past the wait (`pendingAfterMs`): one per node, kept while the node is. */
  #pending(id: Ref): ReadonlyState<boolean> {
    let p = this.#pendings.get(id);
    if (!p) {
      const pending = derive(this.#scene.node(id), (n) => n?.state === 'pending');
      p = delayed(pending, this.host.pendingAfterMs ?? BusyAfterMs, this.host.timers);
      this.#pendings.set(id, p);
    }
    return p.state;
  }

  /**
   * The row's eye as the key it edits (ui commands §4.8): at what was asked in the press's own flush, turned back by a
   * press on its way, back with its reason when it failed; undefined for a row with no eye. Every place that draws it
   * reads the one key. A parent's (the Components group, a component, a volume, a particle list) reads shown only while
   * everything under it is shown (ui tree §2).
   */
  eye(row: SceneRow): OwnAction | undefined {
    if (row.type === 'place') return this.other.rows?.switchOf(row);
    const spec = this.#eyeSpec(row);
    return spec && this.host.plugin.commands.transactions.action({ label: this.eyeName(row) }, spec);
  }

  /** Whether what the row stands for is shown, as its eye reads; undefined for a row with no eye. */
  visible(row: SceneRow): ReadonlyState<boolean> | undefined {
    return this.eye(row)?.on as ReadonlyState<boolean> | undefined;
  }

  #cascaded(row: SceneRow): boolean {
    return inCascade(row.type === 'node' ? row.kind : undefined, row.type === 'group' ? row.group : undefined);
  }

  /** Whether the row itself draws, whatever is under it: what dims a row (a hidden object). */
  own(row: SceneRow): ReadonlyState<boolean> | undefined {
    // an Entities row draws while any of its atoms does
    if (row.type === 'node' && isEntitiesRow(row.kind!))
      return derive(this.node(row.id!), (n) => !!n && (n.visible || !!n.partly));
    if (!this.#cascaded(row)) return this.visible(row);
    if (row.type === 'node') return derive(this.node(row.id!), (n) => !!n?.visible);
    // no components: no eye
    if (!row.expandable) return undefined;
    return derive(this.#scene.children(row.structure!, 'components'), (c) => c.some((n) => n.visible));
  }

  /** What a press of the row's eye edits: each kind's key, what it reads and the command it sends. */
  #eyeSpec(row: SceneRow): TxSpec<boolean> | undefined {
    const { plugin } = this.host;
    const run = (id: string, args: object, o: EditRunOptions) => this.host.run(id, args, o);
    if (this.#cascaded(row)) {
      if (row.type === 'group' && !row.expandable) return undefined;
      return {
        key: `cascade:${row.key}/visible`,
        read: derive(this.#cascade.shown, (s) => s.has(row.key)),
        // its signal is not read: half of the rows shown would be neither
        send: (show, { gesture }) =>
          this.#cascade.run(run, this.#scene, row.key, show, gesture, () =>
            sayGesture(
              plugin,
              gesture,
              // as the plugin words it: a node's label quoted, the Components group as its structure's components
              row.type === 'group'
                ? `${show ? 'Shown' : 'Hidden'} the components of '${this.#get(row.structure!)?.label ?? ''}'`
                : `${show ? 'Shown' : 'Hidden'} '${this.label(row).value}'`,
            ),
          ),
      };
    }
    if (row.type === 'group' && row.group === 'sequence') {
      // the band shows this structure (and some style): the eye shows or hides the band
      const { sequence } = plugin.models;
      const shown = bandShownFor(sequence, row.structure!);
      return {
        key: `band:${row.structure}/visible`,
        read: shown,
        send: (show, o) =>
          shown.value === show
            ? Promise.resolve({ ok: true })
            : (toggleBand(sequence, (id, args) => this.host.run(id, args, o), row.structure!) as Promise<TxSent>),
      };
    }
    const volume = this.volumes.eyeSpec(row);
    if (volume !== false) return volume;
    if (row.type !== 'node') return undefined;
    const id = row.id!;
    if (!isEntitiesRow(row.kind!)) return this.#scene.eyeSpec(id, () => ({ run }));
    return {
      key: `contents:${id}/visible`,
      read: derive(this.node(id), (n) => !!n?.visible),
      send: (visible, o) =>
        run('contents.set-visibility', { structure: this.#scene.structureOf(id), target: `@${id}`, visible }, o),
    };
  }

  /** A row's color mark (a volume representation's, a density channel's): none for the rest. */
  color(row: SceneRow): ReadonlyState<string | undefined> | undefined {
    return this.particles.color(row) ?? this.volumes.color(row);
  }

  /** That color as its mark sets it, in place (made where it is drawn). */
  colorField(row: SceneRow): TxField<number> | undefined {
    return this.particles.colorField(row) ?? this.volumes.colorField(row);
  }

  /** A warning's cause: the list its failed target is of, picked (its Targets say more). */
  toCause(row: SceneRow) {
    const list = row.kind === 'particles' ? row.id : this.#get(row.id!)?.parent;
    this.pickNode(list);
  }

  /** A row's warning mark, its why the tooltip: a particle list with a failed target, its Target row (EC-373). */
  warning(row: SceneRow): ReadonlyState<string | undefined> | undefined {
    return this.particles.warning(row);
  }

  /** A press of the row's eye (Space, a script): how it ended; nothing for a row with none. */
  toggleVisible(row: SceneRow): Promise<TxSent> | undefined {
    if (row.type === 'place') return this.other.rows?.toggle(row);
    const spec = this.#eyeSpec(row);
    if (!spec) return undefined;
    return this.host.plugin.commands.transactions
      .edit(spec, !this.visible(row)!.value)
      .then((r) => (r.ok ? r : { ok: false, message: r.reason }));
  }

  /** The dot: a representation carrying its own look (its own values of the look's defaults, F-LOOK-2). */
  ownLook(row: SceneRow): ReadonlyState<boolean> {
    const looks = this.host.plugin.models.looks;
    if (row.type !== 'node' || !looks) return new State(false);
    const node = this.#scene.node(row.id!);
    return derive(node, (n) => n?.kind === 'representation' && looks.overrides(n.id).length > 0);
  }

  /** The row's kind icon, following its node (a representation's type: its label after a type change). */
  icon(row: SceneRow): ReadonlyState<string> {
    if (row.type === 'focus') return new State(this.focus!.icon(row));
    const own = this.particles.icon(row) ?? this.volumes.icon(row);
    if (own || row.type !== 'node') return own ?? new State(GroupIcons[row.group ?? row.section ?? ''] ?? 'box');
    return derive(this.node(row.id!), nodeIcon);
  }

  // --- actions ---

  /** The row as its actions are asked about it; none for a row that is no thing (Loading, Show all). */
  #on(row: SceneRow): RowsOn | undefined {
    const kind = rowKind(row);
    if (!kind) return undefined;
    const { rows, places } = this.host;
    const structure = row.structure ?? (row.kind === 'structure' ? row.id : undefined);
    return {
      plugin: this.host.plugin,
      rows: [{ kind, key: row.key, ...(row.id ? { id: row.id } : {}), ...(structure ? { structure } : {}) }],
      run: (id, args) => this.host.run(id, args),
      tree: this,
      ...(rows
        ? {
            extra: () => {
              const node = row.type === 'node' ? this.#get(row.id!) : undefined;
              return row.type === 'node' && !node ? [] : rows(row, node);
            },
            extraStates: [...(places ? [places.version] : []), ...(row.type === 'node' ? [this.node(row.id!)] : [])],
          }
        : {}),
    };
  }

  /** The row's menu, its "…"'s and a right-click's (viewer › Scene › Tree › Actions). */
  menu(row: SceneRow): MenuItem[] {
    const on = this.#on(row);
    return on && (row.type !== 'node' || this.#get(row.id!)) ? this.#actions.menu(on) : [];
  }

  /** Whether the row has a "…" now, no action made (a 2,000-row list draws it per row). */
  hasMenu(row: SceneRow): boolean {
    const on = this.#on(row);
    return !!on && this.#actions.has(on);
  }

  /** `hasMenu`, followed: undefined for a row that always has one. */
  menuShown(row: SceneRow): ReadonlyState<boolean> | undefined {
    const on = this.#on(row);
    return on ? this.#actions.shown(on) : new State(false);
  }

  /** The row's common actions, its inspector's bar. */
  bar(row: SceneRow): ReadonlyState<readonly MenuItem[]> {
    const on = this.#on(row);
    return on ? this.#actions.bar(on) : new State<readonly MenuItem[]>([]);
  }

  /** One action of the row by its id (a key's, a header's button): undefined where it is not there. */
  action(row: SceneRow, id: string): MenuItem | undefined {
    const on = this.#on(row);
    return on && this.#actions.item(on, id);
  }

  /** A component's new name (`component.rename`); an empty one keeps the old. */
  async rename(id: Ref, label: string) {
    this.renaming.set(undefined);
    const text = label.trim();
    if (!text || text === this.#get(id)?.label) return;
    await this.host.run('component.rename', { ref: id, label: text });
  }

  dispose() {
    this.#disposed = true;
    this.#runs.unsubscribe();
    this.focus?.dispose();
    this.code.dispose();
    this.volumes.dispose();
    this.particles.dispose();
    this.other.dispose();
    this.#picking.dispose();
    for (const stop of this.#watched.values()) stop();
    this.#watched.clear();
    for (const p of this.#pendings.values()) p.stop();
    this.#pendings.clear();
  }
}
