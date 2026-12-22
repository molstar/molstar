/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Panel pattern's parts: a scene the tree shows (the host's state: tree §1), the tree's rows (styles §8.5: an icon or
// the chevron in the slot, the label, muted facts, the eye and "…" trailing), and the view's toolbar (styles §8.2: a
// labelled first button, icon buttons at the end, a search that swaps in as the toolbar's own child).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { OptionsForm } from '@molstar/ui/forms/params/options-form';
import { Button } from '@molstar/ui/components/button/button';
import { CommandMenu } from '@molstar/ui/commands/command-menu/command-menu';
import { Icon } from '@molstar/ui/components/icon/icon';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { Popover } from '@molstar/ui/components/popover/popover';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { selectionOfOne, Tree, type TreeRowView } from '@molstar/ui/components/tree/tree';
import { keepRows } from '@molstar/ui/components/virtual-list/virtual-list';
import { type Child, onCleanup, Show } from '@molstar/ui/dom';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { ViewEmpty, ViewToolbar } from '@molstar/ui/components/view/blocks';
import { optionsParams, optionsUnits, patternCommands } from './commands.js';
import { lazyChildren, type PatternNode } from './data.js';
import { openRowMenu, rowMenu } from './support.js';

/** The scene a tree shows: its nodes and what the person did to them (open, loaded, shown in full, hidden, picked). */
export class PatternScene {
  readonly nodes: State<readonly PatternNode[]>;
  readonly expanded: State<ReadonlySet<string>>;
  readonly loaded = new State<ReadonlySet<string>>(new Set());
  readonly showAll = new State<ReadonlySet<string>>(new Set());
  readonly hidden: State<ReadonlySet<string>>;
  readonly picked: State<string | undefined>;
  readonly query = new State('');
  /** A long list shows its first few, then "Show all (N)" (the Scene panel's rule). */
  readonly showAllAfter = 8;
  readonly #timers: ReturnType<typeof setTimeout>[] = [];

  constructor(
    nodes: readonly PatternNode[],
    options: { open?: readonly string[]; picked?: string; hidden?: readonly string[]; loadMs?: number } = {},
  ) {
    this.nodes = new State(nodes);
    this.expanded = new State<ReadonlySet<string>>(new Set(options.open));
    this.hidden = new State<ReadonlySet<string>>(new Set(options.hidden));
    this.picked = new State(options.picked);
    this.loadMs = options.loadMs ?? 2000;
    // A lazy node open from the start loads as if just opened.
    for (const id of options.open ?? []) if (this.node(id)?.lazy) this.load(id);
  }

  readonly loadMs: number;

  node(id: string): PatternNode | undefined {
    return this.nodes.value.find((n) => n.id === id);
  }

  setOpen(id: string, open: boolean) {
    const next = new Set(this.expanded.value);
    if (open) next.add(id);
    else next.delete(id);
    this.expanded.set(next);
    if (open && this.node(id)?.lazy) this.load(id);
  }

  toggleHidden(id: string) {
    const next = new Set(this.hidden.value);
    if (next.has(id)) next.delete(id);
    else next.add(id);
    this.hidden.set(next);
  }

  /** A lazy node's children arrive a moment later (its Loading row meanwhile). */
  private load(id: string) {
    if (this.loaded.value.has(id)) return;
    this.#timers.push(
      setTimeout(() => {
        this.nodes.set([...this.nodes.value, ...lazyChildren(id)]);
        this.loaded.set(new Set([...this.loaded.value, id]));
      }, this.loadMs),
    );
  }

  dispose() {
    for (const t of this.#timers) clearTimeout(t);
  }
}

/** One row of the flat list the tree draws. */
interface RowDesc {
  readonly key: string;
  readonly type: 'node' | 'show-all' | 'loading';
  readonly id?: string;
  readonly level: number;
  readonly hasKids?: boolean;
  readonly count?: number;
}

const sameRow = (a: RowDesc, b: RowDesc) =>
  a.type === b.type && a.level === b.level && a.hasKids === b.hasKids && a.count === b.count;

/** The shown rows: the scene flattened by what is open, lazy and shown in full; or a search's flat matches. */
function rowsOf(scene: PatternScene): ReadonlyState<readonly RowDesc[]> {
  const keep = keepRows<RowDesc>((r) => r.key, sameRow);
  return derive(
    [scene.nodes, scene.expanded, scene.loaded, scene.showAll, scene.query],
    (nodes, expanded, loaded, showAll, query): readonly RowDesc[] => {
      const q = query.trim().toLowerCase();
      if (q) {
        const hits = nodes.filter((n) => `${n.label} ${n.facts ?? ''}`.toLowerCase().includes(q));
        return keep(hits.map((n) => ({ key: `q:${n.id}`, type: 'node', id: n.id, level: 0 })));
      }
      const kids = new Map<string | undefined, PatternNode[]>();
      for (const n of nodes) {
        const list = kids.get(n.parent) ?? [];
        list.push(n);
        kids.set(n.parent, list);
      }
      const out: RowDesc[] = [];
      const visit = (parent: string | undefined, level: number) => {
        const list = kids.get(parent) ?? [];
        const limit = parent && !showAll.has(parent) ? scene.showAllAfter : list.length;
        for (const n of list.slice(0, limit)) {
          const hasKids = !!n.lazy || (kids.get(n.id)?.length ?? 0) > 0;
          out.push({ key: n.id, type: 'node', id: n.id, level, hasKids });
          if (!expanded.has(n.id)) continue;
          if (n.lazy && !loaded.has(n.id)) out.push({ key: `${n.id}:loading`, type: 'loading', level: level + 1 });
          else visit(n.id, level + 1);
        }
        if (parent && list.length > limit) {
          out.push({ key: `${parent}:all`, type: 'show-all', id: parent, level, count: list.length });
        }
      };
      visit(undefined, 0);
      return keep(out);
    },
  );
}

/** A row's eye: shown while the row is idle when the thing is hidden (`rowState`, styles §8.5), else on hover. */
export function Eye(props: { hidden: ReadonlyState<boolean>; label: string; onClick(): void }) {
  return (
    <Button
      variant="ghost"
      size="xs"
      title={`Visibility of ${props.label}`}
      pressed={derive(props.hidden, (h) => !h)}
      data-eye=""
      rowState={props.hidden}
      onClick={(e) => (e.stopPropagation(), props.onClick())}
      icon={
        <Show when={props.hidden} fallback={() => <Icon name="eye" />}>
          {() => <Icon name="eye-off" />}
        </Show>
      }
    />
  );
}

/** A row's "…": its menu (on hover, as every action). */
export function More(props: { label: string }) {
  return (
    <Button
      variant="ghost"
      size="xs"
      title={`More for ${props.label}`}
      icon={<Icon name="ellipsis" />}
      onClick={(e) => (e.stopPropagation(), openRowMenu(e.currentTarget as HTMLElement, rowMenu()))}
    />
  );
}

/** A mark that is not a button (a state: its own look), always shown, its meaning in its tooltip. */
export function Mark(props: { icon: 'palette' | 'loader-circle'; tip: string }) {
  return (
    <span data-tip={props.tip} data-pattern-mark="">
      <Icon name={props.icon} size={12} label={props.tip} />
    </span>
  );
}

function nodeView(scene: PatternScene, id: string): TreeRowView {
  const n = scene.node(id)!;
  const hidden = derive(scene.hidden, (h) => h.has(id));
  return {
    icon: n.icon,
    label: n.label,
    description: n.facts,
    muted: hidden,
    trailing: (
      <>
        {n.ownLook ? <Mark icon="palette" tip="Has its own look" /> : null}
        {n.eye ? <Eye hidden={hidden} label={n.label} onClick={() => scene.toggleHidden(id)} /> : null}
        <More label={n.label} />
      </>
    ),
  };
}

/** The scene's tree (`Tree`, tree §1): folds, eyes, "…", a lazy group's Loading row, Show all. */
export function SceneTree(props: { scene: PatternScene }) {
  const { scene } = props;
  onCleanup(() => scene.dispose());
  const rows = rowsOf(scene);
  const pick = (r: RowDesc) => {
    if (r.type === 'node') scene.picked.set(r.id);
    else if (r.type === 'show-all') scene.showAll.set(new Set([...scene.showAll.value, r.id!]));
  };
  return (
    <Show when={derive([rows, scene.query], (r, q) => (r.length ? 'tree' : q.trim() ? 'no-match' : 'empty'))}>
      {(what) =>
        what === 'tree' ? (
          <Tree
            rows={rows}
            rowKey={(r) => r.key}
            level={(r) => r.level}
            expandable={(r) => !!r.hasKids}
            expanded={scene.expanded}
            onToggle={(r, open) => scene.setOpen(r.id!, open)}
            selection={selectionOfOne(
              derive([scene.picked, scene.query], (p, q) => (q.trim() && p ? `q:${p}` : p)),
              {
                rows: () => rows.value.map((r) => r.key),
                pick: (key) => scene.picked.set(key.replace(/^q:/, '')),
                unpick: () => scene.picked.set(undefined),
              },
            )}
            onPick={pick}
            onMenu={(r, at, anchor) => r.type === 'node' && openRowMenu(anchor, rowMenu(), at)}
            aria-label="Scene"
            edge
            render={(r) => {
              if (r.type === 'node') return nodeView(scene, r.id!);
              if (r.type === 'loading') return { icon: 'loader-circle', label: 'Loading…', busy: true };
              return { label: `Show all (${r.count})` };
            }}
          />
        ) : what === 'no-match' ? (
          <ViewEmpty action={<Button onClick={() => scene.query.set('')}>Clear the search</Button>}>
            {derive(scene.query, (q) => `Nothing matches “${q.trim()}”.`)}
          </ViewEmpty>
        ) : (
          <ViewEmpty action={<Button variant="primary">Open a file</Button>}>
            Nothing loaded. Open a file or drop one here.
          </ViewEmpty>
        )
      }
    </Show>
  );
}

let nextToolbar = 0;

/**
 * The view's toolbar (styles §8.2, §8.4): a labelled first button (its icon on the text column), the tools at the end
 * (icon buttons, ending on the header ✕'s column); Search swaps in the field as the toolbar's own first child (never
 * wrapped: its box at the block edge, its text on the column) with a ✕ after it. Preset opens the command menu at its
 * group over `stage`; the gear a popover of options covering `column`.
 */
export function SceneToolbar(props: {
  scene: PatternScene;
  /** The positioned place the command menu centres in (the stage: the main area and the panel). */
  stage?: () => HTMLElement | undefined;
  /** The panel a popover covers (styles §6: a popover covers its column). */
  column?: () => HTMLElement | undefined;
  /** Open the options popover once mounted (a story's opened state). */
  optionsOpen?: boolean;
  searching?: boolean;
  /** Open the command menu at Preset's group once mounted (a story's opened state). */
  menuOpen?: boolean;
}) {
  const { scene } = props;
  const searching = new State(!!props.searching);
  const menu = new State(!!props.menuOpen);
  const anchor = new State<HTMLElement | undefined>(undefined);
  const form = new ParamsFormModel(optionsParams);
  const manager = patternCommands();
  const uid = `t${nextToolbar++}`;
  // A story's opened state: the popover from the gear once the toolbar is placed.
  if (props.optionsOpen) {
    setTimeout(() => {
      const gear = document.querySelector<HTMLElement>(`.pattern-toolbar-${uid} [aria-label="Options"]`);
      if (gear) anchor.set(gear);
    }, 50);
  }
  const close = () => {
    scene.query.set('');
    searching.set(false);
  };
  return (
    <>
      <Show
        when={searching}
        fallback={() => (
          <ViewToolbar label="Scene" class={`pattern-toolbar-${uid}`}>
            <Button variant="ghost" size="sm" icon={<Icon name="sparkles" />} onClick={() => menu.set(true)}>
              Preset
            </Button>
            <span style="flex: 1;" />
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="search" />}
              title="Search the scene"
              onClick={() => searching.set(true)}
            />
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="settings" />}
              title="Options"
              onClick={(e) => anchor.set(anchor.value ? undefined : (e.currentTarget as HTMLElement))}
            />
          </ViewToolbar>
        )}
      >
        {() => (
          <ViewToolbar label="Search the scene">
            <TextInput
              search
              value={scene.query}
              onInput={(v) => scene.query.set(v)}
              placeholder="Search the scene"
              aria-label="Search the scene"
            />
            <Button variant="ghost" size="sm" icon={<Icon name="x" />} title="Close the search" onClick={close} />
          </ViewToolbar>
        )}
      </Show>
      <Show when={anchor}>
        {(a) => (
          <Popover anchor={a} column={props.column?.() ?? null} onClose={() => anchor.set(undefined)} title="Options">
            <ParamsForm form={form} units={optionsUnits} />
          </Popover>
        )}
      </Show>
      <Show when={menu}>
        {() => (
          <Portal target={props.stage}>
            <CommandMenu manager={manager} options={OptionsForm} group="preset" onClose={() => menu.set(false)} />
          </Portal>
        )}
      </Show>
    </>
  );
}

/** Moves its content into `target` once placed (the command menu centres in its positioned container). */
function Portal(props: { target?: () => HTMLElement | undefined; children: Child }) {
  const el = (<div style="display: contents;">{props.children}</div>) as HTMLElement;
  queueMicrotask(() => {
    const t = props.target?.();
    if (t && el.parentElement !== t) t.append(el);
  });
  onCleanup(() => el.remove());
  return el;
}
