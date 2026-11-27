/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Scene tree with particle lists (views.md, Particles; F-PART-1, 4, 5, 9): each list a root row after the volumes,
// under it its frame row (a list with frames), its representations (one row each) and its Unit cell. `@molstar/ui`'s
// `Tree`, as the Scene and Volume mocks.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { colorToHex } from '@molstar/ui/components/color/color-picker';
import { type ContextMenuItem, openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { TimelineRow } from '@molstar/ui/components/playback/timeline-row';
import { ColorTile } from '@molstar/ui/components/swatches/swatches';
import { Tree, type TreeRowView } from '@molstar/ui/components/tree/tree';
import { keepRows } from '@molstar/ui/components/virtual-list/virtual-list';
import { For, Show } from '@molstar/ui/dom';
import { ViewEmpty } from '@molstar/ui/shell/view-frame';
import type { ListData, ParticlesMock, Repr } from './particles-model.js';
import { colorThemeLabel, reprIcon, reprLabel, reprTypes } from './particles-params.js';

type Kind = 'list' | 'frames' | 'repr' | 'cell' | 'loading' | 'measurements';

export interface RowDesc {
  key: string;
  kind: Kind;
  id: string;
  level: number;
  hasKids?: boolean;
}

const same = (a: RowDesc, b: RowDesc) => a.kind === b.kind && a.level === b.level && a.hasKids === b.hasKids;

/** The particle list's icon: the set of dots (no particles icon in the set: a gap in the notes). */
export const ListIcon: IconName = 'grip-vertical';

export const reprFacts = (r: Repr) => colorThemeLabel(r.color.name);

/** The visible rows: the tree flattened by what is open; or the matches of a search. */
function rowsOf(m: ParticlesMock): ReadonlyState<readonly RowDesc[]> {
  const keep = keepRows<RowDesc>((r) => r.key, same);
  return derive([m.lists, m.reprs, m.cells, m.expanded, m.query], (lists, reprs, cells, open, query) => {
    const out: RowDesc[] = [];
    for (const l of lists) {
      const own = reprs.filter((r) => r.list === l.id);
      out.push({ key: l.id, kind: 'list', id: l.id, level: 0, hasKids: true });
      if (!open.has(l.id)) continue;
      if (l.state === 'reading') {
        out.push({ key: `${l.id}:loading`, kind: 'loading', id: '', level: 1 });
        continue;
      }
      if (m.frames.has(l.id)) out.push({ key: `frames:${l.id}`, kind: 'frames', id: l.id, level: 1 });
      for (const r of own) out.push({ key: r.id, kind: 'repr', id: r.id, level: 1 });
      if (cells[l.id]) out.push({ key: `cell:${l.id}`, kind: 'cell', id: `cell:${l.id}`, level: 1 });
    }
    out.push({ key: 'static:measurements', kind: 'measurements', id: 'static:measurements', level: 0 });
    const q = query.trim().toLowerCase();
    if (!q) return keep(out);
    // A search lists the matching rows flat, open or not.
    const all: RowDesc[] = [];
    for (const l of lists) {
      if (l.label.toLowerCase().includes(q)) all.push({ key: `q:${l.id}`, kind: 'list', id: l.id, level: 0 });
      for (const r of reprs.filter((x) => x.list === l.id)) {
        if (`${reprLabel(r.type)} ${reprFacts(r)}`.toLowerCase().includes(q)) {
          all.push({ key: `q:${r.id}`, kind: 'repr', id: r.id, level: 0 });
        }
      }
    }
    return keep(all);
  });
}

/** The eye of a row: shown on the row's hover or focus, always while the node is hidden (styles §8.5, `rowState`). */
function Eye(props: { visible: ReadonlyState<boolean>; label: string; onClick(): void }) {
  return (
    <Button
      variant="ghost"
      size="xs"
      title={props.label}
      rowState={derive(props.visible, (v) => !v)}
      onClick={(e) => (e.stopPropagation(), props.onClick())}
      icon={
        <Show when={props.visible} fallback={() => <Icon name="eye-off" />}>
          {() => <Icon name="eye" />}
        </Show>
      }
    />
  );
}

function More(props: { label: string; items: () => ContextMenuItem[] }) {
  return (
    <Button
      variant="ghost"
      size="xs"
      title={props.label}
      icon={<Icon name="ellipsis" />}
      onClick={(e) => {
        e.stopPropagation();
        const el = e.currentTarget as HTMLElement;
        const r = el.getBoundingClientRect();
        openContextMenu(
          el.closest<HTMLElement>('.msui-root') ?? document.body,
          { x: r.left, y: r.bottom },
          props.items(),
        );
      }}
    />
  );
}

/** A mark that is not a button (a state), always shown, its meaning in its tooltip (the Panel pattern's). */
function Mark(props: { icon: 'loader-circle' | 'triangle-alert'; tip: string }) {
  return (
    <span data-tip={props.tip}>
      <Icon name={props.icon} size={12} label={props.tip} />
    </span>
  );
}

/** A representation's uniform color as a mark on its row (a data color, always shown). */
function UniformColor(props: { repr: ReadonlyState<Repr | undefined> }) {
  const hex = derive(props.repr, (r) =>
    r?.color.name === 'uniform' ? colorToHex(r.color.params.value as number) : undefined,
  );
  return <Show when={hex}>{(h) => <ColorTile colors={[h]} label="Color" />}</Show>;
}

export function addItems(m: ParticlesMock, l: ListData): ContextMenuItem[] {
  // Orientation is listed only for a list with orientations (EC-375).
  return reprTypes
    .filter((t) => t.value !== 'orientation' || (l.orientations && !l.tiled))
    .map((t) => ({
      id: `add-${t.value}`,
      label: t.label,
      icon: t.icon,
      disabled: m.unavailable(l, t.value),
      run: () => m.run('particles.add-representation', { list: l.id, type: t.value }),
    }));
}

export function listMenu(m: ParticlesMock, l: ListData): ContextMenuItem[] {
  return [
    { id: 'add', label: 'Add representation', icon: 'plus', run: () => {}, items: addItems(m, l) },
    { id: 'focus', label: 'Focus', icon: 'focus', run: () => m.run('particles.focus', { ref: l.id }) },
    {
      id: 'move',
      label: 'Move',
      icon: 'move-3d',
      disabled: 'The Move section is the Selection mock’s (F-PART-13).',
      run: () => {},
    },
    {
      id: 'remove',
      label: 'Remove',
      icon: 'trash-2',
      separated: true,
      run: () => m.run('particles.remove', { ref: l.id }),
    },
  ];
}

export function reprMenu(m: ParticlesMock, r: Repr): ContextMenuItem[] {
  return [{ id: 'remove', label: 'Remove', icon: 'trash-2', run: () => m.run('particles.remove', { ref: r.id }) }];
}

function rowView(m: ParticlesMock, d: RowDesc): TreeRowView {
  if (d.kind === 'loading') return { icon: 'loader-circle', label: 'Loading…', busy: true };
  if (d.kind === 'frames') {
    // The frame row: `@molstar/ui`'s TimelineRow as the row's own content (as a structure's trajectory row).
    const f = m.frames.get(d.id)!;
    return {
      icon: 'trajectory',
      label: 'Frame',
      content: <TimelineRow model={f} lead={false} labels={{ frames: 'Frame' }} />,
    };
  }
  if (d.kind === 'repr') {
    const repr = m.repr(d.id);
    const r0 = repr.value!;
    const visible = derive(repr, (r) => !!r?.visible);
    // The Target representation draws spheres in place of a failed target: its row carries the mark too (EC-373).
    const targetFailed = derive([repr, m.targets], (r, ts) =>
      r?.type === 'target' ? (ts[r.list] ?? []).find((x) => x.state === 'failed') : undefined,
    );
    return {
      // The icon follows the type (a type change keeps the row).
      icon: (
        <For each={derive(repr, (r) => (r ? [reprIcon(r.type)] : []))} by={(n) => n}>
          {(n) => <Icon name={n} />}
        </For>
      ),
      label: derive(repr, (r) => (r ? reprLabel(r.type) : '')),
      description: derive(repr, (r) => (r ? reprFacts(r) : '')),
      muted: derive(visible, (v) => !v),
      trailing: (
        <>
          <UniformColor repr={repr} />
          <Show when={targetFailed}>{(f) => <Mark icon="triangle-alert" tip={`${f.name} did not load`} />}</Show>
          <Eye
            visible={visible}
            label={`Show or hide ${reprLabel(r0.type)}`}
            onClick={() => m.run('particles.set-visibility', { ref: d.id, visible: !visible.value })}
          />
          <More label={`More for ${reprLabel(r0.type)}`} items={() => reprMenu(m, repr.value!)} />
        </>
      ),
    };
  }
  if (d.kind === 'cell') {
    const list = d.id.slice(5);
    const visible = derive(m.cells, (c) => !!c[list]?.visible);
    return {
      icon: 'periodic-box',
      label: 'Unit cell',
      description: derive(m.lists, () => {
        const c = m.list(list)?.cell;
        return c ? `${c.join(' × ')} Å` : '';
      }),
      muted: derive(visible, (v) => !v),
      trailing: (
        <Eye
          visible={visible}
          label="Show or hide the unit cell"
          onClick={() => m.run('particles.set-unit-cell', { ref: list, visible: !visible.value })}
        />
      ),
    };
  }
  if (d.kind === 'list') {
    const list = derive(m.lists, (ls) => ls.find((l) => l.id === d.id));
    const l0 = list.value!;
    const visible = derive(m.hidden, (h) => !h.has(d.id));
    const busy = derive(
      [list, m.targets],
      (l, ts) => l?.state === 'reading' || (ts[d.id] ?? []).some((t) => t.state === 'loading'),
    );
    const failed = derive(m.targets, (ts) => (ts[d.id] ?? []).find((t) => t.state === 'failed'));
    return {
      icon: ListIcon,
      label: l0.label,
      description: derive(
        [list, m.targets, m.tiles, ...(m.frames.has(d.id) ? [m.frames.get(d.id)!.index] : [])],
        () => {
          const l = list.value;
          return l ? m.listFacts(l) : '';
        },
      ),
      muted: derive(visible, (v) => !v),
      trailing: (
        <>
          <Show when={busy}>{() => <Mark icon="loader-circle" tip="Reading" />}</Show>
          <Show when={failed}>{(t) => <Mark icon="triangle-alert" tip={`${t.name} did not load`} />}</Show>
          <Eye
            visible={visible}
            label={`Show or hide ${l0.label}`}
            onClick={() => m.run('particles.set-visibility', { ref: d.id, visible: !visible.value })}
          />
          <More label={`More for ${l0.label}`} items={() => listMenu(m, list.value ?? l0)} />
        </>
      ),
    };
  }
  return { icon: 'measure-distance', label: 'Measurements', description: 'none' };
}

export function ParticlesTree(props: { mock: ParticlesMock }) {
  const { mock: m } = props;
  const rows = rowsOf(m);
  const setOpen = (id: string, open: boolean) => {
    const next = new Set(m.expanded.value);
    if (open) next.add(id);
    else next.delete(id);
    m.expanded.set(next);
  };
  const pickable = (r: RowDesc) => r.kind === 'list' || r.kind === 'repr' || r.kind === 'cell';
  const searching = derive(m.query, (q) => !!q.trim());
  const menu = (r: RowDesc, at: { x: number; y: number }, anchor: HTMLElement) => {
    const items =
      r.kind === 'list' ? listMenu(m, m.list(r.id)!) : r.kind === 'repr' ? reprMenu(m, m.repr(r.id).value!) : undefined;
    if (items) openContextMenu(anchor.closest<HTMLElement>('.msui-root') ?? document.body, at, items);
  };
  return (
    <Show when={derive(rows, (r) => (r.length ? 'tree' : 'no-match'))}>
      {(what) =>
        what === 'tree' ? (
          <Tree
            rows={rows}
            rowKey={(r) => r.key}
            level={(r) => r.level}
            expandable={(r) => !!r.hasKids}
            expanded={m.expanded}
            onToggle={(r, open) => setOpen(r.id, open)}
            selected={derive([m.picked, searching], (p, q) => (q && p ? `q:${p}` : p))}
            onPick={(r) => pickable(r) && m.plugin.commands.run('scene.pick', { node: r.id })}
            onMenu={menu}
            aria-label="Scene"
            edge
            render={(r) => rowView(m, r)}
          />
        ) : (
          <ViewEmpty action={<Button onClick={() => m.query.set('')}>Clear</Button>}>
            Nothing matches '{m.query.value}'.
          </ViewEmpty>
        )
      }
    </Show>
  );
}
