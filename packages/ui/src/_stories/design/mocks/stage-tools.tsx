/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Breadcrumb } from '../../../components/breadcrumb/breadcrumb.js';
import { Toolbar, type ToolbarItem } from '../../../components/toolbar/toolbar.js';
import { drag, For, on, onCleanup, Show } from '../../../dom/index.js';
import { classes } from '../../../stage/_generated/toolbar-line.module.css.js';
import { type StageTool, Stage, ToolChip } from '../../../stage/stage.js';
import { StageModel } from '../../../stage/stage-model.js';
import { SelectionSummary } from '../../../status/selection-summary.js';
import { Block, colorOf, Frame, type Shape, SomeShapes, Toggle } from './stage-support.js';

// The line and the tools, mocked. The contract it plays: a tool is an id, a title, a hint, modes and `down`, whose
// answer is the drag it claims (`move`, `up`, `cancel`), or nothing, and the canvas has the press.

interface Point {
  readonly x: number;
  readonly y: number;
}
interface Claim {
  move(p: Point): void;
  up(p: Point): void;
  cancel(): void;
}
interface MockTool {
  readonly id: string;
  readonly icon: ToolbarItem['icon'];
  readonly title: string;
  readonly hint: string;
  readonly modes?: readonly (readonly [value: string, label: string])[];
  down?(p: Point, hit: Shape | undefined, mode: string): Claim | undefined;
}

const Levels = ['Shape', 'Group', 'Page'] as const;
const LevelIcons: Readonly<Record<string, ToolbarItem['icon']>> = { Shape: 'square', Group: 'layers', Page: 'file' };

export function ToolsMock() {
  const width = new State(1040);
  const stage = new StageModel({ empty: false, background: 'var(--msui-surface-sunken)' });
  onCleanup(() => stage.dispose());
  const shapes = new State<readonly Shape[]>(SomeShapes);
  const draft = new State<Shape | undefined>(undefined);
  const picked = new State<ReadonlySet<number>>(new Set());
  const pan = new State<Point>({ x: 0, y: 0 });
  const tool = new State('select');
  const mode = new State('box');
  const level = new State<string>('Shape');
  const words = new State(false);
  const path = new State<readonly { id: string; label: string }[]>([
    { id: 'doc', label: 'Poster' },
    { id: 'page', label: 'Page 2' },
    { id: 'layer', label: 'Background' },
  ]);
  const space = new State(false);
  let next = 100;

  const tools: readonly MockTool[] = [
    { id: 'select', icon: 'mouse-pointer-2', title: 'Select', hint: '' },
    {
      id: 'draw',
      icon: 'pencil',
      title: 'Draw',
      hint: 'Drag on the canvas',
      modes: [
        ['box', 'Box'],
        ['disc', 'Disc'],
        ['dots', 'Dots'],
      ],
      down(p, _hit, m) {
        if (m === 'dots') {
          const before = shapes.value;
          let last = p;
          const add = (q: Point) => {
            shapes.set([
              ...shapes.value,
              { id: next++, kind: 'dot', x: q.x - 5, y: q.y - 5, w: 10, h: 10, color: colorOf(next) },
            ]);
            last = q;
          };
          add(p);
          return {
            move: (q) => Math.hypot(q.x - last.x, q.y - last.y) > 14 && add(q),
            up: () => {},
            cancel: () => shapes.set(before),
          };
        }
        const to = (q: Point): Shape => ({
          id: next,
          kind: m as Shape['kind'],
          x: Math.min(p.x, q.x),
          y: Math.min(p.y, q.y),
          w: Math.abs(q.x - p.x),
          h: Math.abs(q.y - p.y),
          color: colorOf(next),
        });
        return {
          move: (q) => draft.set(to(q)),
          up: (q) => {
            draft.set(undefined);
            const s = to(q);
            if (s.w > 4 && s.h > 4) shapes.set([...shapes.value, s]);
            next++;
          },
          cancel: () => draft.set(undefined),
        };
      },
    },
    {
      id: 'erase',
      icon: 'trash-2',
      title: 'Erase',
      hint: 'Drag over shapes to remove them',
      down(_p, _hit) {
        const before = shapes.value;
        const at = (q: Point) =>
          shapes.set(shapes.value.filter((s) => !(q.x >= s.x && q.x <= s.x + s.w && q.y >= s.y && q.y <= s.y + s.h)));
        return { move: at, up: at, cancel: () => shapes.set(before) };
      },
    },
  ];
  const active = () => tools.find((t) => t.id === tool.value)!;

  // --- the canvas: the tool's claim first, else the pan and the pick
  let claim: Claim | undefined;
  const endTool = () => {
    if (claim) {
      claim.cancel();
      claim = undefined;
    } else if (tool.value !== 'select') tool.set('select');
    else picked.set(new Set());
  };
  const canvas = (el: SVGElement) => {
    const at = (e: PointerEvent): Point => {
      const r = el.getBoundingClientRect();
      return { x: e.clientX - r.left - pan.value.x, y: e.clientY - r.top - pan.value.y };
    };
    const hitOf = (e: PointerEvent) => {
      const id = Number((e.target as Element).getAttribute('data-shape'));
      return shapes.value.find((s) => s.id === id);
    };
    drag<{ x: number; y: number; from: Point; moved: boolean; hit?: Shape; claimed: boolean }>(
      el as unknown as HTMLElement,
      {
        start(e) {
          if (e.button !== 0) return undefined;
          const hit = hitOf(e);
          claim = space.value ? undefined : active().down?.(at(e), hit, mode.value);
          return { x: e.clientX, y: e.clientY, from: pan.value, moved: false, hit, claimed: !!claim };
        },
        move(e, s) {
          s.moved ||= Math.hypot(e.clientX - s.x, e.clientY - s.y) > 4;
          if (s.claimed) claim?.move(at(e));
          else if (s.moved) pan.set({ x: s.from.x + e.clientX - s.x, y: s.from.y + e.clientY - s.y });
        },
        end(s, how, e) {
          if (s.claimed) {
            if (how === 'up' && e) claim?.up(at(e));
            else claim?.cancel();
            claim = undefined;
          } else if (how === 'up' && !s.moved && tool.value === 'select') {
            const set = new Set(e?.shiftKey ? picked.value : []);
            if (s.hit) set.has(s.hit.id) ? set.delete(s.hit.id) : set.add(s.hit.id);
            picked.set(set);
          }
        },
      },
    );
  };

  const view = (
    <svg
      ref={(el: SVGElement) => canvas(el)}
      style={derive(
        [tool, space],
        (t, s) =>
          `position: absolute; inset: 0; width: 100%; height: 100%; touch-action: none; cursor: ${s || t === 'select' ? 'grab' : 'crosshair'};`,
      )}
    >
      <g style={derive(pan, (p) => `transform: translate(${p.x}px, ${p.y}px);`)}>
        <For each={derive([shapes, draft], (s, d) => (d ? [...s, d] : s))}>
          {(s) => (
            <rect
              data-shape={String(s.id)}
              x={String(s.x)}
              y={String(s.y)}
              width={String(s.w)}
              height={String(s.h)}
              rx={s.kind === 'box' ? '4' : String(Math.min(s.w, s.h) / 2)}
              fill={s.color}
              stroke="var(--msui-accent)"
              stroke-width={derive(picked, (p) => (p.has(s.id) ? '3' : '0'))}
            />
          )}
        </For>
      </g>
    </svg>
  );

  const items: ToolbarItem[] = tools.map((t) => ({
    id: t.id,
    icon: t.icon,
    title: t.title,
    pressed: derive(tool, (id) => id === t.id),
    run: () => tool.set(t.id),
    ...(t.id === 'select'
      ? {
          // its words, or its icon alone with the level's icon as its badge
          caption: derive([level, words], (l, w) => (w ? l : '')),
          badge: derive([level, words], (l, w) => (w ? undefined : LevelIcons[l])),
          face: derive(level, (l) => ({ icon: t.icon, title: `${t.title}: ${l.toLowerCase()}` })),
          menu: Levels.map((l) => ({
            id: l,
            label: l,
            icon: LevelIcons[l],
            heading: 'A click selects',
            group: 'level',
            choice: true,
            pressed: derive(level, (v) => v === l),
            run: () => level.set(l),
          })),
        }
      : {}),
  }));
  const some = derive(picked, (p) => p.size > 0);
  const chip = derive([tool, mode], (id, m): StageTool | undefined => {
    const t = tools.find((x) => x.id === id)!;
    if (!t.hint) return undefined;
    return {
      title: t.title,
      hint: t.hint,
      ...(t.modes ? { modes: { value: m, options: t.modes.map(([value, label]) => ({ value, label })) } } : {}),
    };
  });
  const line = (
    <div class={classes.line}>
      <div class={classes.segment}>
        <Toolbar
          groups={[{ id: 'tools', label: 'Tools', items }]}
          captions="beside"
          grouping="separators"
          elevated
          aria-label="Tools"
        />
      </div>
      <Block label="Subject">
        <Show when={derive(some, (s) => !s)}>
          {() => (
            <div style="padding: 0 var(--msui-space-1); min-width: 0;">
              <Breadcrumb
                steps={path}
                go={(s) => path.set(path.value.slice(0, path.value.findIndex((p) => p.id === s.id) + 1))}
              />
            </div>
          )}
        </Show>
        <Show when={some}>
          {() => (
            <div class={classes.subject}>
              <SelectionSummary
                count={derive(picked, (p) => p.size)}
                label={derive([picked, level], (p, l) => `${p.size} ${l.toLowerCase()}${p.size === 1 ? '' : 's'}`)}
                clear={() => picked.set(new Set())}
                size="sm"
              />
            </div>
          )}
        </Show>
      </Block>
      <ToolChip tool={chip} onDone={() => tool.set('select')} onMode={(m) => mode.set(m)} placement="line" />
    </div>
  );

  return (
    <div
      ref={(el: HTMLElement) => {
        on(el.ownerDocument, 'keydown', (e: KeyboardEvent) => {
          if (e.key === 'Escape') endTool();
          if (e.key === ' ' && !(e.composedPath()[0] as Element).closest?.('button, input')) {
            space.set(true);
            e.preventDefault();
          }
        });
        on(el.ownerDocument, 'keyup', (e: KeyboardEvent) => {
          if (e.key === ' ') space.set(false);
        });
      }}
    >
      <Frame width={width} height={460} stage={stage} controls={<Toggle on={words}>Level in words</Toggle>}>
        <Stage
          model={stage}
          canvas={view as HTMLElement}
          canvasLabel="Drawing"
          canvasRole="canvas"
          toolbar={line as HTMLElement}
        />
      </Frame>
    </div>
  );
}
