/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { batch, derive, isState, type ReadonlyState, State } from '@molstar/core/reactive';
import { itemsOf } from '../../contribution-list.js';
import {
  bind,
  effect,
  For,
  observeResize,
  on,
  onCleanup,
  requireScope,
  runInScope,
  Show,
  setAttr,
  watch,
} from '../../dom/index.js';
import { forgetFonts } from '../../styles/measure.js';
import { type ActionNow, type ActionReader, isCommandAction, readAction } from '../action/action.js';
import type { MenuItem } from '../context-menu/menu-level.js';
import type { IconRef } from '../icon/icon.js';
import { Toolbar, type ToolbarItem } from '../toolbar/toolbar.js';
import { classes } from './_generated/item-line.module.css.js';
import { DefaultLineSizes, type FitBlock, type FitItem, type LineForm, LineModel } from './line-fit.js';
import {
  formsOf,
  isContent,
  itemBlocks,
  keepFocus,
  lineButtonWidth,
  lineRows,
  showFit,
  valueOf,
} from './line-parts.js';
import {
  DefaultItemLineLabels,
  type ItemLineProps,
  type LineAction,
  type LineBlock,
  type LineContent,
  type LineItem,
  type LineMenuFace,
} from './line-types.js';

export { lineButtonWidth } from './line-parts.js';
export {
  DefaultItemLineLabels,
  type ItemLineLabels,
  type ItemLineProps,
  type LineAction,
  type LineBlock,
  type LineContent,
  type LineItem,
  type LineMenuFace,
  type LinePlace,
} from './line-types.js';
export { DefaultLineSizes, type LineForm, type LineSizes } from './line-fit.js';

// A line of items (item-line §1): one list of actions and content, drawn side by side in one line that never wraps; what
// does not fit takes its next form in the order the items' priorities tell, at last a row of a menu.

/** What stands together in a block: the buttons side by side in one toolbar, or one piece of content. */
interface Run {
  readonly key: string;
  readonly content?: LineContent;
  readonly actions: State<readonly LineAction[]>;
  /** A separator before the run of this key (shown while that run begins another group than what stands before it). */
  readonly rule?: string;
}

/** A block as it is drawn, kept while it has items. */
interface Shown {
  readonly block: LineBlock;
  readonly runs: State<readonly Run[]>;
  readonly bare: State<boolean>;
}

/** What the line holds: the items for the fit, and where each item is among them. */
interface Plan {
  readonly items: readonly FitItem[];
  readonly at: ReadonlyMap<string, number>;
}

/** The plan before the line is in the page: nothing measured, every item in its first form. */
const NoPlan: Plan = { items: [], at: new Map() };
const LineMenu = 'menu';
const NoActions = new State<readonly LineAction[]>([]);
/** The key of a block's nth run of buttons, and the part that is the separator before a run. */
const runKey = (n: number) => `\u0000${n}`;
const ruleOf = (block: string, run: string) => `rule:${block}/${run}`;
const same = (a: ReadonlySet<string>, b: ReadonlySet<string>) => a.size === b.size && [...a].every((x) => b.has(x));

/**
 * A line of items (item-line §1): actions as buttons, content as it draws itself, in the list's order, a block's items
 * on one surface. It never wraps: while it does not fit, the item with the lowest priority takes its next form (`lineFit`),
 * at last a row of its block's menu, or of the line's. `compact`, it shows the items kept and one menu of the rest.
 * Nothing is drawn while no item shows.
 */
export function ItemLine(props: ItemLineProps) {
  const labels = { ...DefaultItemLineLabels, ...props.labels };
  const sizes = {
    ...DefaultLineSizes,
    ...(props.flat ? { edge: 0, pad: 0 } : {}),
    ...props.sizes,
  };
  const list = itemsOf(props.items);
  const defs = new Map((props.blocks ?? []).map((b) => [b.id, b]));
  const blockOf = (id = ''): LineBlock => {
    let b = defs.get(id);
    if (!b) defs.set(id, (b = { id }));
    return b;
  };
  const model = new LineModel({ compact: props.compact ?? new State(false), sizes });
  onCleanup(() => model.dispose());
  // The line once in the page (told by the flush after it is drawn, before the first paint): its theme's fonts measure
  // its words; nothing is measured before
  const attached = new State<HTMLElement | undefined>(undefined);

  // What an item says by states (whether it shows, its words, its width, whether it is on) is followed as the list is
  const changed = new State(0);
  const scope = requireScope('ItemLine');
  /** The actions that are commands, as they are now: whether it is registered and on (what the line follows of it). */
  const commands = new WeakMap<LineItem, { readonly reader: ActionReader; readonly told: ReadonlyState<number> }>();
  const commandOf = (item: LineItem) => {
    if (isContent(item) || !isCommandAction(item)) return undefined;
    let c = commands.get(item);
    if (!c) {
      const reader = runInScope(scope, () => readAction(item, props.source));
      const now = reader.sources[0] as ReadonlyState<ActionNow | undefined>;
      commands.set(item, (c = { reader, told: derive(now, (n) => (!n ? 0 : n.on ? 2 : 1)) }));
    }
    return c;
  };
  /** Whether an action is on: its own word, or its command's. */
  const isOn = (item: LineItem): boolean => {
    if (isContent(item)) return false;
    const command = commandOf(item);
    return command ? command.told.value === 2 : item.on !== undefined && !!valueOf(item.on);
  };
  const measures = new WeakMap<LineItem, ReadonlyState<readonly number[]>>();
  /** What is drawn without a width told, as measured (px), by the item's id. */
  const drawn = new Map<string, number>();
  let followed: { unsubscribe(): void }[] = [];
  const unfollow = () => {
    for (const s of followed) s.unsubscribe();
    followed = [];
  };
  const follow = (items: readonly LineItem[]) => {
    unfollow();
    const bump = () => changed.set(changed.value + 1);
    const add = (v: unknown) => isState(v) && followed.push((v as ReadonlyState<unknown>).subscribe(bump));
    for (const item of items) {
      add(item.visible);
      if (isContent(item)) {
        add(item.width);
        if (item.measure && !measures.has(item))
          measures.set(
            item,
            runInScope(scope, () => item.measure!(attached)),
          );
        add(measures.get(item));
      } else {
        add(item.caption);
        add(commandOf(item)?.told);
        if (item.choice || item.keep === 'on') {
          add(item.on);
          add(item.icon);
        }
      }
    }
  };
  follow(list.value);
  effect(list, (items) => {
    follow(items);
    changed.set(changed.value + 1);
  });
  onCleanup(unfollow);

  // The items that show, a block's side by side: the blocks named first, in their order
  const items = derive([list, changed], (all): readonly LineItem[] => {
    const by = new Map<string, LineItem[]>([...(props.blocks ?? [])].map((b) => [b.id, []]));
    for (const item of all) {
      if (item.visible !== undefined && !valueOf(item.visible)) continue;
      // a command nobody registered has no button (action §2), so no room and no surface either
      if (commandOf(item)?.told.value === 0) continue;
      const id = item.block ?? '';
      const at = by.get(id);
      if (at) at.push(item);
      else by.set(id, [item]);
    }
    return [...by.values()].flat();
  });

  const widthsOf = (item: LineItem, forms: readonly LineForm[], at: Element): readonly number[] => {
    if (!isContent(item)) {
      const full = lineButtonWidth(item.caption === undefined ? undefined : valueOf(item.caption), at, sizes.button);
      return forms.map((f) => (f === 'menu' ? 0 : f === 'full' ? full : sizes.button));
    }
    const measured = measures.get(item)?.value;
    if (measured) return measured;
    const width = item.width === undefined ? (drawn.get(item.id) ?? 0) : valueOf(item.width);
    return forms.map((f) => (f === 'menu' ? 0 : width));
  };

  // The items for the fit, written to the model as they change (a layout write)
  const plan = derive([items, changed, attached], (all, _, el): Plan => {
    // before the line is in the page, its theme is not known: nothing measured, nothing fitted
    if (!el) return NoPlan;
    // its theme's fonts read again (a theme switch), once a write
    forgetFonts(el);
    const fits: FitItem[] = [];
    const at = new Map<string, number>();
    const blocks = new Map<string, FitBlock>();
    let before: LineItem | undefined;
    for (const item of all) {
      const id = item.block ?? '';
      const face = blockOf(id).menu;
      let block = blocks.get(id);
      if (!block) {
        block = {
          id,
          ...(face ? { menu: lineButtonWidth(face.caption, el, sizes.button) } : {}),
          ...(isContent(item) && item.bare ? { bare: true } : {}),
        };
        blocks.set(id, block);
      }
      const forms = formsOf(item);
      const button = !isContent(item);
      // a group's separator goes with its first item
      const rule = before && (before.block ?? '') === id && before.group?.id !== item.group?.id ? sizes.separator : 0;
      const own = widthsOf(item, forms, el);
      const widths = rule ? own.map((w) => (w > 0 ? w + rule : w)) : own;
      const last = fits.length - 1;
      if (item.together !== undefined && before?.together === item.together && (before.block ?? '') === id) {
        fits[last] = { ...fits[last], widths: fits[last].widths.map((w, i) => w + (widths[i] ?? 0)) };
        at.set(item.id, last);
      } else {
        at.set(item.id, fits.length);
        fits.push({
          block,
          priority: item.priority ?? 0,
          forms,
          widths,
          ...(item.keep ? { keep: item.keep } : {}),
          ...(item.menuBelow ? { menuBelow: item.menuBelow } : {}),
          ...(button ? { button } : {}),
        });
      }
      before = item;
    }
    return { items: fits, at };
  });
  effect(plan, (p) => model.setItems(p.items));
  if (props.width) bind(props.width, (w) => model.setFree(w));
  const { layout } = model;
  const fit = derive(layout, (l) => l.fit);

  /** An item's form now (its first before the first fit). */
  const formOf = (item: LineItem): LineForm => {
    const i = plan.value.at.get(item.id);
    const it = i === undefined ? undefined : plan.value.items[i];
    const form = it?.forms[layout.value.steps[i!] ?? 0] ?? formsOf(item)[0];
    // a compact line shows the one that is on alone
    const off = item.keep === 'on' && !isOn(item);
    return off && layout.value.fit === 'compact' ? 'menu' : form;
  };
  const forms = (item: LineItem) => derive([layout, plan, changed], () => formOf(item));
  const iconOf = (item: LineAction) => valueOf(item.icon) ?? commandOf(item)?.reader.now()?.icon;
  /** Under compact, the menu of the rest: a block's that says so, else the line's. */
  const rest = (props.blocks ?? []).find((b) => b.rest && b.menu);

  // Which parts show (compared by its members: a resize within a fit writes nothing)
  const shown = derive(
    [items, layout, plan, changed],
    (all, l): ReadonlySet<string> => {
      const parts = new Set<string>();
      const compact = l.fit === 'compact';
      if (l.fit === 'one-menu' && all.some((item) => formOf(item) === 'menu')) parts.add(LineMenu);
      let before: LineItem | undefined;
      let run = '';
      // whether something of the block shows before this run
      let some = false;
      let runs = 0;
      for (const item of all) {
        const id = item.block ?? '';
        const next = !before || (before.block ?? '') !== id;
        if (next) {
          runs = 0;
          some = false;
        }
        const first = next || isContent(item) || isContent(before!);
        if (first) run = isContent(item) ? item.id : runKey(runs++);
        const apart = first && !next && before!.group?.id !== item.group?.id;
        before = item;
        if (formOf(item) !== 'menu') {
          if (apart && some) parts.add(ruleOf(id, run));
          some = true;
          parts.add(`block:${id}`);
          parts.add(`item:${item.id}`);
        } else if (!compact && !parts.has(LineMenu)) {
          if (blockOf(id).menu) parts.add(`block:${id}`).add(`menu:${id}`);
          else parts.add(LineMenu);
        }
      }
      if (compact && all.some((item) => item.keep !== true && formsOf(item).includes('menu'))) {
        if (rest) parts.add(`block:${rest.id}`).add(`menu:${rest.id}`);
        else parts.add(LineMenu);
      }
      // the line's menu holds every row
      if (parts.has(LineMenu)) {
        for (const p of parts)
          if (p.startsWith('menu:')) {
            parts.delete(p);
            const id = p.slice(5);
            if (!all.some((item) => (item.block ?? '') === id && formOf(item) !== 'menu')) parts.delete(`block:${id}`);
          }
      }
      return parts;
    },
    same,
  );

  /** What a menu holds now: its block's items that yielded; the line's, every one; on a compact line, all but the kept. */
  const held = (block: LineBlock | undefined): LineItem[] => {
    const compact = layout.value.fit === 'compact';
    return items.value.filter((item) =>
      compact
        ? item.keep !== true && formsOf(item).includes('menu')
        : formOf(item) === 'menu' && (!block || (item.block ?? '') === block.id),
    );
  };

  const menuRows = new Map<string, State<readonly MenuItem[]>>();
  const menuBar = (block: LineBlock | undefined, face: LineMenuFace | undefined) => {
    const rows = new State<readonly MenuItem[]>([], Object.is);
    menuRows.set(block?.id ?? '\u0000', rows);
    const count = derive([shown, items, layout, changed], () => held(block).length);
    const label = face?.label;
    const icon = derive([items, changed], (all): IconRef => {
      const on = block ? undefined : all.find((x) => !isContent(x) && x.choice && isOn(x) && iconOf(x));
      return (on && iconOf(on as LineAction)) || face?.icon || 'ellipsis';
    });
    const item: ToolbarItem = {
      id: 'menu',
      icon,
      label: derive(count, (n) => (typeof label === 'string' ? label : (label ?? labels.more)(n))),
      ...(face?.caption ? { caption: face.caption } : {}),
      menu: rows,
    };
    const name = typeof label === 'string' ? label : (block?.label ?? undefined);
    return <Toolbar source={props.source} groups={[{ id: 'menu', items: [item] }]} aria-label={name} />;
  };

  /** As a menu of the line is about to open (the pointer, the focus, a key or a press on its button): its rows now. */
  const opening = (e: Event) => {
    const target = e.target as Element | null;
    if (!target?.closest || target.closest('[role="menu"]')) return;
    const button = target.closest<HTMLElement>('[aria-haspopup="menu"]');
    const part = button?.closest<HTMLElement>('[data-line-menu]');
    if (!button || !part || button.getAttribute('aria-expanded') === 'true') return;
    const id = part.dataset.lineMenu!;
    const block = part.dataset.fitPart === LineMenu ? undefined : blockOf(id);
    menuRows.get(block ? id : '\u0000')?.set(lineRows(held(block), () => button));
  };

  // A button's words show in its full form; it goes while it is a row, its place kept
  const toolbarBlocks = itemBlocks((item) => {
    const form = forms(item);
    const { caption } = item;
    return {
      ...item,
      visible: derive(form, (f) => f !== 'menu'),
      ...(caption === undefined
        ? {}
        : {
            caption: isState(caption)
              ? derive([form, caption as ReadonlyState<string>], (f, c) => (f === 'full' ? c : ''))
              : derive(form, (f) => (f === 'full' ? (caption as string) : '')),
          }),
    } as ToolbarItem;
  });

  // The blocks and what stands together in each, kept as others come and go: an item that stays is never made again
  const kept = new Map<string, Shown>();
  const blocks = new State<readonly Shown[]>([]);
  const compact = derive(fit, (f) => f === 'compact');
  effect(
    derive([items, compact], (all, c) => ({ all, c })),
    ({ all, c }) =>
      batch(() => {
        const by = new Map<string, LineItem[]>();
        for (const item of all) {
          const id = item.block ?? '';
          if (by.has(id)) by.get(id)!.push(item);
          else by.set(id, [item]);
        }
        const now: Shown[] = [];
        // on a compact line the block of the rest stands though it has no item of its own
        if (rest && all.length && c && !by.has(rest.id)) by.set(rest.id, []);
        const named = (props.blocks ?? []).map((b) => b.id).filter((id) => by.has(id));
        for (const id of new Set([...named, ...by.keys()])) {
          let b = kept.get(id);
          if (!b) {
            b = { block: blockOf(id), runs: new State<readonly Run[]>([]), bare: new State(false) };
            kept.set(id, b);
          }
          const before = new Map(b.runs.value.map((r) => [r.key, r]));
          const runs: Run[] = [];
          const list = by.get(id)!;
          let buttons: LineAction[] = [];
          let count = 0;
          const add = (run: Run) => {
            if (runs.length) {
              const key = `\u0000rule ${run.key}`;
              runs.push(before.get(key) ?? { key, rule: run.key, actions: NoActions });
            }
            runs.push(run);
          };
          const flushButtons = () => {
            if (!buttons.length) return;
            const key = runKey(count++);
            const run = before.get(key) ?? { key, actions: new State<readonly LineAction[]>([]) };
            run.actions.set(buttons);
            add(run);
            buttons = [];
          };
          for (const item of list) {
            if (!isContent(item)) {
              buttons.push(item);
              continue;
            }
            flushButtons();
            if (!item.view) continue;
            const had = before.get(item.id);
            add(had?.content === item ? had : { key: item.id, content: item, actions: NoActions });
          }
          flushButtons();
          b.runs.set(runs);
          b.bare.set(list.some((x) => isContent(x) && x.bare));
          now.push(b);
        }
        for (const id of kept.keys()) if (!now.some((b) => b.block.id === id)) kept.delete(id);
        blocks.set(now);
      }),
  );

  const hidden = (part: string) => !shown.value.has(part);

  const content = (run: Run, item: LineContent) => {
    const form = forms(item);
    const min = formsOf(item).indexOf('min');
    const part = `item:${item.id}`;
    const measured = measures.get(item);
    const told = item.width;
    const wide: ReadonlyState<number | undefined> = measured
      ? derive(measured, (w) => w[0])
      : isState(told)
        ? (told as ReadonlyState<number>)
        : new State(told as number | undefined);
    const stretch = item.stretch ?? new State(false);
    const free = derive([form, stretch], (f, s) => f !== 'icon' && s);
    const el = (
      <div
        class={classes.item}
        data-line-item={item.id}
        data-fit-part={part}
        data-stretch={derive(free, (s) => (s ? '' : undefined))}
        data-shrink={derive(form, (f) => (min >= 0 && f !== 'icon' ? '' : undefined))}
        hidden={hidden(part)}
        inert={hidden(part)}
        style={{
          width: derive([form, free, wide], (f, s, w) => (s || f === 'icon' || w === undefined ? 'auto' : `${w}px`)),
          minWidth:
            measured && min >= 0 ? derive([form, measured], (f, w) => (f === 'icon' ? '0' : `${w[min] ?? 0}px`)) : '0',
        }}
      >
        {item.view!(form)}
      </div>
    ) as HTMLElement;
    if (!measured && told === undefined) {
      // measured once a resize (its words change it), never per frame; gone, it takes no room
      observeResize(el, (entries) => {
        const w = Math.round(entries[entries.length - 1]?.contentRect.width ?? 0);
        if (!w || drawn.get(item.id) === w) return;
        drawn.set(item.id, w);
        changed.set(changed.value + 1);
      });
      onCleanup(() => drawn.delete(item.id));
    }
    return el;
  };

  const block = (b: Shown) => {
    const { id, label, menu } = b.block;
    const part = `block:${id}`;
    return (
      <div
        class={classes.block}
        data-line-block={id}
        data-fit-part={part}
        data-bare={derive(b.bare, (x) => (x ? '' : undefined))}
        data-end={b.block.end ? '' : undefined}
        data-stretch={derive([b.runs, layout, changed], (runs) =>
          runs.some((r) => r.content?.stretch?.value && formOf(r.content) !== 'icon') ? '' : undefined,
        )}
        role={derive(b.runs, (runs) => (runs.some((r) => r.content) && label ? 'group' : undefined))}
        aria-label={derive(b.runs, (runs) => (runs.some((r) => r.content) ? label : undefined))}
        hidden={hidden(part)}
        inert={hidden(part)}
      >
        <For each={b.runs} by={(r) => r}>
          {(run) =>
            run.content ? (
              content(run, run.content)
            ) : run.rule !== undefined ? (
              <span class={classes.rule} data-fit-part={ruleOf(id, run.rule)} hidden={hidden(ruleOf(id, run.rule))} />
            ) : (
              <div class={classes.buttons}>
                <Toolbar
                  source={props.source}
                  groups={derive(run.actions, (actions) => toolbarBlocks(actions, label))}
                  grouping="separators"
                  aria-label={label}
                />
              </div>
            )
          }
        </For>
        {menu ? (
          <div
            class={classes.buttons}
            data-line-menu={id}
            data-fit-part={`menu:${id}`}
            hidden={hidden(`menu:${id}`)}
            inert={hidden(`menu:${id}`)}
          >
            {menuBar(b.block, menu)}
          </div>
        ) : null}
      </div>
    );
  };

  const lineMenu = () => (
    <div
      class={classes.block}
      data-line-block={LineMenu}
      data-line-menu=""
      data-fit-part={LineMenu}
      hidden={hidden(LineMenu)}
      inert={hidden(LineMenu)}
    >
      <div class={classes.buttons}>{menuBar(undefined, props.menu)}</div>
    </div>
  );

  return (
    <Show when={derive(items, (all) => all.length > 0)}>
      {() => {
        const line = (
          <div class={classes.line} data-msui-item-line="" data-flat={props.flat ? '' : undefined}>
            {props.menu?.at === 'start' ? lineMenu() : null}
            <For each={blocks} by={(b) => b}>
              {block}
            </For>
            {props.menu?.at === 'start' ? null : lineMenu()}
          </div>
        ) as HTMLElement;
        if (sizes.button !== DefaultLineSizes.button) line.style.setProperty('--msui-line-button', `${sizes.button}px`);
        // in the page: a watch renders now and once more in the flush its mark asks for (drawn into the page, it is in
        // it by then); a host that appends it later, its first resize (it gets a box then)
        const attach = () => {
          if (!attached.value && line.isConnected) attached.set(line);
        };
        const made = new State(false);
        watch([made], () => made.value && attach());
        made.set(true);
        onCleanup(() => attached.set(undefined));
        effect(items, keepFocus(line));
        // the parts drawn as they were built (their `hidden` above), then each fit in one write
        let first = true;
        bind(fit, (f) => setAttr(line, 'data-fit', f));
        // (each new layout too: content swaps its own forms, and a focus in one that went is handed on)
        watch([shown, layout], () => {
          if (first) first = false;
          else showFit(line, shown.value);
        });
        for (const type of ['pointerover', 'pointerdown', 'focusin', 'keydown'])
          on(line, type, opening, { capture: true });
        // the free width measured once a resize (the line's own, which does not follow its fit, and its edges), unless
        // the app gives it
        const own = !props.width;
        observeResize(line, (entries) => {
          attach();
          const r = own ? entries[entries.length - 1]?.contentRect : undefined;
          if (r && r.width > 0) model.setFree(r.width + 2 * sizes.edge);
        });
        return line;
      }}
    </Show>
  );
}
