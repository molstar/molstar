/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stage of the design pages' live examples: a UI root (styles adopted, bindings disposed with the story), a panel
// (a real view frame at a docked panel's width, on the panel's surface), the Do / Don't pair side by side with a caption
// each, and the plain drawings of the few things `@molstar/ui` does not have yet (each marked "Proposed" where it is
// shown). The boxes, captions and the page around the panels are the story's; what is inside a Do panel is the rule.

import { derive, isState, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { radioGroup } from '@molstar/ui/components/choices/radio-group';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { type Child, defineElements, domView, onCleanup } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ViewFrame } from '@molstar/ui/shell/view-frame';

class DesignRoot extends UiElement<() => Child> {
  static readonly tag = 'struct-design-root';
  protected render(content: () => Child): Child {
    return content();
  }
}

defineElements([DesignRoot]);

/**
 * The drawings of proposed `@molstar/ui` states (the picked ring, a row's picked and hovered states), scoped to the
 * design pages' roots. They go when `@molstar/ui` has them.
 */
const proposedStyles = `
struct-design-root [data-design-row][aria-selected="true"] { background: var(--msui-control-active); }
struct-design-root [data-design-row][data-hovered], struct-design-root [data-design-row]:hover { background: var(--msui-control-hover); }
struct-design-root [data-design-row][aria-selected="true"]:hover { background: var(--msui-control-active); }
struct-design-root [data-design-tile][aria-checked="true"] { outline: 2px solid var(--msui-focus); outline-offset: 2px; }
`;

/** A Storybook `render` result for a design example's JSX, on the theme's base color. */
export function design(content: () => Child): HTMLElement {
  const el = document.createElement(DesignRoot.tag) as DesignRoot;
  el.style.cssText =
    'display: block; padding: var(--msui-space-4); background: var(--msui-bg); color: var(--msui-text); font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans);';
  el.model = () => (
    <>
      <style>{proposedStyles}</style>
      {content()}
    </>
  );
  return el;
}

let next = 0;

/** A docked panel: a real view frame (header, one scroll) at a panel's width, on its surface. */
export function Panel(props: {
  title: string;
  /** The header's actions (ghost sm icon buttons), as a view gives them. */
  actions?: () => Child;
  width?: number;
  height: number;
  /** A subtree in its own theme (the dark and light pair). */
  theme?: 'light' | 'dark';
  view: () => Child;
}) {
  const shell = new ShellModel();
  const id = `struct-design-view-${next++}`;
  const def: ShellViewDef = {
    id,
    title: props.title,
    icon: 'layers',
    actions: props.actions ? domView(props.actions) : undefined,
    render: domView(props.view),
  };
  shell.registerViews([def]);
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      data-tip-edge=""
      data-msui-theme={props.theme}
      style={`display: flex; flex-direction: column; flex: none; width: ${props.width ?? 340}px; height: ${props.height}px; background: var(--msui-surface); color: var(--msui-text); box-shadow: -1px 0 0 var(--msui-line);`}
    >
      <ViewFrame shell={shell} ref={id} def={def} placement="docked" />
    </div>
  );
}

const captionHead =
  'margin: 0; font-size: var(--msui-text-md); line-height: var(--msui-leading-md); font-weight: var(--msui-weight-strong);';
const captionWhy = 'margin: 0; color: var(--msui-text-muted); max-width: 340px;';
const noteStyle =
  'margin: 0; max-width: 340px; color: var(--msui-text-muted); font-size: var(--msui-text-xs); line-height: var(--msui-leading-xs);';

/** One side of a pair: "Do" or "Don't", one line why, the panel, notes under it. */
export function Side(props: { kind: 'Do' | "Don't"; why: string; notes?: readonly Child[]; children: Child }) {
  return (
    <figure style="display: grid; gap: var(--msui-space-2); align-content: start; margin: 0;">
      <figcaption style="display: grid; gap: var(--msui-space-1);">
        <p style={captionHead}>{props.kind}</p>
        <p style={captionWhy}>{props.why}</p>
      </figcaption>
      {props.children}
      {props.notes?.map((n) => (
        <p style={noteStyle}>{n}</p>
      ))}
    </figure>
  );
}

/** A Do and a Don't side by side (wrapping under each other where the page is narrow). */
export function Pair(props: { children: Child }) {
  return (
    <div style="display: flex; flex-wrap: wrap; gap: var(--msui-space-5); align-items: start;">{props.children}</div>
  );
}

/** A caption marking a drawing of what `@molstar/ui` lacks. */
export function proposed(what: string): Child {
  return (
    <>
      Proposed <code>@molstar/ui</code> addition: {what}
    </>
  );
}

/** A caption saying a counter-example is hand-styled on purpose. */
export function handStyled(what: string): Child {
  return <>Hand-styled on purpose (the counter-example): {what}</>;
}

// ---------------------------------------------------------------------------------------------------------------------
// Plain drawings of the proposed additions. Each is the least that shows the rule; `@molstar/ui` decides the real one.

/** A theme: its name and the data colors it paints. */
export interface ThemeSwatch {
  readonly id: string;
  readonly label: string;
  readonly colors: readonly string[];
  /** A single color the person picks (Uniform): a dot on its tile says so. */
  readonly dot?: boolean;
}

/** The common themes' data colors (they keep their values in every theme). */
export const Themes: readonly ThemeSwatch[] = [
  { id: 'chain-id', label: 'Chain ID', colors: ['#1b9e77', '#d95f02', '#7570b3', '#e7298a'] },
  { id: 'element-symbol', label: 'Element symbol', colors: ['#909090', '#3050f8', '#ff0d0d', '#ffff30'] },
  { id: 'secondary-structure', label: 'Secondary structure', colors: ['#ff0080', '#ffc800', '#ffffff'] },
  { id: 'hydrophobicity', label: 'Hydrophobicity', colors: ['#2166ac', '#f7f7f7', '#b2182b'] },
  { id: 'uniform', label: 'Uniform', colors: ['#9aa3ad'], dot: true },
];

const paint = (t: ThemeSwatch) =>
  t.colors.length > 1
    ? `linear-gradient(90deg, ${t.colors.join(', ')})`
    : t.dot
      ? `radial-gradient(circle, var(--msui-surface) 0 3px, transparent 3.5px), ${t.colors[0]}`
      : t.colors[0];

/**
 * A strip of painted choices (proposed `Swatches`): the shortcuts to a theme's select, never the only way to it; a
 * single-color theme (Uniform) has a dot on its tile. Tiles
 * take the controls' shape (`--msui-radius-md`, the root's corner shape: squircles where drawn), 32 × 24, two units
 * apart in both directions so a picked tile's ring (2 px, 2 px out: a unit in all) leaves a unit clear before its
 * neighbour; the strip pads a unit above and below, so it is a header high (32) and the ring never touches the rows
 * around it; it wraps by whole tiles. A radio group by its accessible name (one tab stop, the arrows).
 */
export function Swatches(props: {
  themes?: readonly ThemeSwatch[];
  /** The theme in effect: a state that is followed (`onChange` sets its source), or where a static strip starts. */
  value: ReadonlyState<string | undefined> | string;
  onChange?(id: string): void;
  label?: string;
}) {
  const themes = props.themes ?? Themes;
  const own = isState(props.value) ? undefined : new State<string | undefined>(props.value as string);
  const value = own ?? (props.value as ReadonlyState<string | undefined>);
  const buttons: HTMLElement[] = [];
  const pick = (i: number) => {
    own?.set(themes[i].id);
    props.onChange?.(themes[i].id);
  };
  const tiles = themes.map((t, i) => {
    const el = (
      <span
        role="radio"
        aria-label={t.label}
        data-tip={t.label}
        data-design-tile=""
        onClick={() => pick(i)}
        style={`width: 32px; height: var(--msui-row); border-radius: var(--msui-radius-md); background: ${paint(t)}; box-shadow: var(--msui-edge); cursor: pointer;`}
      />
    ) as HTMLElement;
    buttons.push(el);
    return el;
  });
  const onKey = radioGroup({ keys: themes.map((t) => t.id), buttons, disabled: () => false, active: value, pick });
  return (
    <div style="display: flex; padding: var(--msui-space-1) var(--msui-inner);">
      <span
        role="radiogroup"
        aria-label={props.label ?? 'Color theme'}
        onKeyDown={(e: KeyboardEvent) => onKey(e)}
        style="display: flex; flex-wrap: wrap; gap: var(--msui-space-2);"
      >
        {tiles}
      </span>
    </div>
  );
}

/**
 * A caption over a strip (proposed: the strip's own caption): its name muted, the current value strong after it, on one
 * line at the inset. It names the value, also when the value has no shortcut in the strip.
 */
export function Caption(props: { label: string; value: Child }) {
  return (
    <div style="display: flex; gap: var(--msui-space-2); min-width: 0; padding-inline: var(--msui-inner); white-space: nowrap; overflow: hidden;">
      <span style="color: var(--msui-text-muted);">{props.label}</span>
      <span style="font-weight: var(--msui-weight-strong); overflow: hidden; text-overflow: ellipsis;">
        {props.value}
      </span>
    </div>
  );
}

/** A muted kind word in a view's header, before its actions (proposed: the header's kind). */
export function Kind(props: { children: Child }) {
  return (
    <span style="align-self: center; padding-inline-end: var(--msui-space-1); color: var(--msui-text-muted); white-space: nowrap;">
      {props.children}
    </span>
  );
}

/** A muted line under a view's title (proposed: the header's subtitle). */
export function Subtitle(props: { children: Child }) {
  return (
    <div style="padding-inline: var(--msui-inner); color: var(--msui-text-muted); white-space: nowrap; overflow: hidden;">
      {props.children}
    </div>
  );
}

/**
 * A block spanning the form's label and value columns (proposed: an unlabelled form row): its control at the full width
 * (a segmented strip's segments share it equally).
 */
export function FullRow(props: { children: Child }) {
  return <div style="display: grid; padding-inline: var(--msui-inner);">{props.children}</div>;
}

/** A crop box in fractions of the frame (0–1). */
export interface CropBox {
  readonly x: number;
  readonly y: number;
  readonly w: number;
  readonly h: number;
}

/**
 * The export card's preview of the frame (proposed: the export output's preview): the picture on its own background at
 * the card's width, the dashed crop box over it, an "Auto-crop" chip at the box's corner (pressed while on; a press
 * turns it on and puts the box back on the content). Dragging the box's right edge resizes it and turns Auto-crop off.
 * The picture's colors are data (they keep their values in every theme); the box and the chip take the picture's ink.
 */
export function FramePreview(props: {
  /** The frame's aspect (width / height). */
  aspect: number;
  /** The content's box: where Auto-crop fits the crop box (with its margin). */
  content: CropBox;
  auto: State<boolean>;
  box: State<CropBox>;
}) {
  const { auto, box } = props;
  const pct = (v: number) => `${(v * 100).toFixed(2)}%`;
  let frame!: HTMLElement;
  const drag = (e: PointerEvent) => {
    const start = e.clientX;
    const b0 = box.value;
    const width = frame.getBoundingClientRect().width;
    (e.currentTarget as HTMLElement).setPointerCapture(e.pointerId);
    const move = (m: PointerEvent) => {
      const w = Math.min(1 - b0.x, Math.max(0.05, b0.w + (m.clientX - start) / width));
      auto.set(false);
      box.set({ ...b0, w });
    };
    const up = () => {
      window.removeEventListener('pointermove', move);
      window.removeEventListener('pointerup', up);
    };
    window.addEventListener('pointermove', move);
    window.addEventListener('pointerup', up);
  };
  const toggle = () => {
    const on = !auto.value;
    auto.set(on);
    if (on) box.set(props.content);
  };
  return (
    <div style="padding-inline: var(--msui-inner);">
      <div
        ref={(el: HTMLElement) => {
          frame = el;
        }}
        role="img"
        aria-label="The frame to export"
        style={`position: relative; aspect-ratio: ${props.aspect}; border-radius: var(--msui-radius-md); overflow: hidden; background: radial-gradient(circle at 46% 48%, #e7298a 0 9%, transparent 9.5%), radial-gradient(circle at 54% 40%, #7570b3 0 10%, transparent 10.5%), radial-gradient(circle at 50% 60%, #1b9e77 0 12%, transparent 12.5%), radial-gradient(circle at 44% 66%, #d95f02 0 8%, transparent 8.5%), #20242b; color: #ffffff;`}
      >
        <div
          data-design-crop=""
          style={derive(
            box,
            (b) =>
              `position: absolute; left: ${pct(b.x)}; top: ${pct(b.y)}; width: ${pct(b.w)}; height: ${pct(b.h)}; outline: 1px dashed currentColor; outline-offset: -1px;`,
          )}
        >
          <span
            aria-label="Drag to crop"
            data-tip="Drag to crop"
            onPointerDown={drag}
            style="position: absolute; right: -4px; top: 50%; width: 8px; height: 16px; margin-top: -8px; border-radius: var(--msui-radius-sm); background: currentColor; cursor: ew-resize;"
          />
        </div>
        <span style="position: absolute; right: var(--msui-space-1); top: var(--msui-space-1);" data-msui-theme="dark">
          <Button size="xs" pressed={auto} onClick={toggle} title="Fit the crop to the content">
            Auto-crop
          </Button>
        </span>
      </div>
    </div>
  );
}
