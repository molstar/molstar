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

import { derive, type State } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import type { SwatchOption } from '@molstar/ui/components/swatches/swatches';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { type Child, defineElements, domView, onCleanup } from '@molstar/ui/dom';
import { UiElement } from '@molstar/ui/elements/ui-element';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ViewFrame } from '@molstar/ui/shell/view-frame';
import { standardParts } from '@molstar/ui/shell/standard-parts';

class DesignRoot extends UiElement<() => Child> {
  static readonly tag = 'struct-design-root';
  protected render(content: () => Child): Child {
    return content();
  }
}

defineElements([DesignRoot]);

/**
 * The drawings of proposed `@molstar/ui` states (a row's picked and hovered states), scoped to the design pages' roots.
 * They go when `@molstar/ui` has them.
 */
const proposedStyles = `
struct-design-root [data-design-row][aria-selected="true"] { background: var(--msui-control-active); }
struct-design-root [data-design-row][data-hovered], struct-design-root [data-design-row]:hover { background: var(--msui-control-hover); }
struct-design-root [data-design-row][aria-selected="true"]:hover { background: var(--msui-control-active); }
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
  /** The header's kind word ("Representation"), muted before the actions. */
  kind?: string;
  /** The header's actions (ghost sm icon buttons), as a view gives them. */
  actions?: () => Child;
  width?: number;
  height: number;
  /** A subtree in its own theme (the dark and light pair). */
  theme?: 'light' | 'dark';
  view: () => Child;
}) {
  const shell = new ShellModel({ parts: standardParts() });
  const id = `struct-design-view-${next++}`;
  const def: ShellViewDef = {
    id,
    title: props.title,
    kind: props.kind,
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

/** The common themes' data colors (they keep their values in every theme), as `Swatches` options. */
export const Themes: readonly SwatchOption<string>[] = [
  { value: 'chain-id', label: 'Chain ID', colors: ['#1b9e77', '#d95f02', '#7570b3', '#e7298a'] },
  { value: 'element-symbol', label: 'Element symbol', colors: ['#909090', '#3050f8', '#ff0d0d', '#ffff30'] },
  { value: 'secondary-structure', label: 'Secondary structure', colors: ['#ff0080', '#ffc800', '#ffffff'] },
  { value: 'hydrophobicity', label: 'Hydrophobicity', colors: ['#2166ac', '#f7f7f7', '#b2182b'] },
  { value: 'uniform', label: 'Uniform', colors: ['#9aa3ad'], dot: true },
];

/** A muted line under a view's title (proposed: the header's subtitle). */
export function Subtitle(props: { children: Child }) {
  return (
    <div class="msui-block" style="color: var(--msui-text-muted); white-space: nowrap; overflow: hidden;">
      {props.children}
    </div>
  );
}

/**
 * A block spanning the form's label and value columns (proposed: an unlabelled form row): its control at the full width
 * (a segmented strip's segments share it equally).
 */
export function FullRow(props: { children: Child }) {
  return (
    <div class="msui-block" style="display: grid;">
      {props.children}
    </div>
  );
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
    <div class="msui-block">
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
