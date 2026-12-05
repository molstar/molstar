/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A tiny element builder for the selection mocks: plain DOM, no part of the package's own.

type Attrs = Record<string, string | number | boolean | undefined | ((e: any) => void)>;

/** An element with attributes (`on…` ones are listeners, `style` a CSS text) and children (text or nodes). */
export function h(tag: string, attrs: Attrs = {}, ...children: (Node | string | undefined | false)[]): HTMLElement {
  const el = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v === undefined || v === false) continue;
    if (typeof v === 'function') el.addEventListener(k.slice(2).toLowerCase(), v);
    else el.setAttribute(k, v === true ? '' : String(v));
  }
  for (const c of children) if (c !== undefined && c !== false) el.append(c);
  return el;
}

/** The styles of every mock element, scoped by class (one `<style>` a workbench). */
export const Css = `
.mk { display: grid; gap: var(--msui-space-2); font: var(--msui-text-sm) / var(--msui-leading-sm) var(--msui-font-sans); color: var(--msui-text); width: 460px; position: relative; }
.mk * { box-sizing: border-box; }
.mk-cols { display: grid; grid-template-columns: 1fr 1fr; gap: var(--msui-space-2); }
.mk-card { background: var(--msui-surface); border-radius: var(--msui-radius-md); overflow: hidden; display: grid; grid-template-rows: auto minmax(0, 1fr); }
.mk-card > header { padding: var(--msui-space-1) var(--msui-space-2); color: var(--msui-text-muted); font-size: var(--msui-text-xs); text-transform: uppercase; letter-spacing: .04em; display: flex; gap: var(--msui-space-2); align-items: center; }
.mk-card input { flex: 1; min-width: 0; font: inherit; color: inherit; background: var(--msui-surface-sunken); border: 1px solid var(--msui-line); border-radius: var(--msui-radius-sm); padding: 0 var(--msui-space-1); height: 20px; }
.mk-rows { height: 168px; overflow: auto; outline: none; }
.mk-rows:focus-visible { box-shadow: inset 0 0 0 1px var(--msui-focus); }
.mk-row { display: flex; align-items: center; gap: var(--msui-space-1); height: var(--msui-row); padding-inline-end: var(--msui-space-2); cursor: default; user-select: none; position: relative; }
.mk-row[aria-selected="true"] { background: color-mix(in oklab, var(--msui-accent) 14%, transparent); }
.mk-row[data-lit] { box-shadow: inset 2px 0 0 var(--msui-accent); }
.mk-row[data-focus] { outline: 1px solid var(--msui-focus); outline-offset: -1px; }
.mk-row[data-hover]:not([aria-selected="true"]) { background: var(--msui-control-hover); }
.mk-chev { width: 14px; text-align: center; color: var(--msui-text-subtle); flex: none; }
.mk-dot { width: 10px; height: 10px; border-radius: 2px; flex: none; }
.mk-label { flex: 1; min-width: 0; overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
.mk-muted { color: var(--msui-text-muted); font-size: var(--msui-text-xs); }
.mk-canvas { position: relative; height: 168px; background: var(--msui-surface-sunken); }
.mk-shape { position: absolute; width: 22px; height: 22px; transform: translate(-50%, -50%); outline: 2px solid transparent; outline-offset: 2px; }
.mk-shape[data-hover] { outline-color: var(--msui-text-muted); }
.mk-shape[data-selected] { outline-color: var(--msui-accent); }
.mk-shape[data-dim] { opacity: .45; }
.mk-legend { display: flex; flex-wrap: wrap; gap: var(--msui-space-2); padding: var(--msui-space-1) var(--msui-space-2); }
.mk-legend button { all: unset; display: inline-flex; gap: 4px; align-items: center; padding: 0 6px; height: 20px; border-radius: var(--msui-radius-sm); cursor: default; }
.mk-legend button[aria-pressed="true"] { background: color-mix(in oklab, var(--msui-accent) 14%, transparent); }
.mk-legend button[data-hover] { background: var(--msui-control-hover); }
.mk-bar { display: flex; align-items: center; gap: var(--msui-space-1); min-height: 28px; padding: 0 var(--msui-space-2); background: var(--msui-surface-raised); border-radius: var(--msui-radius-md); white-space: nowrap; overflow: hidden; }
.mk-bar[hidden] { display: flex; visibility: hidden; }
.mk-bar button, .mk-btn { all: unset; display: inline-flex; align-items: center; height: 22px; padding: 0 var(--msui-space-2); border-radius: var(--msui-radius-sm); background: var(--msui-control); cursor: default; flex: none; }
.mk-bar button:hover:not([aria-disabled="true"]), .mk-btn:hover { background: var(--msui-control-hover); }
.mk-bar button:focus-visible, .mk-btn:focus-visible, .mk-crumbs button:focus-visible { outline: 1px solid var(--msui-focus); }
.mk-bar button[aria-disabled="true"] { color: var(--msui-text-subtle); }
.mk-bar .mk-grow { flex: 1; min-width: 0; overflow: hidden; text-overflow: ellipsis; }
.mk-bar .mk-count { font-weight: var(--msui-weight-strong); }
.mk-log { margin: 0; color: var(--msui-text-muted); min-height: var(--msui-leading-sm); }
.mk-find { background: var(--msui-surface-raised); border-radius: var(--msui-radius-lg); box-shadow: var(--msui-shadow-float); display: grid; overflow: hidden; }
.mk-find input { font: inherit; color: inherit; background: transparent; border: 0; border-bottom: 1px solid var(--msui-line); padding: var(--msui-space-2) var(--msui-space-3); outline: none; }
.mk-find-hint { padding: var(--msui-space-1) var(--msui-space-3); color: var(--msui-text-muted); font-size: var(--msui-text-xs); min-height: 20px; }
.mk-find-list { max-height: 300px; overflow: auto; padding-bottom: var(--msui-space-1); }
.mk-cap { padding: var(--msui-space-1) var(--msui-space-3) 0; color: var(--msui-text-muted); font-size: var(--msui-text-xs); text-transform: uppercase; letter-spacing: .04em; display: flex; justify-content: space-between; }
.mk-find .mk-row { padding-inline: var(--msui-space-3); }
.mk-find .mk-row[data-focus] { background: color-mix(in oklab, var(--msui-accent) 14%, transparent); outline: none; }
.mk-more { visibility: hidden; flex: none; }
.mk-row:hover .mk-more, .mk-row[data-focus] .mk-more { visibility: visible; }
.mk-crumbs { display: flex; align-items: center; min-width: 0; overflow: hidden; white-space: nowrap; }
.mk-crumbs button { all: unset; height: 24px; padding: 0 6px; border-radius: var(--msui-radius-sm); cursor: default; flex: none; max-width: 160px; overflow: hidden; text-overflow: ellipsis; }
.mk-crumbs button:hover { background: var(--msui-control-hover); }
.mk-crumbs [aria-current] { font-weight: var(--msui-weight-strong); }
.mk-crumbs .mk-sep { color: var(--msui-text-subtle); flex: none; }
`;
