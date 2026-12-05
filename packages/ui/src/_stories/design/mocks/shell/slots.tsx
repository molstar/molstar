/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { Button } from '../../../../components/button/button.js';
import { type Child, onCleanup, Show } from '../../../../dom/index.js';
import { Stage } from '../../../../stage/stage.js';
import { StageCompactWidth, StageModel } from '../../../../stage/stage-model.js';
import { CanvasFocus, ShapesCanvas } from './canvas.js';
import { Controls, Readout } from './docking.js';

// The Slots mock (the shell draft's D6) on the real Stage: each slot one line that yields by cutting (an ellipsis, the
// whole text on hover), never by wrapping or overlapping, in the draft's order of yielding (status, then lead, then the
// row slots; the corner and the chip never); a corner stack of five parts, two shown, "3 more" and "Fewer".

export type SlotId = 'top' | 'lead' | 'status' | 'rowA' | 'rowB' | 'corner' | 'chip';

/** The draft's order of yielding: the first yields first; the rest never. */
export const YieldOrder: readonly SlotId[] = ['status', 'lead', 'rowA', 'rowB'];
const Never: ReadonlySet<SlotId> = new Set(['corner', 'chip']);

export const slotText: Record<SlotId, string> = {
  top: 'Waiting for you: confirm that the three dropped files replace the open document and its notes',
  lead: 'Playing the recorded walkthrough of the sketch, step four of eleven, at half speed',
  status: 'Saved a copy of the document to the shared folder, together with its notes and attachments',
  rowA: 'Selected: three shapes, two groups and a very long caption of a heading',
  rowB: 'Recording the session to a file in the downloads folder',
  corner: 'Zoom 100 %',
  chip: 'Editing · Done',
};

/** A slot's declared width (px): its text at an average glyph's width, and its pill's padding. */
export const naturalWidth = (id: SlotId) => Math.round(slotText[id].length * 6.6) + 20;
const MinCut = 48;
const Edge = 8;
const Gap = 8;
const TopRightW = 120;

/** What each slot may take at a stage width, by lines as the stage draws them, the yielders cut in the draft's order. */
export function slotWidths(width: number, rows: boolean): Record<SlotId, number> {
  const out = Object.fromEntries((Object.keys(slotText) as SlotId[]).map((id) => [id, naturalWidth(id)])) as Record<
    SlotId,
    number
  >;
  const line = width - 2 * Edge;
  const compact = width < StageCompactWidth;
  // The lines: the top bar alone; the lead beside the top-right column; the status alone (compact, or while the row
  // shows a bar: the stage's rule) or beside the corner; the row slots beside the corner.
  const lines: { readonly slots: readonly SlotId[]; readonly room: number }[] = [
    { slots: ['top'], room: line },
    { slots: ['lead'], room: line - TopRightW - Gap },
  ];
  const corner = out.corner;
  if (compact || rows) lines.push({ slots: ['status'], room: line });
  else lines.push({ slots: ['status'], room: line - corner - Gap });
  if (rows) lines.push({ slots: ['rowA', 'rowB'], room: line - corner - 2 * Gap });
  for (const l of lines) {
    let over = l.slots.reduce((s, id) => s + out[id], 0) - l.room;
    const order = [...l.slots].sort((a, b) => yieldRank(a) - yieldRank(b));
    // One pass at a time: each yielder down to its least before the next one gives.
    for (const id of order) {
      if (over <= 0) break;
      if (Never.has(id)) continue;
      const give = Math.min(over, Math.max(0, out[id] - MinCut));
      out[id] -= give;
      over -= give;
    }
    // Still over (the least of each reached): the last resort, every yielder shares it.
    if (over > 0) for (const id of order) if (!Never.has(id)) out[id] = Math.max(16, out[id] - over / order.length);
  }
  return out;
}

const yieldRank = (id: SlotId) => {
  const i = YieldOrder.indexOf(id);
  return i < 0 ? 99 : i;
};

/** One line, cut with an ellipsis, its whole text on hover (`title`). */
function Cut(props: { id: SlotId; widths: ReadonlyState<Record<SlotId, number>> }) {
  const text = slotText[props.id];
  return (
    <span
      data-slot={props.id}
      data-cut={derive(props.widths, (w) => (w[props.id] < naturalWidth(props.id) ? '' : undefined))}
      title={text}
      style={{
        display: 'block',
        maxWidth: Never.has(props.id) ? 'none' : derive(props.widths, (w) => `${Math.floor(w[props.id])}px`),
        height: '24px',
        lineHeight: '24px',
        padding: '0 10px',
        borderRadius: '12px',
        background: 'var(--msui-surface-raised)',
        boxShadow: 'inset 0 0 0 1px var(--msui-line), var(--msui-shadow-float)',
        color: 'var(--msui-text)',
        whiteSpace: 'nowrap',
        overflow: 'clip',
        textOverflow: 'ellipsis',
        boxSizing: 'border-box',
        pointerEvents: 'auto',
        flex: 'none',
      }}
    >
      {text}
    </span>
  );
}

/** A corner stack (`CornerStack`): the parts after the corner's own chrome, at most `max` shown, the rest behind "N more". */
export function CornerStack(props: { parts: readonly { id: string; label: string }[]; max: ReadonlyState<number> }) {
  const open = new State(false);
  const shown = derive([open, props.max], (o, m) => (o ? props.parts.length : Math.min(m, props.parts.length)));
  const pill =
    'display: inline-flex; align-items: center; height: 24px; padding: 0 10px; border-radius: 12px; background: var(--msui-surface-raised); box-shadow: inset 0 0 0 1px var(--msui-line); white-space: nowrap; pointer-events: auto;';
  return (
    <div data-corner-stack="" style="display: flex; flex-direction: column; align-items: flex-end; gap: 6px;">
      <Show when={shown}>
        {(n) =>
          props.parts.slice(0, n).map((p) => (
            <span data-stack-part={p.id} style={pill}>
              {p.label}
            </span>
          ))
        }
      </Show>
      <Show
        when={derive([open, props.max], (o, m) =>
          o ? 'fewer' : props.parts.length > m ? `${props.parts.length - m} more` : '',
        )}
      >
        {(label) => (
          <span style="pointer-events: auto;">
            <Button size="sm" variant="ghost" onClick={() => open.set(!open.value)}>
              {label === 'fewer' ? 'Fewer' : label}
            </Button>
          </span>
        )}
      </Show>
    </div>
  );
}

export const stackParts = [
  { id: 'scale', label: 'Scale 1 : 2' },
  { id: 'key', label: 'Key: 4 colours' },
  { id: 'compass', label: 'Compass' },
  { id: 'counter', label: '12 shapes' },
  { id: 'legend', label: 'Legend' },
];

/** The Slots mock's content, for the story and its twin. */
export function SlotsMock(props: { width?: number } = {}) {
  const width = new State(props.width ?? 720);
  const rows = new State(true);
  const stage = new StageModel({ empty: false, background: 'var(--msui-surface-sunken)' });
  onCleanup(() => stage.dispose());
  stage.showInRow('rowA', true);
  stage.showInRow('rowB', true);
  rows.subscribe((r) => {
    stage.showInRow('rowA', r);
    stage.showInRow('rowB', r);
  });
  const widths = derive([width, rows], (w, r) => slotWidths(w, r));
  const compact = derive(width, (w) => w < StageCompactWidth);
  const cut = (id: SlotId): Child => <Cut id={id} widths={widths} />;
  return (
    <div style="display: grid; gap: 8px;">
      <Controls>
        <label style="display: inline-flex; align-items: center; gap: 6px;">
          Width
          <input
            type="range"
            min="320"
            max="960"
            step="10"
            value={String(width.value)}
            aria-label="Stage width"
            onInput={(e) => width.set(Number((e.currentTarget as HTMLInputElement).value))}
          />
        </label>
        <Button size="sm" pressed={rows} onClick={() => rows.set(!rows.value)}>
          Row slots
        </Button>
        <Readout name="width">{derive(width, (w) => `stage ${w}`)}</Readout>
        <Readout name="cut">
          {derive(widths, (w) => {
            const cutNow = (Object.keys(w) as SlotId[]).filter((id) => w[id] < naturalWidth(id));
            return `cut: ${cutNow.length ? cutNow.join(', ') : 'none'}`;
          })}
        </Readout>
      </Controls>
      {/* The draft's rule over the stage's: the row is one line that cuts, never wraps (the stage wraps it today). */}
      <style>{'[data-mock-slots] [data-msui-stage-row] { flex-wrap: nowrap; }'}</style>
      <div
        data-mock-slots=""
        style={{
          position: 'relative',
          display: 'flex',
          width: derive(width, (w) => `${w}px`),
          height: '360px',
          borderRadius: 'var(--msui-radius-md)',
          overflow: 'hidden',
          boxShadow: 'inset 0 0 0 1px var(--msui-line)',
        }}
      >
        <Stage
          model={stage}
          canvas={<ShapesCanvas focus={new CanvasFocus()} focusOnPress={false} />}
          top={
            // The toolbar slot's chip (D6: the line over `top`), then the top bar.
            <div style="display: grid; justify-items: center; gap: 6px; padding: 8px 8px 0;">
              {cut('chip')}
              {cut('top')}
            </div>
          }
          lead={cut('lead')}
          status={cut('status')}
          row={{ rowA: () => cut('rowA'), rowB: () => cut('rowB') }}
          corner={cut('corner')}
          topRight={<CornerStack parts={stackParts} max={derive(compact, (c) => (c ? 1 : 2))} />}
        />
      </div>
    </div>
  );
}
