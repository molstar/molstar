/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { Button } from '../../../components/button/button.js';
import { Icon, type IconName } from '../../../components/icon/icon.js';
import { Segmented } from '../../../components/segmented/segmented.js';
import { type Child, Dynamic } from '../../../dom/index.js';
import { StandInBackground } from '../../../_stories/support.js';

// A mock, crude on purpose (nothing here is the shell): a rest is its group's own, so a column's head rests while the
// groups under it stay open; the person's fold of a head still folds the column. Today and the proposal, one switch.

/** Who folded a group: none (open), the person, the app's part (a rest). */
type Fold = undefined | 'person' | 'part';

interface Column {
  readonly head: Fold;
  /** The head's active view. */
  readonly view: number;
  readonly lower: Fold;
}

interface Mock {
  readonly proposal: boolean;
  readonly left: Column;
  readonly right: Column;
}

interface Side {
  readonly key: 'left' | 'right';
  readonly head: readonly { readonly title: string; readonly icon: IconName }[];
  readonly lower: { readonly title: string; readonly icon: IconName; readonly body: () => Child };
}

const Left: Side = {
  key: 'left',
  head: [
    { title: 'Files', icon: 'folder-open' },
    { title: 'Outline', icon: 'list' },
  ],
  lower: { title: 'Notes', icon: 'scroll-text', body: () => <Rows title="Notes" /> },
};
const Right: Side = {
  key: 'right',
  head: [
    { title: 'Scene', icon: 'box' },
    { title: 'Layers', icon: 'layers' },
  ],
  lower: { title: 'Plot', icon: 'scan', body: () => <Plot /> },
};

const Start: Mock = {
  proposal: true,
  left: { head: undefined, view: 0, lower: undefined },
  right: { head: undefined, view: 0, lower: undefined },
};

/** The column folded whole: its head folded by the person (today: by anyone), or nothing of it open. */
const wholeFolded = (m: Mock, c: Column) =>
  c.head === 'person' || (!m.proposal && c.head === 'part') || (!!c.head && !!c.lower);
/** The head rested alone (the proposal): the column open, the head folded to its strip. */
const headAlone = (m: Mock, c: Column) => !wholeFolded(m, c) && !!c.head;

const where = (m: Mock, side: Side) => {
  const c = m[side.key];
  if (wholeFolded(m, c)) return side.key === 'left' ? 'folded to its edge' : 'folded into the rail';
  const head = c.head ? `the head (${side.head[c.view].title}) rested alone` : `${side.head[c.view].title} open`;
  return `${head}, ${side.lower.title} ${c.lower ? 'folded to its header' : 'open'}`;
};

/** The mock: the app's rests and wakes above, a stand-in shell under them; press the rail, the headers and the edge. */
export function HeadAloneMock() {
  const m = new State<Mock>(Start);
  const set = (key: 'left' | 'right', c: Partial<Column>) => m.set({ ...m.value, [key]: { ...m.value[key], ...c } });
  const proposal = new State<'today' | 'proposal'>('proposal');
  proposal.subscribe((p) => m.set({ ...m.value, proposal: p === 'proposal' }));
  // the app's acts: a rest folds an open group (`by: 'part'`); a wake unfolds only what the part folded
  const rest = (key: 'left' | 'right') => !m.value[key].head && set(key, { head: 'part' });
  const wake = (key: 'left' | 'right') => m.value[key].head === 'part' && set(key, { head: undefined });
  return (
    <div style="display: grid; grid-template-rows: auto auto 1fr; height: 100vh; gap: 8px; padding: 8px; box-sizing: border-box;">
      <div style="display: flex; flex-wrap: wrap; gap: 8px; align-items: end;">
        <Segmented
          label="Rules"
          value={proposal}
          options={[
            { value: 'today', label: 'Today' },
            { value: 'proposal', label: 'Proposal' },
          ]}
        />
        <Button size="sm" onClick={() => rest('right')}>
          Rest Scene's group (the app)
        </Button>
        <Button size="sm" onClick={() => wake('right')}>
          Wake it
        </Button>
        <Button size="sm" onClick={() => rest('left')}>
          Rest Files' group (the app)
        </Button>
        <Button size="sm" onClick={() => wake('left')}>
          Wake it
        </Button>
        <Button size="sm" onClick={() => m.set({ ...Start, proposal: m.value.proposal })}>
          Reset
        </Button>
      </div>
      <div style="color: var(--msui-text-muted);" aria-live="polite">
        {derive(m, (s) => `Left: ${where(s, Left)}. Right: ${where(s, Right)}.`)}
      </div>
      <Dynamic component={derive(m, (s) => () => <MockShell m={s} set={set} />)} />
    </div>
  );
}

function MockShell(props: { m: Mock; set: (key: 'left' | 'right', c: Partial<Column>) => void }) {
  const { m, set } = props;
  const l = m.left;
  const r = m.right;
  return (
    <div style="display: flex; min-height: 0; border-radius: var(--msui-radius-lg); overflow: hidden; box-shadow: var(--msui-edge); background: var(--msui-surface);">
      {wholeFolded(m, l) ? <LeftEdge m={m} set={set} /> : <ColumnView m={m} side={Left} set={set} />}
      <div
        style={`flex: 1; min-width: 0; background: ${StandInBackground}; display: grid; place-items: center; color: var(--msui-text-subtle);`}
      >
        The content
      </div>
      {wholeFolded(m, r) ? null : <ColumnView m={m} side={Right} set={set} />}
      <Rail m={m} set={set} />
    </div>
  );
}

const header =
  'display: flex; align-items: center; gap: 4px; height: 32px; flex: none; padding: 0 4px 0 8px; border-bottom: 1px solid var(--msui-line);';

function ColumnView(props: { m: Mock; side: Side; set: (key: 'left' | 'right', c: Partial<Column>) => void }) {
  const { m, side, set } = props;
  const c = m[side.key];
  const alone = headAlone(m, c);
  // the right head's strip is the rail: rested alone it draws nothing in the column; the left's is its tab header
  const head =
    alone && side.key === 'right' ? null : (
      <div
        style={`display: flex; flex-direction: column; min-height: 0; flex: ${alone ? 'none' : c.lower ? '1 1 0' : '3 1 0'};`}
      >
        <div style={header}>
          {side.head.map((v, i) => (
            <button
              type="button"
              style={`all: unset; display: flex; gap: 4px; align-items: center; padding: 0 6px; height: 24px; border-radius: var(--msui-radius-sm); cursor: pointer; ${
                i === c.view && !alone ? 'background: var(--msui-control-active);' : 'color: var(--msui-text-muted);'
              }`}
              onClick={() => set(side.key, { view: i, head: undefined })}
            >
              <Icon name={v.icon} size={14} /> {v.title}
            </button>
          ))}
          <span style="flex: 1;" />
          <FoldButton
            icon={alone ? 'chevron-down' : side.key === 'left' ? 'chevrons-left' : 'chevrons-right'}
            title={alone ? 'Unfold' : 'Fold the column'}
            onClick={() => set(side.key, { head: alone ? undefined : 'person' })}
          />
        </div>
        {alone ? null : (
          <div style="padding: 8px; overflow: auto; min-height: 0;">
            <Rows title={side.head[c.view].title} />
          </div>
        )}
      </div>
    );
  return (
    <div style="width: 240px; flex: none; display: flex; flex-direction: column; border-inline: 1px solid var(--msui-line);">
      {head}
      <div
        style={`display: flex; flex-direction: column; min-height: 0; flex: ${c.lower ? 'none' : '2 1 0'}; ${head ? 'border-top: 1px solid var(--msui-line);' : ''}`}
      >
        <div style={header}>
          <Icon name={side.lower.icon} size={14} /> {side.lower.title}
          <span style="flex: 1;" />
          <FoldButton
            icon={c.lower ? 'chevron-up' : 'chevron-down'}
            title={c.lower ? 'Unfold' : 'Fold'}
            onClick={() => set(side.key, { lower: c.lower ? undefined : 'person' })}
          />
        </div>
        {c.lower ? null : <div style="padding: 8px; overflow: auto; min-height: 0;">{side.lower.body()}</div>}
      </div>
    </div>
  );
}

/** The left column folded whole: a 28 px strip of its views' buttons, a hairline between its groups. */
function LeftEdge(props: { m: Mock; set: (key: 'left' | 'right', c: Partial<Column>) => void }) {
  const { set } = props;
  return (
    <div style="width: 28px; flex: none; display: flex; flex-direction: column; align-items: center; gap: 4px; padding-top: 4px; border-inline-end: 1px solid var(--msui-line);">
      {Left.head.map((v, i) => (
        <RailButton icon={v.icon} title={v.title} size={24} onClick={() => set('left', { head: undefined, view: i })} />
      ))}
      <div style="width: 16px; border-top: 1px solid var(--msui-line);" />
      <RailButton
        icon={Left.lower.icon}
        title={Left.lower.title}
        size={24}
        onClick={() => set('left', { head: undefined, lower: undefined })}
      />
    </div>
  );
}

/** The rail: the head's views; the column folded whole, its lower group's view too, as a section of its own. */
function Rail(props: { m: Mock; set: (key: 'left' | 'right', c: Partial<Column>) => void }) {
  const { m, set } = props;
  const r = m.right;
  const whole = wholeFolded(m, r);
  return (
    <div style="width: 40px; flex: none; display: flex; flex-direction: column; align-items: center; gap: 4px; padding-top: 4px; border-inline-start: 1px solid var(--msui-line);">
      {Right.head.map((v, i) => {
        const open = !whole && !r.head && r.view === i;
        return (
          <RailButton
            icon={v.icon}
            title={v.title}
            selected={open}
            onClick={() => {
              // the open view's button folds the column (the person's); any other shows its view, unfolding what it must
              if (open) set('right', { head: 'person' });
              else set('right', { head: undefined, view: i });
            }}
          />
        );
      })}
      {whole ? (
        <>
          <div style="width: 24px; border-top: 1px solid var(--msui-line);" />
          <RailButton
            icon={Right.lower.icon}
            title={Right.lower.title}
            onClick={() => set('right', { head: undefined, lower: undefined })}
          />
        </>
      ) : null}
    </div>
  );
}

function RailButton(props: { icon: IconName; title: string; selected?: boolean; size?: number; onClick(): void }) {
  const s = props.size ?? 32;
  return (
    <button
      type="button"
      title={props.title}
      aria-label={props.title}
      aria-selected={props.selected ? 'true' : 'false'}
      style={`all: unset; width: ${s}px; height: ${s}px; display: grid; place-items: center; border-radius: var(--msui-radius-md); cursor: pointer; ${
        props.selected
          ? 'background: var(--msui-control-active); color: var(--msui-text);'
          : 'color: var(--msui-text-muted);'
      }`}
      onClick={props.onClick}
    >
      <Icon name={props.icon} size={s === 32 ? 18 : 14} />
    </button>
  );
}

function FoldButton(props: { icon: IconName; title: string; onClick(): void }) {
  return (
    <button
      type="button"
      title={props.title}
      aria-label={props.title}
      style="all: unset; width: 24px; height: 24px; display: grid; place-items: center; border-radius: var(--msui-radius-sm); cursor: pointer; color: var(--msui-text-muted);"
      onClick={props.onClick}
    >
      <Icon name={props.icon} size={14} />
    </button>
  );
}

function Rows(props: { title: string }) {
  return (
    <div style="display: grid; gap: 4px;">
      {['First', 'Second', 'Third'].map((r) => (
        <div>
          {props.title}: {r}
        </div>
      ))}
    </div>
  );
}

/** A square plot stand-in, 200 px. */
function Plot() {
  return (
    <div
      style="width: 200px; height: 200px; border-radius: var(--msui-radius-sm); background: repeating-linear-gradient(45deg, var(--msui-accent-muted) 0 6px, transparent 6px 12px), var(--msui-surface-sunken);"
      aria-label="A plot"
    />
  );
}
