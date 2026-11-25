/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The History mock's views (views.md, History and Log; reporting.md): the History view and the Log view of
// `@molstar/ui` in the panel, each a view frame; the stage beside it with its status line (a finished run is a toast,
// a running task a pill with Cancel, an error opens the Log at its problems) and the mock's own controls. Every
// action of the mock's controls runs a command.

import { derive } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { Icon } from '@molstar/ui/components/icon/icon';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { domView, onCleanup, Show, watch } from '@molstar/ui/dom';
import { HistoryView, type HistoryViewLabels } from '@molstar/ui/history/history-view';
import { LogView } from '@molstar/ui/log/log-view';
import { ShellModel, type ShellViewDef } from '@molstar/ui/shell/shell-model';
import { ViewFrame } from '@molstar/ui/shell/view-frame';
import { inkForColor } from '@molstar/ui/stage/canvas-ink';
import { StatusLine, StatusPill } from '@molstar/ui/status/status-line';
import type { Child } from '@molstar/ui/dom';
import { type Doc, type HistoryMock } from './history-mock.js';

/** One view frame in its own shell: the view's header (its title, its action) and a body the view fills. */
function Frame(props: {
  id: string;
  title: string;
  icon: 'history' | 'scroll-text';
  actions: () => Child;
  view: () => Child;
}) {
  const shell = new ShellModel();
  const def: ShellViewDef = {
    id: props.id,
    title: props.title,
    icon: props.icon,
    fill: true,
    actions: domView(props.actions),
    render: domView(props.view),
  };
  shell.registerViews([def]);
  return <ViewFrame shell={shell} ref={props.id} def={def} placement="docked" />;
}

/** The origins by their names (the labels' `origin`): the person, a script, a linked view. */
const labels: Partial<HistoryViewLabels> = {
  origin: (kind) => ({ person: 'You', script: 'A script', link: 'A linked view', url: 'A link' })[kind] ?? kind,
};

/** The History view: Undo and Redo, the steps newest at the position, its Log one press away (the header's button). */
export function HistoryPanel(props: { mock: HistoryMock }) {
  const { mock } = props;
  return (
    <Frame
      id="history"
      title="History"
      icon="history"
      actions={() => (
        <Button
          variant="ghost"
          size="sm"
          icon={<Icon name="scroll-text" />}
          title="Open the log"
          onClick={() => mock.plugin.commands.run('view.open', { id: 'log' })}
        />
      )}
      view={() => (
        <HistoryView
          history={mock.history}
          labels={labels}
          onResult={(r) => {
            // Undo and Redo of the view are model calls here (the gap noted in the story); a refusal is said.
            if (!r.ok && r.code !== 'running') mock.status.post(r.reason, 'warning');
          }}
        />
      )}
    />
  );
}

/** The Log view: every message with its detail, the filters, a text filter; back to History by the header's button. */
export function LogPanel(props: { mock: HistoryMock }) {
  const { mock } = props;
  return (
    <Frame
      id="log"
      title="Log"
      icon="scroll-text"
      actions={() => (
        <Button
          variant="ghost"
          size="sm"
          icon={<Icon name="history" />}
          title="Open History"
          onClick={() => mock.plugin.commands.run('view.open', { id: 'history' })}
        />
      )}
      view={() => (
        <LogView
          log={mock.log}
          sourceIcons={{ data: 'download', engine: 'wrench', 'ext:anvil': 'layers', session: 'save' }}
        />
      )}
    />
  );
}

/** The panel's place: History or its Log, the person's choice. */
export function Panel(props: { mock: HistoryMock; width: number }) {
  const { mock } = props;
  return (
    <div
      ref={(el: HTMLElement) => onCleanup(installTooltips(el))}
      data-tip-edge="right"
      data-history-panel=""
      style={`width: ${props.width}px; flex: none; display: flex; flex-direction: column; min-height: 0; background: var(--msui-surface); box-shadow: -1px 0 0 var(--msui-line);`}
    >
      <Show when={derive(mock.view, (v) => v === 'history')} fallback={() => <LogPanel mock={mock} />}>
        {() => <HistoryPanel mock={mock} />}
      </Show>
    </div>
  );
}

// --- The stage: a fake canvas the document draws on ---

// Data colors (chain colors, the canvas background, the picture's own ink): the fake picture is data, not the UI.
const backgrounds: Record<Doc['background'], string> = { white: '#ffffff', gray: '#c9ccd2', black: '#0c0c0e' };
const chainA = '#4e79a7';
const chainB = '#f28e2b';
const helix = '#e15759';
const sheet = '#edc948';
const coil = '#b0b3b8';
const carbon = '#6f7378';
const oxygen = '#e15759';
const nitrogen = '#4e79a7';
const ligandColor = '#59a14f';
const waterColor = '#9ecae9';

/** The backbone's points: two chains, drawn by the type and the theme of the document. */
const chains = [
  [
    [30, 120],
    [48, 80],
    [70, 52],
    [96, 48],
    [120, 70],
    [140, 104],
    [166, 118],
    [194, 100],
  ],
  [
    [60, 150],
    [88, 140],
    [116, 130],
    [146, 142],
    [176, 150],
    [206, 138],
    [232, 118],
    [250, 90],
  ],
] as const;

function colorOf(theme: Doc['theme'], chain: number, i: number): string {
  if (theme === 'chain-id') return chain === 0 ? chainA : chainB;
  if (theme === 'element-symbol') return i % 4 === 1 ? nitrogen : i % 4 === 3 ? oxygen : carbon;
  return i < 3 ? helix : i < 5 ? sheet : coil;
}

/** The picture of a document: the background, the two chains by type and theme, the ligand, the water. */
export function sceneSvg(d: Doc): string {
  const bg = `<rect width="300" height="200" fill="${backgrounds[d.background]}"/>`;
  if (!d.structure) return bg;
  let out = bg;
  chains.forEach((points, c) => {
    if (d.type === 'cartoon') {
      for (let i = 1; i < points.length; i++) {
        out += `<path d="M${points[i - 1][0]} ${points[i - 1][1]} L${points[i][0]} ${points[i][1]}" stroke="${colorOf(d.theme, c, i)}" stroke-width="8" stroke-linecap="round" fill="none"/>`;
      }
    } else {
      for (let i = 1; i < points.length && d.type === 'ball-and-stick'; i++) {
        out += `<path d="M${points[i - 1][0]} ${points[i - 1][1]} L${points[i][0]} ${points[i][1]}" stroke="${carbon}" stroke-width="2" fill="none"/>`;
      }
      points.forEach(([x, y], i) => {
        out += `<circle cx="${x}" cy="${y}" r="${d.type === 'spacefill' ? 12 : 4.5}" fill="${colorOf(d.theme, c, i)}"/>`;
      });
    }
  });
  const r = d.ligand === 'spacefill' ? 9 : 4;
  for (const [x, y] of [
    [120, 100],
    [134, 112],
    [112, 116],
  ]) {
    out += `<circle cx="${x}" cy="${y}" r="${r}" fill="${ligandColor}"/>`;
  }
  if (d.water) {
    for (let i = 0; i < 16; i++) {
      out += `<circle cx="${20 + ((i * 53) % 262)}" cy="${16 + ((i * 37) % 170)}" r="2" fill="${waterColor}"/>`;
    }
  }
  return out;
}

function Canvas(props: { mock: HistoryMock }) {
  const { mock } = props;
  const svg = (
    <svg
      style="position: absolute; inset: 0; width: 100%; height: 100%; display: block;"
      viewBox="0 0 300 200"
      preserveAspectRatio="xMidYMid slice"
      role="img"
      aria-label="The canvas"
    />
  ) as unknown as SVGElement;
  watch([mock.doc], () => {
    svg.innerHTML = sceneSvg(mock.doc.value);
  });
  return svg as unknown as HTMLElement;
}

const rowStyle = 'display: flex; align-items: center; gap: var(--msui-space-2); flex-wrap: wrap;';

/** What the mock stands in for beside the panel: the canvas, the stage's status line, and the mock's own controls. */
export function Stage(props: { mock: HistoryMock }) {
  const { mock } = props;
  const run = (id: string, args: unknown = {}) => mock.plugin.commands.run(id, args);
  // The keys of the commands (commands.md: mod+Z, shift+mod+Z) on the page, as the viewer's key map would.
  const onKey = (e: KeyboardEvent) => {
    if (!(e.metaKey || e.ctrlKey) || e.key.toLowerCase() !== 'z') return;
    if ((e.target as HTMLElement | null)?.closest('input, textarea')) return;
    e.preventDefault();
    run(e.shiftKey ? 'history.redo' : 'history.undo');
  };
  document.addEventListener('keydown', onKey);
  onCleanup(() => document.removeEventListener('keydown', onKey));
  const removedToast = mock.removed;
  return (
    <div style="flex: 1; min-width: 0; display: grid; grid-template-rows: 1fr auto; background: var(--msui-surface-sunken);">
      <div style="position: relative; min-height: 0; overflow: hidden;">
        <Canvas mock={mock} />
        {/* The stage's status line, bottom left: a finished run is a toast, a running task a pill with Cancel, an error
            stays until dismissed and a click opens the Log at its problems. */}
        <div
          style="position: absolute; left: var(--msui-space-3); bottom: var(--msui-space-3);"
          data-mock="status"
          data-msui-theme={derive(mock.doc, (d) => inkForColor(backgrounds[d.background]).theme)}
        >
          <StatusLine
            status={mock.status}
            onOpenLog={() => run('view.open', { id: 'log' })}
            after={
              <Show when={removedToast}>
                {(name) => (
                  <StatusPill
                    icon={<Icon name="trash-2" />}
                    text={`Removed the snapshot ${name}`}
                    autoDismiss={8000}
                    onDismiss={() => mock.removed.set(undefined)}
                    after={
                      <Button size="xs" variant="ghost" onClick={() => run('snapshot.restore-removed')}>
                        Restore
                      </Button>
                    }
                  />
                )}
              </Show>
            }
          />
        </div>
      </div>
      <div
        style={`${rowStyle} padding: var(--msui-space-2) var(--msui-space-3); font-size: var(--msui-text-xs);`}
        data-mock="controls"
      >
        <strong>Mock controls</strong>
        <Button
          size="xs"
          pressed={derive(mock.doc, (d) => d.type === 'spacefill')}
          onClick={() => run('representation.set', { type: 'spacefill' })}
        >
          Show as spacefill
        </Button>
        <Button
          size="xs"
          pressed={derive(mock.doc, (d) => d.theme === 'element-symbol')}
          onClick={() => run('representation.color-by', { theme: 'element-symbol' })}
        >
          Color by element
        </Button>
        <Button
          size="xs"
          pressed={derive(mock.doc, (d) => !d.water)}
          onClick={() => run('scene.set-visibility', { node: 'water', visible: !mock.doc.value.water })}
        >
          Hide the water
        </Button>
        <Button
          size="xs"
          pressed={derive(mock.doc, (d) => d.background === 'black')}
          onClick={() => run('canvas.set', { background: mock.doc.value.background === 'black' ? 'white' : 'black' })}
        >
          Black background
        </Button>
        <Button size="xs" onClick={() => mock.changeOutside()}>
          Change outside the commands
        </Button>
        <Button size="xs" onClick={() => run('snapshot.remove', { name: 'Active site' })}>
          Remove a snapshot
        </Button>
        <Button
          size="xs"
          disabled={derive(mock.loading, (l) => !!l)}
          onClick={() => run('data.load-entry', { id: '4HHB' })}
        >
          Load 4HHB
        </Button>
        <Button
          size="xs"
          disabled={derive(mock.loading, (l) => !!l)}
          onClick={() => run('data.load-entry', { id: '1XYZ', fail: true })}
        >
          Load 1XYZ (not found)
        </Button>
        <span>⌘Z and ⇧⌘Z run history.undo and history.redo</span>
      </div>
    </div>
  );
}
