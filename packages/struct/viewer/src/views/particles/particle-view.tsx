/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The particle inspectors' views (viewer › Particles › Inspector), the chunk Scene loads at the first open of a list's
// or a cell's inspector: they draw `particle-inspector.ts`'s models with `@molstar/ui`'s rows, fields and forms, and
// draw no control of their own.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { Button } from '@molstar/ui/components/button/button';
import { openContextMenu } from '@molstar/ui/components/context-menu/context-menu';
import { Icon, type IconName } from '@molstar/ui/components/icon/icon';
import { FormGroup, FormGroupSection, ParamsForm } from '@molstar/ui/components/params/params-form';
import { TextInput } from '@molstar/ui/components/text-input/text-input';
import { TimelineRow } from '@molstar/ui/components/playback/timeline-row';
import { type Child, For, onCleanup, rovingOptions, Show } from '@molstar/ui/dom';
import { ViewHeading, ViewRow, ViewStack, ViewToolbar } from '@molstar/ui/shell/view-frame';
import type { ParticleTargetInfo } from '@molstar/struct-plugin/default';
import type { RunCommand } from '../trajectory/frames.js';
import { ParticleFrameWord, particleTimeline } from './particle-frames.js';
import {
  ParticleCellInspector,
  type ParticleInspectorHost,
  ParticleListInspector,
  targetLineText,
} from './particle-inspector.js';

/** The forms' grid: each row's edit a transaction of its own (a slider's drag: one step). */
function Pressed(props: { children: Child }) {
  return <div style="display: grid;">{props.children}</div>;
}

/** A target's mark: a spinner while it loads, the warning when it failed, else its kind. */
function targetIcon(t: ParticleTargetInfo): IconName {
  return t.state === 'loading' ? 'loader-circle' : t.state === 'failed' ? 'triangle-alert' : 'structure';
}

/** The targets (the quick section): each a row, the picked one's source under them (exported for its keyboard test). */
export function Targets(props: { i: ParticleListInspector }) {
  const { i } = props;
  const pick = (e: Event) => {
    const input = e.currentTarget as HTMLInputElement;
    const f = input.files?.[0];
    if (f) void i.openFile(f);
    input.value = '';
  };
  const attrs = { type: 'file', hidden: true, 'aria-label': 'Open a target file', onChange: pick };
  // visual-language-ignore: the browser's file picker, hidden; "Open file…" is the control
  const file = (<input {...attrs} />) as HTMLInputElement;
  const one = derive(i.targets, (ts) => ts.length === 1);
  const field = (
    <ViewToolbar label="Target source">
      <TextInput
        value={i.text}
        onInput={(v) => i.text.set(v)}
        placeholder="PDB id or URL"
        aria-label="Target source: a PDB id or a URL"
      />
      <Button size="sm" onClick={() => void i.setSource()}>
        Set
      </Button>
      <Button size="sm" variant="ghost" onClick={() => file.click()}>
        Open file…
      </Button>
      {file}
    </ViewToolbar>
  ) as HTMLElement;
  field.addEventListener('keydown', (e) => {
    if (e.key === 'Enter' && (e.target as HTMLElement).tagName === 'INPUT') void i.setSource();
  });
  /** A target set from elsewhere goes back to the file's: its row's button, or its menu for the keyboard. */
  const reset = (t: ParticleTargetInfo) => t.source.kind !== 'format';
  const backToFile = (t: ParticleTargetInfo) => {
    i.pick(t.id);
    void i.reset();
  };
  const menu = (el: HTMLElement, t: ParticleTargetInfo, at: { x: number; y: number }) =>
    openContextMenu(el.closest<HTMLElement>('.msui-root') ?? document.body, at, [
      { id: 'reset', label: "Back to the file's", icon: 'undo-2', run: () => backToFile(t) },
    ]);
  const row = (t: ParticleTargetInfo) => (
    <ViewRow
      icon={targetIcon(t)}
      label={t.name}
      description={targetLineText(t)}
      role="option"
      aria-selected={derive(i.picked, (p) => String(p?.id === t.id))}
      data-tip={t.error?.message}
      data-target={String(t.id)}
      onClick={() => i.pick(t.id)}
      onContextMenu={(e: MouseEvent) => {
        if (!reset(t)) return;
        e.preventDefault();
        menu(e.currentTarget as HTMLElement, t, { x: e.clientX, y: e.clientY });
      }}
      onKeyDown={(e: KeyboardEvent) => {
        // the option's own keys (the arrows are the list's, `rovingOptions`): Enter and Space pick it; the menu key
        // (or Shift+F10) opens its menu, the keyboard's way to its reset (its button is out of the Tab order)
        if (e.target !== e.currentTarget) return;
        if (e.key === 'Enter' || e.key === ' ') {
          e.preventDefault();
          i.pick(t.id);
        } else if ((e.key === 'ContextMenu' || (e.key === 'F10' && e.shiftKey)) && reset(t)) {
          e.preventDefault();
          const r = (e.currentTarget as HTMLElement).getBoundingClientRect();
          menu(e.currentTarget as HTMLElement, t, { x: r.left, y: r.bottom });
        }
      }}
      trailing={
        t.source.kind === 'format' ? undefined : (
          <Button
            variant="ghost"
            size="xs"
            title="Back to the file's"
            icon={<Icon name="undo-2" />}
            onClick={(e: MouseEvent) => {
              e.stopPropagation();
              backToFile(t);
            }}
          />
        )
      }
    />
  );
  return (
    <ViewStack gap="blocks">
      <ViewHeading>Targets</ViewHeading>
      <Show when={derive(i.blocked, (b) => !b)} fallback={() => <ViewRow plain label="Set by the pack" />}>
        {() => (
          <ViewStack gap="blocks">
            {/* a list of one target names it by its source and shows only the field */}
            <Show
              when={derive(one, (o) => !o)}
              fallback={() => (
                <div class="msui-list">
                  <For each={derive(i.targets, (ts) => ts.slice(0, 1))} by={(t) => t}>
                    {(t) => row(t)}
                  </For>
                </div>
              )}
            >
              {() => (
                <div style="display: grid;">
                  {/* one Tab stop, the arrows through the targets (ui's `rovingOptions`); "Show all" after the
                      listbox, not in it (a listbox holds options only) */}
                  <div
                    class="msui-list"
                    role="listbox"
                    aria-label="Targets"
                    ref={(el: HTMLElement) => onCleanup(rovingOptions(el))}
                  >
                    <For each={i.shown} by={(t) => t}>
                      {(t) => row(t)}
                    </For>
                  </div>
                  <Show
                    when={derive([i.targets, i.shown], (all, shown) => (all.length > shown.length ? all.length : 0))}
                  >
                    {(n) => (
                      <ViewRow
                        label={`Show all (${n.toLocaleString('en-US')})`}
                        role="button"
                        tabIndex={0}
                        onClick={() => i.showAll.set(true)}
                      />
                    )}
                  </Show>
                </div>
              )}
            </Show>
            {field}
          </ViewStack>
        )}
      </Show>
    </ViewStack>
  );
}

/** A list's own sections in its inspector: its facts, its targets, its frames, the source, tiles and playback forms. */
export function ParticleListBody(props: { host: ParticleInspectorHost; id: string; run: RunCommand }): Child {
  const i = new ParticleListInspector(props.host, props.id);
  onCleanup(() => i.dispose());
  const timeline = particleTimeline(props.host.plugin, props.id, props.run);
  return (
    <ViewStack gap="sections">
      <div class="msui-list" data-particle-facts="">
        <For each={i.facts} by={(f) => `${f.label}:${f.value}`}>
          {(f) => <ViewRow plain label={f.label} description={f.value} />}
        </For>
      </div>
      <Show when={derive(i.targets, (ts) => ts.length > 0)}>{() => <Targets i={i} />}</Show>
      <Show when={derive(i.info, (l) => !!l?.frames && l.frames.count > 1)}>
        {() =>
          timeline ? (
            <div class="msui-list" data-frames-row="">
              <ViewRow
                icon="trajectory"
                label="Frames"
                content={<TimelineRow model={timeline} lead={false} labels={{ frames: ParticleFrameWord }} />}
              />
            </div>
          ) : null
        }
      </Show>
      <Pressed>
        <FormGroup>
          <Show when={i.source}>
            {(f) => (
              <FormGroupSection label="Source" data={{ 'particle-section': 'source' }}>
                <ParamsForm form={f} />
              </FormGroupSection>
            )}
          </Show>
          <Show when={i.tiles}>
            {(f) => (
              <FormGroupSection label="Tiles" data={{ 'particle-section': 'tiles' }}>
                <ParamsForm form={f} />
              </FormGroupSection>
            )}
          </Show>
          <Show when={i.playback}>
            {(f) => (
              <FormGroupSection label="Playback" data={{ 'particle-section': 'playback' }}>
                <ParamsForm form={f} />
              </FormGroupSection>
            )}
          </Show>
        </FormGroup>
      </Pressed>
    </ViewStack>
  );
}

/** A unit cell's color and opacity. */
export function ParticleCellBody(props: {
  host: ParticleInspectorHost;
  list: string;
  values: ReadonlyState<{ color: number; opacity: number }>;
}): Child {
  const cell = new ParticleCellInspector(props.host, props.list, props.values.value);
  const sub = props.values.subscribe((v) => cell.follow(v));
  onCleanup(() => sub.unsubscribe());
  return (
    <Pressed>
      <ParamsForm form={cell.form} units={{ opacity: '%' }} />
    </Pressed>
  );
}
