/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A story: its scene, its text, the steps under it, View and Export. Made of what the packages give; its own are the
// layout (`styles.ts`) and the keys. It knows no address, keeps nothing and has no menu of its own: the page (`page.tsx`)
// gives it those.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { lineText, type StructPlugin } from '@molstar/struct-plugin';
import type { StructCanvas } from '@molstar/struct-viewer/canvas';
import { createMarkdownHost } from '@molstar/struct-viewer/markdown';
import { NarrationBar, StoryPlaybackBar } from '@molstar/struct-viewer/story';
import { Button } from '@molstar/ui/components/button/button';
import { openMenu } from '@molstar/ui/components/context-menu/context-menu';
import { HoverLabel } from '@molstar/ui/components/hover-label/hover-label';
import { Icon } from '@molstar/ui/components/icon/icon';
import { Markdown } from '@molstar/ui/components/markdown/markdown';
import { ScrollArea } from '@molstar/ui/components/scroll-area/scroll-area';
import { Loading, Skeleton, SkeletonText } from '@molstar/ui/components/skeleton/skeleton';
import { installTooltips } from '@molstar/ui/components/tooltip/tooltip';
import { ViewError } from '@molstar/ui/components/view/blocks';
import { type Child, domView, isEditable, on, onCleanup, Show } from '@molstar/ui/dom';
import { resolveColors } from '@molstar/ui/styles/drawing';
import { type ThemeName, ThemeAttribute } from '@molstar/ui/styles/theme';
import { lazyView, ViewHost } from '@molstar/ui/shell/view-host';
import { Popover } from '@molstar/ui/components/popover/popover';
import { type Choices, DefaultChoices } from './choices.js';
import { createStoryCanvas, type StoryPlace } from './compose.js';
import type { ExportPanelProps } from './export-panel.js';
import { isSessionSource, type StepPlace, type StorySource, StoryReader, type Told } from './reader.js';
import './styles.js';
import { pageLayout, repeatsName, startsWithHeading } from './words.js';

export { type Choices, DefaultChoices } from './choices.js';
export { storyPluginSpec } from './compose.js';
export type { StepPlace, StoryReader, StorySource } from './reader.js';

/** The size of a story's text. */
export type TextSize = 'small' | 'medium' | 'large';
export type MenuItems = Parameters<typeof openMenu>[1];

export interface StoryViewProps {
  readonly source: StorySource;
  /** What a saved file is called, without its ending; default the document's own name. */
  readonly name?: string;
  /** The step in the address; none: the story keeps to itself. */
  readonly step?: StepPlace;
  readonly text: ReadonlyState<TextSize>;
  readonly theme: ReadonlyState<ThemeName>;
  readonly choices?: Choices;
  /** It is a part of somebody's page (`<mvs-story>`), not a page of its own. */
  readonly inline?: InlineStory;
  /** The menu's rows; none: no menu. */
  readonly menu?: () => MenuItems;
  /** View and Export; default there. */
  readonly tools?: ReadonlyState<boolean>;
  /** Hears the story's name as it is known (the tab's title). */
  readonly onTitle?: (title: string | undefined) => void;
  /** Is given what reads it, once that is made. */
  readonly onReader?: (reader: StoryReader) => void;
  /** Makes the scene in the element; default the app's (`compose.ts`), a test its own. */
  readonly canvas?: (element: HTMLElement) => Promise<Pick<StructCanvas, 'plugin' | 'dispose'>>;
  readonly ref?: (element: HTMLElement) => void;
}

/**
 * A story as a part of a page: no ground of its own; the text in the page's font (`--stories-ink`, `--stories-font`);
 * the keys ← and → alone, only with the focus in it; the page's words its own (`host`).
 */
export interface InlineStory {
  /** The folder of its document: its files are the page's own. */
  readonly folders?: readonly string[];
  /** Shows it on the whole screen; none where that cannot be. */
  readonly fullScreen?: () => void;
  /** A picture that stands for the scene until it is there. */
  readonly poster?: string;
  /** What the page says where the story could not be opened. */
  readonly instead?: () => Child;
  /** Told whether nothing of the story is there yet: who draws it says so, in place of the view. */
  readonly waits?: (is: boolean) => void;
}

/** The two panels, each loaded when it is first opened. */
const LookView = lazyView<{ plugin: StructPlugin }>(() => import('./look-panel.js').then((m) => domView(m.LookPanel)), {
  what: 'View',
});
const ExportView = lazyView<ExportPanelProps>(() => import('./export-panel.js').then((m) => domView(m.ExportPanel)), {
  what: 'Export',
});
type Panel = 'look' | 'export';
const Panels = { look: 'View', export: 'Export' } as const;

export function StoryView(props: StoryViewProps) {
  const choices = props.choices ?? DefaultChoices;
  const reader = new State<StoryReader | undefined>(undefined);
  const failed = new State<string | undefined>(undefined);
  const isHidden = new State(false);
  const told = follow(reader, (r) => r?.told);
  const layout = derive([told, isHidden], (t, h) => pageLayout(t?.steps ?? [], h));
  /** The scene is there, its steps to go through. */
  const open = derive([reader, told, follow(reader, (r) => r?.opening)], (r, t, o) =>
    r && t && !t.isComing && o?.kind === 'open' ? r : undefined,
  );
  const why = derive(
    [failed, follow(reader, (r) => r?.opening)],
    (f, o) => f ?? (o?.kind === 'failed' ? o.why : undefined),
  );
  const { inline } = props;
  const place: StoryPlace = {
    ...(inline ? { host: 'embedded', folders: inline.folders ?? [] } : {}),
    isSession: isSessionSource(props.source),
  };
  const isWaiting = derive([told, why], (t, w) => !t && !w);
  if (inline?.waits) {
    const waits = isWaiting.subscribe(inline.waits);
    onCleanup(() => waits.unsubscribe());
  }
  let page!: HTMLElement;
  let scene!: HTMLElement;
  let isGone = false;
  let made: Pick<StructCanvas, 'plugin' | 'dispose'> | undefined;
  onCleanup(() => {
    isGone = true;
    reader.value?.dispose();
    void made?.dispose();
  });
  const { onTitle } = props;
  if (onTitle) {
    const title = derive(told, (t) => t?.title).subscribe(onTitle);
    onCleanup(() => title.unsubscribe());
  }

  const make = async (element: HTMLElement) => {
    failed.set(undefined);
    try {
      const canvas = await (props.canvas ?? ((el) => createStoryCanvas(el, place)))(element);
      if (isGone) return void canvas.dispose();
      made = canvas;
      const behind = () => resolveColors(page, ['var(--msui-bg)'])[0]?.[0];
      const r = new StoryReader(canvas.plugin, {
        source: props.source,
        ...(inline ? { readBy: 'host' } : {}),
        ...(props.step ? { step: props.step } : {}),
        ...(choices.background === 'page' ? { background: behind } : {}),
      });
      reader.set(r);
      props.onReader?.(r);
      if (choices.background === 'page') {
        // the steps have the page's color in them: read again with the other theme's
        let shown = props.theme.value;
        const theme = props.theme.subscribe((t) => {
          if (t !== shown) queueMicrotask(() => void r.open());
          shown = t;
        });
        onCleanup(() => theme.unsubscribe());
      }
      await r.open();
    } catch (e) {
      if (!isGone) failed.set(e instanceof Error ? e.message : String(e));
    }
  };
  let element!: HTMLElement;
  const again = () => void (reader.value ? reader.value.open() : make(element));

  const panel = new State<{ readonly of: Panel; readonly from: HTMLElement } | undefined>(undefined);
  const openPanel = (of: Panel, from: HTMLElement) => panel.set(panel.value?.of === of ? undefined : { of, from });
  const file = () => {
    const now = reader.value?.opening.value;
    return now?.kind === 'open' ? now.file : undefined;
  };
  const nameOf = () => props.name ?? file()?.().name.replace(/\.\w+$/, '') ?? 'story';

  /** Hides or shows the text; the focus goes to what turns it back, as the button pressed is gone. */
  const hide = (is: boolean) => {
    panel.set(undefined);
    isHidden.set(is);
    queueMicrotask(() => page.querySelector<HTMLElement>(is ? '.stories-show' : '.stories-more')?.focus());
  };
  /** What acts on the scene: in the text's header, or in a corner of the picture while there is no text. */
  const tools = props.tools ?? new State(true);
  const Tools = () => {
    let apart: HTMLElement | undefined;
    return (
      <>
        <Show when={open}>
          {(r) => (
            <Button
              class="stories-back"
              variant="ghost"
              icon={<Icon name="refresh-cw" />}
              title="Back to the step's view"
              onClick={() => r.show(r.plugin.models.snapshots.current.value)}
            />
          )}
        </Show>
        <Show when={derive([open, tools], (r, t) => !!r && t)}>
          {() => (
            <span class="stories-apart" ref={(el: HTMLElement) => (apart = el)}>
              <PanelButton of="look" icon="sliders-horizontal" panel={panel} onPress={openPanel} />
              <PanelButton of="export" icon="download" panel={panel} onPress={openPanel} />
            </span>
          )}
        </Show>
        <Show when={props.menu ? true : derive(open, (r) => !!r)}>
          {() => (
            <Button
              class="stories-more"
              variant="ghost"
              icon={<Icon name="ellipsis" />}
              title="More"
              aria-haspopup="menu"
              onClick={(e) => {
                // (a short row has no room for them)
                const isShort = !!apart?.isConnected && getComputedStyle(apart).display === 'none';
                more(e.currentTarget as HTMLElement, isShort);
              }}
            />
          )}
        </Show>
      </>
    );
  };
  const more = (from: HTMLElement, isShort: boolean) =>
    openMenu(
      { below: from },
      [
        ...(isShort
          ? (['look', 'export'] as const).map((of) => ({
              id: of,
              label: `${Panels[of]}…`,
              icon: of === 'look' ? ('sliders-horizontal' as const) : ('download' as const),
              group: 'tools',
              run: () => panel.set({ of, from }),
            }))
          : []),
        ...(open.value && layout.value === 'both'
          ? [
              {
                id: 'hide',
                label: 'Hide the text',
                icon: 'maximize-2' as const,
                group: 'page',
                run: () => hide(true),
              },
            ]
          : []),
        ...(inline?.fullScreen
          ? [
              {
                id: 'full',
                label: 'Full screen',
                icon: 'maximize' as const,
                group: 'page',
                run: inline.fullScreen,
              },
            ]
          : []),
        ...(props.menu?.() ?? []),
      ],
      { from },
    );

  // The story's keys, where nothing under the focus takes them (a field, a slider, a menu; the scene's own are taken
  // before): ← → a step, the others the text's.
  const onKey = (e: KeyboardEvent) => {
    const t = e.target as HTMLElement;
    if (e.defaultPrevented || e.metaKey || e.ctrlKey || e.altKey || !page.isConnected) return;
    if (isEditable(t) || t.closest?.('input, [role="menu"], [role="dialog"], [role="listbox"]')) return;
    const by = ({ ArrowLeft: -1, ArrowRight: 1 } as const)[e.key as 'ArrowLeft'];
    if (by) reader.value?.go(by, choices.wrap);
    else if (inline) return;
    else {
      const text = page.querySelector<HTMLElement>('.stories-scroll [role="region"]');
      // (the text with the focus scrolls itself; Space presses a button)
      if (!text || layout.value !== 'both' || text.contains(t)) return;
      if (e.key === ' ' && t.closest?.('button, a, summary')) return;
      const sheet = text.clientHeight * 0.85;
      const down = { ArrowUp: -48, ArrowDown: 48, ' ': e.shiftKey ? -sheet : sheet, PageUp: -sheet, PageDown: sheet }[
        e.key
      ];
      if (down === undefined) return;
      const grid = page.querySelector('.stories-grid')!;
      // (a page too low for both scrolls as a whole)
      (grid.scrollHeight > grid.clientHeight ? grid : text).scrollBy({ top: down });
    }
    e.preventDefault();
  };
  if (!inline) on<KeyboardEvent>(document, 'keydown', onKey);

  return (
    <div
      class="stories-page"
      ref={(el: HTMLElement) => {
        page = el;
        props.ref?.(el);
        installTooltips(el);
        if (inline)
          on<KeyboardEvent>(el, 'keydown', (e) => {
            onKey(e);
            // a key taken here is not the page's too: a deck of slides would turn one
            if (e.defaultPrevented) e.stopPropagation();
          });
      }}
      data-layout={layout}
      data-inline={inline ? '' : undefined}
      data-text={props.text}
      {...{ [`attr:${ThemeAttribute}`]: props.theme }}
    >
      <div class="stories-grid">
        <section
          class="stories-scene"
          role={inline ? undefined : 'main'}
          aria-label="Scene"
          ref={(el: HTMLElement) => (scene = el)}
        >
          <div
            class="stories-canvas"
            ref={(el: HTMLElement) => {
              element = el;
              // in the page first: the canvas measures it, and reads the color behind it
              queueMicrotask(() => !isGone && void make(el));
            }}
          />
          {inline?.poster ? (
            <Show when={derive(open, (r) => !r)}>
              {() => <img class="stories-poster" alt="" src={inline.poster} />}
            </Show>
          ) : null}
          <Show when={open}>
            {(r) => (
              <>
                <Show when={derive(layout, (l) => l === 'scene')}>
                  {() => (
                    <SceneTools area={scene}>
                      <Show when={isHidden}>
                        {() => (
                          <Button
                            class="stories-show"
                            variant="ghost"
                            icon={<Icon name="minimize-2" />}
                            title="Show the text"
                            onClick={() => hide(false)}
                          />
                        )}
                      </Show>
                      <Tools />
                    </SceneTools>
                  )}
                </Show>
                <Hover plugin={r.plugin} area={() => scene} />
              </>
            )}
          </Show>
          <Show when={reader}>
            {(r) => <Status reader={r} {...(inline?.waits ? { isElsewhere: isWaiting } : {})} />}
          </Show>
        </section>
        <section class="stories-text" aria-label="The story">
          <header class="stories-header">
            <span class="stories-name">
              {derive(told, (t) => (t && !repeatsName(t.title, t.steps[t.index]) ? (t.title ?? '') : ''))}
            </span>
            <Show when={derive(layout, (l) => l === 'both')}>{() => <Tools />}</Show>
          </header>
          <Show when={why}>
            {(reason) => (
              <div class="stories-body">
                <ViewError action={<Button onClick={again}>Try again</Button>}>
                  The story could not be opened. {reason}
                </ViewError>
                {inline?.instead?.()}
              </div>
            )}
          </Show>
          <Show when={derive(isWaiting, (is) => is && !inline?.waits)}>
            {() => (
              <div class="stories-body">
                <Loading label="Opening the story" class="stories-wait">
                  <Skeleton width="70%" height="28px" />
                  <SkeletonText lines={5} size="md" />
                </Loading>
              </div>
            )}
          </Show>
          <Show when={derive([open, follow(reader, (r) => r?.trouble)], (r, t) => (r ? t : undefined))}>
            {(line) => (
              <div class="stories-trouble">
                <ViewError quiet action={<Button onClick={again}>Try again</Button>}>
                  {line}
                </ViewError>
              </div>
            )}
          </Show>
          <Show when={derive([reader, told, why], (r, t, w) => (t && !w ? r : undefined))}>
            {(r) => <Reading reader={r} told={told} choices={choices} />}
          </Show>
          <div
            class="stories-foot"
            data-coming={derive(told, (t) => (t?.isComing && t.steps.length > 1 ? '' : undefined))}
          >
            <Show when={open}>
              {({ plugin }) => (
                <>
                  <NarrationBar plugin={plugin} size="lg" />
                  <StoryPlaybackBar plugin={plugin} variant="inline" options={{ wrap: choices.wrap, size: 'lg' }} />
                </>
              )}
            </Show>
          </div>
        </section>
      </div>
      <Show when={derive([panel, open], (p, r) => (p && r ? { ...p, r } : undefined))}>
        {({ of, from, r }) => (
          <Popover
            anchor={from}
            title={Panels[of]}
            column={null}
            onClose={(refocus) => {
              panel.set(undefined);
              if (refocus) from.focus();
            }}
          >
            {of === 'look' ? (
              <ViewHost renderer={LookView} ctx={{ plugin: r.plugin }} />
            ) : (
              <ViewHost renderer={ExportView} ctx={{ plugin: r.plugin, name: nameOf(), ...fileOf(file()) }} />
            )}
          </Popover>
        )}
      </Show>
    </div>
  );
}

/** How near the pointer comes to the tools over a picture before they are whole (px), and how long after a touch (ms). */
const NearTools = 96;
const TouchTime = 4000;

/** The tools where there is no text to hold them: in a corner of the picture, dim until somebody comes to them. */
function SceneTools(props: { area: HTMLElement; children: Child }) {
  const isNear = new State(false);
  let box!: HTMLElement;
  let timer: ReturnType<typeof setTimeout> | undefined;
  const touched = () => {
    isNear.set(true);
    clearTimeout(timer);
    timer = setTimeout(() => {
      timer = undefined;
      isNear.set(false);
    }, TouchTime);
  };
  onCleanup(() => clearTimeout(timer));
  const { area } = props;
  // (captured: the canvas takes its own)
  on<PointerEvent>(area, 'pointerdown', (e) => e.pointerType === 'touch' && touched(), { capture: true });
  on<PointerEvent>(
    area,
    'pointermove',
    (e) => {
      if (e.pointerType === 'touch') return;
      const { left, bottom } = box.getBoundingClientRect();
      isNear.set(e.clientX > left - NearTools && e.clientY < bottom + NearTools);
    },
    { capture: true },
  );
  on(area, 'pointerleave', () => timer === undefined && isNear.set(false));
  return (
    <div
      class="stories-tools"
      role="toolbar"
      aria-label="Scene"
      data-near={derive(isNear, (is) => (is ? '' : undefined))}
      ref={(el: HTMLElement) => (box = el)}
    >
      {props.children}
    </div>
  );
}

const fileOf = (file: (() => File) | undefined) => (file ? { file } : {});

function PanelButton(props: {
  of: Panel;
  icon: 'sliders-horizontal' | 'download';
  panel: ReadonlyState<{ readonly of: Panel } | undefined>;
  onPress: (of: Panel, from: HTMLElement) => void;
}) {
  return (
    <Button
      variant="ghost"
      icon={<Icon name={props.icon} />}
      title={Panels[props.of]}
      aria-haspopup="dialog"
      aria-expanded={derive(props.panel, (p) => p?.of === props.of)}
      onClick={(e) => props.onPress(props.of, e.currentTarget as HTMLElement)}
    />
  );
}

/** A state of what another holds: of the reader, once there is one. */
function follow<A, B>(
  of: ReadonlyState<A>,
  pick: (a: A) => ReadonlyState<B> | undefined,
): ReadonlyState<B | undefined> {
  const out = new State<B | undefined>(undefined);
  let inner: { unsubscribe(): void } | undefined;
  const outer = of.subscribe((a) => {
    inner?.unsubscribe();
    const s = pick(a);
    inner = s?.subscribe((b) => out.set(b));
    if (!s) out.set(undefined);
  });
  onCleanup(() => {
    inner?.unsubscribe();
    outer.unsubscribe();
  });
  return out.asReadonly;
}

/** The step's text, from its top at each step. */
function Reading(props: { reader: StoryReader; told: ReadonlyState<Told | undefined>; choices: Choices }) {
  const { reader, told } = props;
  const step = derive(told, (t) => t?.steps[t.index]);
  const { pictures } = props.choices;
  const host = createMarkdownHost(reader.plugin, {
    ...(pictures === 'shown' ? { images: 'policy' } : {}),
  });
  let viewport: HTMLElement | undefined;
  // what has the focus in the text goes with its step: the text itself has it then, so the keys go on
  let focused: Element | undefined;
  const hear = (el: HTMLElement) => {
    on<FocusEvent>(el, 'focusin', (e) => (focused = e.target as Element));
    on<FocusEvent>(el, 'focusout', (e) =>
      // (one taken out of the page may say so too)
      queueMicrotask(() => e.target === focused && focused?.isConnected && (focused = undefined)),
    );
  };
  const top = derive(step, (s) => s?.key).subscribe(() => {
    setTimeout(() => {
      if (!focused || focused.isConnected) return;
      focused = undefined;
      const { activeElement } = viewport!.getRootNode() as ShadowRoot | Document;
      if (!activeElement || activeElement === document.body) viewport!.focus({ preventScroll: true });
    });
    viewport?.scrollTo?.({ top: 0 });
    viewport?.closest('.stories-grid')?.scrollTo?.({ top: 0 });
  });
  onCleanup(() => top.unsubscribe());
  return (
    <ScrollArea
      class="stories-scroll"
      viewportRef={(el) => {
        viewport = el;
        hear(el);
        el.tabIndex = 0;
        el.setAttribute('role', 'region');
        el.setAttribute('aria-label', "The step's text");
      }}
    >
      <Show when={step}>
        {(s) => (
          <article class="stories-body">
            {startsWithHeading(s.description) ? null : <h1>{s.title || s.key}</h1>}
            <Markdown source={s.description} host={host} size="lg" maxImageHeight={420} />
          </article>
        )}
      </Show>
    </ScrollArea>
  );
}

/** What is under the pointer: a story's own tooltips, a residue's name. */
function Hover(props: { plugin: StructPlugin; area: () => HTMLElement }) {
  const lines = derive(props.plugin.models.hover.current, (h) => h?.lines.map(lineText) ?? []);
  return (
    <HoverLabel model={{ lines }} area={props.area} over={(t) => t instanceof HTMLCanvasElement} placement="cursor" />
  );
}

/** What runs, once it takes long: over the scene's corner, the rest of the page free; stopped by a press when very long. */
function Status(props: { reader: StoryReader; isElsewhere?: ReadonlyState<boolean> }) {
  const { reader, isElsewhere } = props;
  const words = derive(reader.busy, (b) => b?.words ?? '');
  return (
    <Show when={derive([reader.busy, isElsewhere ?? new State(false)], (b, is) => !!b && !is)}>
      {() => (
        <div class="stories-status" role="status">
          <span>{words}</span>
          <Show when={derive(reader.busy, (b) => !!b?.canStop)}>
            {() => (
              <Button variant="ghost" onClick={() => reader.stop()}>
                Cancel
              </Button>
            )}
          </Show>
        </div>
      )}
    </Show>
  );
}
