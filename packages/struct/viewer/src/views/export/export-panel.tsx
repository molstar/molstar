/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The Export view (viewer › Export): the Export tab, its sections as expandable wells: Image & animation (the
// strip, the preview with the dashed crop box and Auto-crop, the options' one form, the footer's output line, Copy and
// Export image), Camera (v5's facts, copy as MolViewSpec), Session & state, Upload to the state
// server, Geometry, Models; extensions' `export` sections after. Each action a command; what it did in the status line.
// A chunk of its own (`export-view.ts`): the app's start carries none of it.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { OwnAction } from '@molstar/ui/components/action/action';
import { ActionFooter } from '@molstar/ui/components/action-footer/action-footer';
import { Button } from '@molstar/ui/components/button/button';
import { Pending } from '@molstar/ui/components/button/pending';
import { Crop } from '@molstar/ui/components/crop/crop';
import { Expandable, ExpandableList } from '@molstar/ui/components/expandable/expandable';
import { FormGroup } from '@molstar/ui/components/field/row';
import { ParamsForm } from '@molstar/ui/forms/params/params-form';
import { segmentedFits } from '@molstar/ui/components/segmented/fits';
import type { IconName } from '@molstar/ui/components/icon/icon';
import { Segmented } from '@molstar/ui/components/segmented/segmented';
import { type Child, domView, effect, For, onActive, onAsked, onCleanup, Show } from '@molstar/ui/dom';
import { SectionList } from '@molstar/ui/shell/section-list';
import { ViewEmpty, ViewStack } from '@molstar/ui/components/view/blocks';
import type { ShellViewContext } from '@molstar/ui/shell/shell-model';
import { ViewHost } from '@molstar/ui/shell/view-host';
import { cropStyle } from '@molstar/ui/picture/crop-box';
import type { PictureFormatId } from '@molstar/ui/picture/format';
import type { StructPlugin } from '@molstar/struct-plugin';
import { defineStyles } from '@molstar/ui/styles/registry';
import type { ExportOutputContext } from '../../spec.js';
import type { PanelContext } from '../../panels/panel.js';
import { ViewerRoot } from '../../root.js';
import { FactList, FactRow } from '@molstar/ui/components/field/fact-row';
import { ChoiceRow } from '@molstar/ui/components/field/choice-row';
import { browserPorts } from './browser-ports.js';
import { cameraFacts, ExportFilesModel, ExportImageModel, outputsTitle, pngDataUrl, saying } from './export-model.js';

// The preview and the camera's facts (layout only, viewer › Visual language): the preview at the panel's width in the
// frame's aspect, ui's crop over it; the facts on two columns, a value cut
// with an ellipsis (its whole text a tooltip while cut: `data-tip-overflow`).
const R = `[${ViewerRoot}]`;
defineStyles(
  'struct-viewer/export',
  `@layer msui.components {
  /* the well: the picture centred in it, at most 80 units high (a tall frame narrower, never off to a side) */
  ${R} [data-export-well] {
    display: flex;
    justify-content: center;
    align-items: center;
    margin-inline: var(--msui-inner);
    min-height: calc(40 * var(--msui-unit));
    overflow: hidden;
    border-radius: var(--msui-radius-md);
    background: var(--msui-surface-sunken);
  }
  ${R} [data-export-preview] {
    flex: none;
    max-width: 100%;
  }
  ${R} [data-export-preview] img {
    display: block;
    width: 100%;
    height: 100%;
    pointer-events: none;
  }
  /* the region encoded where it is not the box moved (an Expand, an animation's fitted box): quieter, not a target */
  ${R} [data-export-encoded] {
    position: absolute;
    border: 1px dotted var(--msui-text-muted);
    pointer-events: none;
  }
  /* the crop's controls a row under the well (v5's), never over the picture or the box's handles: the switch at the
     start, Crop and Reset crop at the end */
  ${R} [data-export-crop-controls] {
    display: flex;
    align-items: center;
    gap: var(--msui-space-1);
    margin-inline: var(--msui-inner);
    min-height: var(--msui-control-height, calc(5 * var(--msui-unit)));
  }
  ${R} [data-export-crop-controls] > [data-export-spacer] {
    flex: 1;
  }
  ${R} [data-export-camera] dd {
    font-family: var(--msui-font-mono);
  }
  ${R} [data-export-copy-fallback] {
    display: grid;
    gap: var(--msui-space-2);
    justify-items: start;
  }
  ${R} [data-export-copy-fallback] img {
    display: block;
    max-width: calc(100% - 2 * var(--msui-inner));
    margin-inline: var(--msui-inner);
    border-radius: var(--msui-radius-md);
  }
  ${R} [data-export-copy-fallback] > button {
    margin-inline-start: var(--msui-inner);
  }
  ${R} [data-export-note] {
    margin: 0;
    padding-inline: var(--msui-inner);
  }
  ${R} [data-export-camera-actions] {
    display: flex;
    flex-wrap: wrap;
    gap: var(--msui-space-2);
    padding-inline: var(--msui-inner);
  }
}`,
);

/**
 * The formats this page encodes: PNG, JPEG and JPEG HDR (a JPEG with its gain map) everywhere, WebP where the browser
 * writes it (Safari before 14 did not).
 */
export function imageFormats(doc: Document | undefined = globalThis.document): PictureFormatId[] {
  let webp = false;
  try {
    webp = !!doc && doc.createElement('canvas').toDataURL('image/webp').startsWith('data:image/webp');
  } catch {
    webp = false;
  }
  return webp ? ['png', 'jpeg', 'jpeg-hdr', 'webp'] : ['png', 'jpeg', 'jpeg-hdr'];
}

/** A section's open state kept for the session (the shell's per view). */
function opened(ctx: PanelContext, id: string, first: boolean) {
  const open = new State(ctx.shell.sectionOpen(ctx.ref, id) ?? first);
  return { open, onToggle: (o: boolean) => ctx.shell.setSectionOpen(ctx.ref, id, o) };
}

/** The preview's most height: the well's 80 units (a tall frame's picture narrower, centred). */
const PreviewMostHeight = 'calc(80 * var(--msui-unit))';

/**
 * The preview: the frame's picture centred in its well, ui's crop over it (crop §1), the region encoded where it
 * differs (`encoded`) a quieter dotted outline under the box; under the well, the crop's controls (v5's `CropControls`):
 * the Auto-crop switch, and with it off Crop and, while the box is not the whole frame, Reset crop. Any change of the box
 * makes it a manual one (Auto-crop off), one given up gives Auto-crop back (`cropGesture`).
 */
export function Preview(props: { model: ExportImageModel; image: ReadonlyState<string | undefined> }) {
  const { model } = props;
  // the picture's size in the well: the frame's aspect, the well's width or its most height, whichever is less
  const size = derive(model.previewImage, (img) => {
    if (!img) return '';
    const ratio = +(img.width / img.height).toFixed(4);
    return `aspect-ratio: ${img.width} / ${img.height}; width: min(100%, calc(${PreviewMostHeight} * ${ratio}))`;
  });
  const off = derive(model.autoCrop, (on) => !on);
  // it waits for the preview to settle
  const crop = new Pending().action('crop', { label: 'Crop', run: () => model.cropToContent() });
  return (
    <div class="msui-block" style="display: grid; gap: var(--msui-space-1);">
      <div data-export-well="">
        <Crop
          value={model.box}
          onChange={(box) => model.setCrop(box)}
          gesture={model.cropGesture}
          size={model.frame}
          minSide={model.minCropPx}
          // no stop for Tab before its first picture: it is 0 × 0
          ready={derive(model.previewImage, (img) => !!img)}
          style={size}
          data={{ 'export-preview': '' }}
          over={<Show when={model.encoded}>{(c) => <div data-export-encoded="" style={cropStyle(c)} />}</Show>}
        >
          <Show when={props.image}>{(src) => <img src={src} alt="" draggable={false} />}</Show>
        </Crop>
      </div>
      <div data-export-crop-controls="" role="toolbar" aria-label="Crop">
        {/* v5's switch, its state in its label ("Auto-crop On", "Auto-crop Off") and pressed */}
        <Button size="xs" icon="crop" pressed={model.autoCrop} onClick={() => model.setAutoCrop(!model.autoCrop.value)}>
          {derive(model.autoCrop, (on) => `Auto-crop ${on ? 'On' : 'Off'}`)}
        </Button>
        <span data-export-spacer="" />
        <Show when={off}>{() => <Button size="xs" action={crop} labelled />}</Show>
        <Show when={model.cropped}>
          {() => (
            <Button size="xs" onClick={() => model.resetCrop()}>
              Reset crop
            </Button>
          )}
        </Show>
      </div>
    </div>
  );
}

/**
 * The Image section: the shared frame (the preview with its crop, Resolution, Axes, Scale, Legend: viewer › Export,
 * Outputs) for every output, then the image's own options and footer, or with `export-output` parts (an animation)
 * the Image | … switch over them and each output's view below the frame.
 */
function ImageSection(props: { ctx: PanelContext; model: ExportImageModel; act: Act }) {
  const { ctx, model } = props;
  const outputs = ctx.shell.sections('export-output');
  // the picked output's part, none for the image (nor for a part no longer there)
  const picked = derive([model.mode, outputs], (m, o) => o.find((s) => s.id === m));
  effect(outputs, (o) => model.offerOutputs(o.map((s) => s.id)));
  const outputCtx: PanelContext & ExportOutputContext = Object.assign(Object.create(ctx) as PanelContext, {
    exportFrame: model.frameForm,
  });
  return (
    <ViewStack>
      <Show when={derive(outputs, (o) => (o.length ? o : undefined))}>
        {(o) => (
          <OutputSwitch options={[['image', 'Image'], ...o.map((s) => [s.id, s.title] as const)]} value={model.mode} />
        )}
      </Show>
      <SharedFrame model={model} />
      <Show when={derive(picked, (p) => !p)}>{() => <ImageBody {...props} />}</Show>
      {/* the output's view draws the frame's rows on its form's columns (`ExportOutputContext.exportFrame`) */}
      <Show when={picked}>
        {(part) => <ViewHost renderer={part.render} ctx={outputCtx as unknown as ShellViewContext} />}
      </Show>
    </ViewStack>
  );
}

/**
 * Image | an output: a mode flipped, a strip while its names fit (ui styles §5, when a strip fits), else a labelled
 * select.
 */
function OutputSwitch(props: { options: readonly (readonly [string, string])[]; value: State<string> }) {
  // an icon and a label on each, as the other strips (the image's; an output's a film: an animation, a turntable)
  const options = props.options.map(([value, label]) => ({
    value,
    label,
    icon: (value === 'image' ? 'image' : 'film') as IconName,
  }));
  return segmentedFits(options) ? (
    <Segmented options={options} value={props.value} aria-label="Output" />
  ) : (
    <FormGroup>
      <ChoiceRow
        inset
        label="Output"
        options={props.options}
        value={props.value}
        onChange={(v) => props.value.set(v)}
      />
    </FormGroup>
  );
}

/**
 * The shared frame's preview, kept current while shown, and its crop; its rows (`frameForm`) are drawn by each output on
 * its own form's columns (one `FormGroup`: the rows of a section share one value column).
 */
function SharedFrame(props: { model: ExportImageModel }) {
  const { model } = props;
  // the preview kept current while the section is shown (the model's: viewer › Export › Image); its picture as a URL
  const image = new State<string | undefined>(undefined);
  let url: string | undefined;
  // live only while shown: a hidden tab (the scope inactive) or a folded section (unmounted) pauses it
  let stop: (() => void) | undefined;
  onActive((active) => {
    stop?.();
    stop = active ? model.watch() : undefined;
  });
  effect(model.previewImage, (img) => {
    if (!img || typeof document === 'undefined' || typeof URL === 'undefined' || !URL.createObjectURL) return;
    const canvas = document.createElement('canvas');
    canvas.width = img.width;
    canvas.height = img.height;
    const c2d = canvas.getContext?.('2d');
    if (!c2d) return;
    c2d.putImageData(new ImageData(new Uint8ClampedArray(img.data), img.width, img.height), 0, 0);
    canvas.toBlob((blob) => {
      if (!blob) return;
      if (url) URL.revokeObjectURL(url);
      url = URL.createObjectURL(blob);
      image.set(url);
    });
  });
  onCleanup(() => {
    stop?.();
    if (url) URL.revokeObjectURL(url);
  });
  return <Preview model={model} image={image} />;
}

/** The image's own options (Format, Transparent, Name, the path tracer's) and its footer (Export image, Copy). */
function ImageBody(props: { ctx: PanelContext; model: ExportImageModel; act: Act }) {
  const { model } = props;
  effect(model.request, () => void model.check());
  const image = props.act('image', { label: 'Export image', reason: model.reason }, () => model.download());
  // the clipboard takes an item made while the press lasts (Safari): no wait for its paint
  const copy = props.act(
    'copy',
    { label: 'Copy' },
    () => model.copy(),
    () => undefined,
  );
  return (
    <ViewStack>
      <Show when={model.copyFallback}>
        {(png) => (
          <div data-export-copy-fallback="">
            <p class="msui-muted" data-export-note="">
              No clipboard for images here: copy the image by hand (right-click, Copy image), or export it.
            </p>
            <img src={pngDataUrl(png)} alt="The image to copy" />
            <Button size="sm" onClick={() => model.copyFallback.set(undefined)}>
              Done
            </Button>
          </div>
        )}
      </Show>
      <FormGroup>
        <ParamsForm form={model.frameForm} />
        <ParamsForm form={model.imageForm} />
      </FormGroup>
      <ActionFooter action={image} info={model.output} secondary={copy} />
    </ViewStack>
  );
}

function CameraSection(props: { plugin: StructPlugin; files: ExportFilesModel; act: Act }) {
  const { plugin, files } = props;
  const camera = (plugin.models as unknown as { camera?: { view(id: string): ReadonlyState<never> } }).camera;
  const facts = camera ? derive(camera.view('main'), (c) => cameraFacts(c)) : undefined;
  const copy = props.act(
    'camera',
    { label: 'Copy MVS camera' },
    async () => (facts ? files.copyCamera(facts.value.mvs) : ''),
    () => undefined,
  );
  return (
    <ViewStack>
      {facts ? (
        <FactList data={{ 'export-camera': '' }}>
          <For each={derive(facts, (f) => f.rows)} by={([k]) => k}>
            {([k]) => <FactRow label={k} value={derive(facts, (f) => f.rows.find((r) => r[0] === k)?.[1] ?? '')} />}
          </For>
        </FactList>
      ) : null}
      <div data-export-camera-actions="">
        <Button size="sm" action={copy} labelled />
      </div>
    </ViewStack>
  );
}

/**
 * An action of the panel's (ui action §5): at work from its press until what it makes is saved or copied, no second one
 * meanwhile (a file twice); what it did, or why it failed, said in the status line.
 */
type Act = (
  key: string,
  look: Pick<OwnAction, 'label' | 'reason'>,
  run: () => Promise<string>,
  painted?: () => Promise<void> | undefined,
) => OwnAction;

/** A section's action through a command, greyed with the command's reason. */
function Action(props: {
  files: ExportFilesModel;
  command: string;
  label: string;
  run: () => Promise<string>;
  act: Act;
  secondary?: OwnAction;
  info?: string;
}) {
  const reason = props.files.reasonOf(props.command);
  return (
    <ActionFooter
      action={props.act(props.command, { label: props.label, reason }, props.run)}
      {...(props.secondary ? { secondary: props.secondary } : {})}
      {...(props.info ? { info: props.info } : {})}
    />
  );
}

function Section(props: {
  ctx: PanelContext;
  id: string;
  title: string | ReadonlyState<string>;
  first?: boolean;
  footer?: () => Child;
  children: () => Child;
}) {
  const o = opened(props.ctx, props.id, !!props.first);
  const el = (
    <Expandable
      title={props.title}
      open={o.open}
      onToggle={o.onToggle}
      {...(props.footer ? { footer: props.footer } : {})}
    >
      {() => <ViewStack>{props.children()}</ViewStack>}
    </Expandable>
  ) as HTMLElement;
  el.setAttribute('data-section', props.id);
  // shown at it (`view.open`'s `section`), as an added section
  onAsked(props.ctx.focus, (f) => {
    if (f !== props.id) return;
    o.open.set(true);
    queueMicrotask(() => el.scrollIntoView?.({ block: 'nearest' }));
  });
  return el;
}

export const ExportPanel = domView<PanelContext>(({ ctx }) => {
  const { plugin, viewer } = ctx;
  const ports = browserPorts();
  const say = (t: string) => viewer.status.post(t);
  const pending = new Pending();
  const act: Act = (key, look, run, painted) => pending.action(key, { ...look, run: () => saying(say, run) }, painted);
  const maxWaitMs = viewer.spec.export?.frame?.maxWaitMs;
  const image = new ExportImageModel(plugin, ports, {
    formats: imageFormats(),
    ...(maxWaitMs !== undefined ? { maxWaitMs } : {}),
    ...(viewer.spec.export?.image ? { start: viewer.spec.export.image } : {}),
  });
  onCleanup(() => image.dispose());
  // `view.export { output }` (its subject): that output picked (the command menu's "Export a video…")
  const pick = (subject: unknown) => {
    const output = (subject as { output?: unknown } | undefined)?.output;
    if (typeof output === 'string') image.mode.set(output);
  };
  pick(ctx.subject.value);
  onCleanup(ctx.subject.listen(pick));
  const files = new ExportFilesModel(plugin, ports);
  const has = (id: string) => plugin.commands.get(id) !== undefined;
  const sections = {
    image: () => (
      <Section
        ctx={ctx}
        id="image"
        title={derive(ctx.shell.sections('export-output'), (o) => outputsTitle(o.map((s) => s.title)))}
        first
      >
        {() => <ImageSection ctx={ctx} model={image} act={act} />}
      </Section>
    ),
    camera: () => (
      <Section ctx={ctx} id="camera" title="Camera">
        {() => <CameraSection plugin={plugin} files={files} act={act} />}
      </Section>
    ),
    session: () => (
      <Section
        ctx={ctx}
        id="session"
        title="Session & state"
        footer={() => (
          <Action
            files={files}
            command="session.save"
            label="Save session"
            run={() => files.saveSession('archive')}
            act={act}
            secondary={act('session.save:tree', { label: 'Save state' }, () => files.saveSession('tree'))}
          />
        )}
      >
        {() => (
          <>
            <ParamsForm form={files.session} />
            <p class="msui-muted" data-export-note="">
              A session keeps the data in the file; a state says how to build the scene again (the data load from where
              they came from). To prepare the session (how it shows, for how long), use Snapshots: a snapshot with the
              default settings is made otherwise.
            </p>
          </>
        )}
      </Section>
    ),
    geometry: () =>
      has('export.geometry') ? (
        <Section
          ctx={ctx}
          id="geometry"
          title="Geometry"
          footer={() => (
            <Action
              files={files}
              command="export.geometry"
              label="Export"
              run={() => files.exportGeometry()}
              act={act}
            />
          )}
        >
          {() => (
            <>
              {/* a format picked once: a select (ui styles §5, when a strip fits) */}
              <ParamsForm form={files.geometry} />
              <p class="msui-muted" data-export-note="">
                What the canvas shows, as a 3D file: glTF for most 3D tools, STL for printing, USDZ for AR.
              </p>
            </>
          )}
        </Section>
      ) : (
        <Section ctx={ctx} id="geometry" title="Geometry">
          {() => (
            <ViewEmpty>
              Not in this viewer: the geometry exporters (glTF, STL, OBJ, USDZ) are the geo-export extension’s.
            </ViewEmpty>
          )}
        </Section>
      ),
    models: () => (
      <Section
        ctx={ctx}
        id="models"
        title="Models"
        footer={() => (
          <Action files={files} command="export.models" label="Export" run={() => files.exportModels()} act={act} />
        )}
      >
        {() => <ParamsForm form={files.models} />}
      </Section>
    ),
  } satisfies Record<string, () => Child>;
  // added sections of a negative order come before the view's own (viewer › Export)
  const added = (before: boolean) => ({
    sections: (slot: string) =>
      derive(ctx.shell.sections(slot), (all) => all.filter((s) => (s.order ?? 0) < 0 === before)),
    sectionOpen: (view: string, section: string) => ctx.shell.sectionOpen(view, section),
    setSectionOpen: (view: string, section: string, on: boolean) => ctx.shell.setSectionOpen(view, section, on),
  });
  // those a host leaves, in its order (viewer › Composition, Pieces)
  const ids = viewer.places.pieces.sections('export', Object.keys(sections) as (keyof typeof sections)[]);
  return (
    <ExpandableList>
      <SectionList shell={added(true)} slot="export-section" ctx={ctx} collapsed />
      {ids.map((id) => sections[id]())}
      <SectionList shell={added(false)} slot="export-section" ctx={ctx} collapsed />
    </ExpandableList>
  );
});
