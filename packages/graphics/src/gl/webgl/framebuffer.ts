/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { idFactory } from '@molstar/core/util/id-factory';
import { type GLRenderingContext, isWebGL2 } from './compat.js';
import type { WebGLExtensions } from './extensions.js';
import { endRenderPass } from './render-pass.js';
import type { WebGLState } from './state.js';

/** A texture or renderbuffer by its id (the resources may wrap the objects they create, ids stay) */
export interface AttachmentRef {
  readonly kind: 'texture' | 'renderbuffer';
  readonly id: number;
}

/** A framebuffer object, what render pass attachments draw with and the WebGL compute draws into */
export interface Framebuffer {
  readonly id: number;

  bind: () => void;
  /** Number of color attachments written by draws; default 1 */
  setDrawBuffers: (count: number) => void;
  /** The textures and renderbuffers attached (layers of 3d textures as their texture) */
  getAttachments: () => readonly AttachmentRef[];
  destroy: () => void;
}

const getNextFramebufferId = idFactory();

function getFramebufferStatusDescription(gl: GLRenderingContext, status: number) {
  switch (status) {
    case gl.FRAMEBUFFER_COMPLETE:
      return 'complete';
    case gl.FRAMEBUFFER_INCOMPLETE_ATTACHMENT:
      return 'incomplete attachment';
    case gl.FRAMEBUFFER_INCOMPLETE_MISSING_ATTACHMENT:
      return 'incomplete missing attachment';
    case gl.FRAMEBUFFER_INCOMPLETE_DIMENSIONS:
      return 'incomplete dimensions';
    case gl.FRAMEBUFFER_UNSUPPORTED:
      return 'unsupported';
  }
  if (isWebGL2(gl)) {
    switch (status) {
      case gl.FRAMEBUFFER_INCOMPLETE_MULTISAMPLE:
        return 'incomplete multisample';
      case gl.RENDERBUFFER_SAMPLES:
        return 'renderbuffer samples';
    }
  }
  return 'unknown error';
}

export function checkFramebufferStatus(gl: GLRenderingContext, message?: string) {
  const status = gl.checkFramebufferStatus(gl.FRAMEBUFFER);
  if (status !== gl.FRAMEBUFFER_COMPLETE) {
    const description = getFramebufferStatusDescription(gl, status);
    throw new Error(`Framebuffer status: ${description}${message ? ` (${message})` : ''}`);
  }
}

function getFramebuffer(gl: GLRenderingContext) {
  const framebuffer = gl.createFramebuffer();
  if (framebuffer === null) {
    throw new Error('Could not create WebGL framebuffer');
  }
  return framebuffer;
}

/**
 * Allocates the storage of each attachment of framebuffers (by attachment point): textures and renderbuffers get their
 * storage when a framebuffer they are attached to is bound for use (`Framebuffer.bind`: drawing, reading, copying), not
 * when attached, so that targets of passes that never draw take no memory
 */
const AttachmentStorage = new WeakMap<WebGLFramebuffer, Map<number, { resource: AttachmentRef; ensure: () => void }>>();

/** A framebuffer of `createFramebuffer`: its GL object, also of copies (the resources wrap what they create) */
type GLFramebufferObject = Framebuffer & { getGLFramebuffer?: () => WebGLFramebuffer };

/**
 * Sets `resource` as `attachment` of `framebuffer` with what allocates its storage (`ensure`), or with `resource`
 * undefined removes the attachment
 */
export function setAttachmentStorage(
  gl: GLRenderingContext,
  framebuffer: Framebuffer,
  attachment: number,
  resource: AttachmentRef | undefined,
  ensure?: () => void,
) {
  const glFramebuffer = (framebuffer as GLFramebufferObject).getGLFramebuffer?.();
  // not an object with stand-ins of `gl` in tests
  if (typeof glFramebuffer !== 'object' || glFramebuffer === null) return;
  let storage = AttachmentStorage.get(glFramebuffer);
  if (!storage) AttachmentStorage.set(glFramebuffer, (storage = new Map()));
  // the combined point replaces the depth and stencil ones and the other way round
  if (attachment === gl.DEPTH_STENCIL_ATTACHMENT) {
    storage.delete(gl.DEPTH_ATTACHMENT);
    storage.delete(gl.STENCIL_ATTACHMENT);
  } else if (attachment === gl.DEPTH_ATTACHMENT || attachment === gl.STENCIL_ATTACHMENT) {
    storage.delete(gl.DEPTH_STENCIL_ATTACHMENT);
  }
  if (resource && ensure) storage.set(attachment, { resource, ensure });
  else storage.delete(attachment);
}

/**
 * What each attachment point of a framebuffer holds (its GL texture or renderbuffer and layer), as the attach and detach
 * methods set it: attaching the same again changes nothing, so it is skipped, without ending the open pass or making
 * the driver check the framebuffer again (passes attach their targets every frame)
 */
const Attached = new WeakMap<WebGLFramebuffer, Map<number, { object: object; layer: number }>>();

/** Whether `attachment` of `framebuffer` holds `object` at `layer` (false where untracked, e.g. stand-ins in tests) */
export function isAttached(framebuffer: Framebuffer, attachment: number, object: object | null, layer = 0) {
  const glFramebuffer = (framebuffer as GLFramebufferObject).getGLFramebuffer?.();
  if (typeof glFramebuffer !== 'object' || glFramebuffer === null || object === null) return false;
  const current = Attached.get(glFramebuffer)?.get(attachment);
  return !!current && current.object === object && current.layer === layer;
}

/** Records that `attachment` of `framebuffer` holds `object` at `layer`, nothing with `object` undefined (detached) */
export function setAttached(
  gl: GLRenderingContext,
  framebuffer: Framebuffer,
  attachment: number,
  object: object | null | undefined,
  layer = 0,
) {
  const glFramebuffer = (framebuffer as GLFramebufferObject).getGLFramebuffer?.();
  if (typeof glFramebuffer !== 'object' || glFramebuffer === null) return;
  let attached = Attached.get(glFramebuffer);
  if (!attached) Attached.set(glFramebuffer, (attached = new Map()));
  // the combined point replaces the depth and stencil ones and the other way round, as `setAttachmentStorage`
  if (attachment === gl.DEPTH_STENCIL_ATTACHMENT) {
    attached.delete(gl.DEPTH_ATTACHMENT);
    attached.delete(gl.STENCIL_ATTACHMENT);
  } else if (attachment === gl.DEPTH_ATTACHMENT || attachment === gl.STENCIL_ATTACHMENT) {
    attached.delete(gl.DEPTH_STENCIL_ATTACHMENT);
  }
  if (object) attached.set(attachment, { object, layer });
  else attached.delete(attachment);
}

/** Binds `framebuffer` to change its attachments, without allocating their storage (see `setAttachmentStorage`) */
export function bindForAttachment(gl: GLRenderingContext, framebuffer: Framebuffer) {
  const glFramebuffer = (framebuffer as GLFramebufferObject).getGLFramebuffer?.();
  if (glFramebuffer) gl.bindFramebuffer(gl.FRAMEBUFFER, glFramebuffer);
  else framebuffer.bind();
}

/** The height of the attachments of framebuffers, to flip rectangles to GL's bottom-left origin */
const AttachmentHeights = new WeakMap<Framebuffer, () => number>();

/** Records the height of an attachment of `framebuffer` (all attachments have the same size) */
export function setFramebufferHeight(framebuffer: Framebuffer, getHeight: () => number) {
  AttachmentHeights.set(framebuffer, getHeight);
}

/** The height of the attachments of `framebuffer`, 0 without attachments */
export function getFramebufferHeight(framebuffer: Framebuffer) {
  return AttachmentHeights.get(framebuffer)?.() ?? 0;
}

/** GL framebuffers with an integer texture as first color attachment, cleared with `clearBufferiv` */
const IntegerColorFramebuffers = new WeakSet<WebGLFramebuffer>();

/** Records whether the first color attachment of the bound framebuffer is an integer texture */
export function setIntegerColorAttachment(gl: GLRenderingContext, isInteger: boolean) {
  const framebuffer = gl.getParameter(gl.FRAMEBUFFER_BINDING) as WebGLFramebuffer | null;
  if (!framebuffer) return;
  if (isInteger) IntegerColorFramebuffers.add(framebuffer);
  else IntegerColorFramebuffers.delete(framebuffer);
}

/** Whether the first color attachment of the bound framebuffer is an integer texture */
export function hasIntegerColorAttachment(gl: GLRenderingContext) {
  const framebuffer = gl.getParameter(gl.FRAMEBUFFER_BINDING) as WebGLFramebuffer | null;
  return !!framebuffer && IntegerColorFramebuffers.has(framebuffer);
}

function setDrawBuffers(extensions: WebGLExtensions, count: number) {
  const { drawBuffers } = extensions;
  if (!drawBuffers) {
    if (count > 1) throw new Error('multiple draw buffers not supported');
    return;
  }
  const buffers: number[] = [];
  for (let i = 0; i < count; ++i) buffers.push(drawBuffers.COLOR_ATTACHMENT0 + i);
  drawBuffers.drawBuffers(buffers);
}

export function createFramebuffer(gl: GLRenderingContext, extensions: WebGLExtensions, state: WebGLState): Framebuffer {
  const _framebuffer = getFramebuffer(gl);

  let destroyed = false;

  const framebuffer: GLFramebufferObject = {
    id: getNextFramebufferId(),
    getGLFramebuffer: () => _framebuffer,

    bind: () => {
      // the attachments' storage before the framebuffer is used (it binds textures and renderbuffers)
      const storage = typeof _framebuffer === 'object' ? AttachmentStorage.get(_framebuffer) : undefined;
      if (storage) for (const { ensure } of storage.values()) ensure();
      gl.bindFramebuffer(gl.FRAMEBUFFER, _framebuffer);
    },
    setDrawBuffers: (count: number) => {
      endRenderPass(state);
      gl.bindFramebuffer(gl.FRAMEBUFFER, _framebuffer);
      setDrawBuffers(extensions, count);
    },
    getAttachments: () => {
      const storage = typeof _framebuffer === 'object' ? AttachmentStorage.get(_framebuffer) : undefined;
      return storage ? [...storage.values()].map((s) => s.resource) : [];
    },
    destroy: () => {
      if (destroyed) return;
      gl.deleteFramebuffer(_framebuffer);
      destroyed = true;
    },
  };
  return framebuffer;
}

//

/** A target from outside on WebGL, see `OutsideTarget` */
export type OutsideFramebufferTarget =
  | { readonly framebuffer: WebGLFramebuffer }
  | { readonly color: WebGLTexture; readonly depth?: WebGLRenderbuffer | WebGLTexture; readonly stencil?: boolean };

/**
 * A framebuffer over a target from outside (`GraphicsContext.wrapTarget`): the caller's framebuffer bound as is, or one
 * made over the caller's textures on the first bind (not while wrapping: a pass may be open), deleted by `destroy`;
 * the caller's objects stay
 */
export function createOutsideFramebuffer(gl: GLRenderingContext, outside: OutsideFramebufferTarget): Framebuffer {
  let own: WebGLFramebuffer | null = null;
  const getGLFramebuffer = () => {
    if ('framebuffer' in outside) return outside.framebuffer;
    if (own) return own;
    const fb = getFramebuffer(gl);
    gl.bindFramebuffer(gl.FRAMEBUFFER, fb);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, outside.color, 0);
    const { depth } = outside;
    if (depth) {
      const attachment = outside.stencil ? gl.DEPTH_STENCIL_ATTACHMENT : gl.DEPTH_ATTACHMENT;
      // a browser's `isRenderbuffer` throws on a texture: the class tells there; Node's GL has no
      // `WebGLRenderbuffer` global, and its `isRenderbuffer` takes either (it knows renderbuffers once bound)
      const renderbuffer =
        typeof WebGLRenderbuffer !== 'undefined' ? depth instanceof WebGLRenderbuffer : gl.isRenderbuffer(depth);
      if (renderbuffer) {
        gl.framebufferRenderbuffer(gl.FRAMEBUFFER, attachment, gl.RENDERBUFFER, depth as WebGLRenderbuffer);
      } else {
        gl.framebufferTexture2D(gl.FRAMEBUFFER, attachment, gl.TEXTURE_2D, depth as WebGLTexture, 0);
      }
    }
    try {
      checkFramebufferStatus(gl, 'a target from outside');
    } catch (e) {
      // not kept: a later bind checks (and throws) again, not draws into an incomplete framebuffer
      gl.bindFramebuffer(gl.FRAMEBUFFER, null);
      gl.deleteFramebuffer(fb);
      throw e;
    }
    own = fb;
    return own;
  };
  return {
    id: getNextFramebufferId(),
    bind: () => gl.bindFramebuffer(gl.FRAMEBUFFER, getGLFramebuffer()),
    setDrawBuffers: () => {},
    getAttachments: () => [],
    destroy: () => {
      if (own) gl.deleteFramebuffer(own);
      own = null;
    },
  };
}

export function createNullFramebuffer(): Framebuffer {
  return {
    id: getNextFramebufferId(),

    bind: () => {},
    setDrawBuffers: () => {},
    getAttachments: () => [],
    destroy: () => {},
  };
}
