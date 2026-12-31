/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

type Custom = { readonly [key: string]: unknown } | undefined;
interface Boxes {
  readonly url?: unknown;
}
/** A background style of Mol*'s, as `custom.molstar_postprocessing.background` has it. */
interface Background {
  readonly params?: {
    readonly source?: { readonly name?: string; readonly params?: unknown };
    readonly faces?: { readonly name?: string; readonly params?: unknown };
  };
}

/**
 * The Mol*-specific addresses of a node (load.md §6), each as `f` gives it: a `coordinates` node's `molstar_boxes.url`,
 * the images of a `canvas` node's `molstar_postprocessing.background`. A new `custom`, or the same without one.
 */
export function mapCustomUrls<T extends Custom>(custom: T, f: (url: string) => string | undefined): T {
  const one = (v: unknown) => (typeof v === 'string' && v ? f(v) : v);
  const boxes = custom?.molstar_boxes as Boxes | undefined;
  let out = custom;
  if (typeof boxes?.url === 'string') out = { ...out, molstar_boxes: { ...boxes, url: one(boxes.url) } } as T;
  const post = custom?.molstar_postprocessing as { background?: Background } | undefined;
  const params = post?.background?.params;
  const { source, faces } = params ?? {};
  const image = source?.name === 'url' ? { source: { ...source, params: one(source.params) } } : undefined;
  const box =
    faces?.name === 'urls' && faces.params && typeof faces.params === 'object'
      ? { faces: { ...faces, params: Object.fromEntries(Object.entries(faces.params).map(([k, v]) => [k, one(v)])) } }
      : undefined;
  if (!image && !box) return out;
  const background = { ...post!.background, params: { ...params, ...image, ...box } };
  return { ...out, molstar_postprocessing: { ...post, background } } as T;
}
