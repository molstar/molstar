/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { APIRoute } from 'astro';
import { textOf, textPages } from '../text-pages';

/** Each page as Markdown, at its address with `.md` for the last slash. */
export const getStaticPaths = async () =>
  (await textPages()).map((d) => ({ params: { slug: d.id }, props: { text: textOf(d) } }));

export const GET: APIRoute = ({ props }) =>
  new Response(props.text, { headers: { 'Content-Type': 'text/markdown; charset=utf-8' } });
