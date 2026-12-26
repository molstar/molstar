/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page without a story in its address: what it is for, stories to open, how to have one's own here. Not an error.

import { Examples } from './examples.js';
import './styles.js';

export function AboutPage() {
  return (
    <main class="about">
      <div class="about-sheet">
        <h1>Stories you can turn around</h1>
        <p class="about-lead">
          A molecular story is a scene in 3D with a text beside it, told step by step. Turn the molecule, point at it,
          go on when you are ready. This page shows the stories people make and publish with MolViewSpec.
        </p>
        <h2 id="about-examples">Open one</h2>
        <ul class="about-stories" aria-labelledby="about-examples">
          {Examples.map((e) => (
            <li>
              <a class="about-story" href={`?example=${e.id}`}>
                <img src={e.picture} alt="" width={640} height={400} loading="lazy" />
                <span class="about-words">
                  <span class="about-title">{e.title}</span>
                  <span class="about-line">{e.about}</span>
                </span>
              </a>
            </li>
          ))}
        </ul>
        <section class="about-own" aria-labelledby="about-own">
          <h2 id="about-own">Show your own</h2>
          <p>
            Write one in <a href="https://molstar.org/mol-view-stories/">MolViewStories</a> and publish it: its link
            opens here.
          </p>
          <p>
            Or give this page the address of any <code>.mvsj</code> or <code>.mvsx</code> file on the web:{' '}
            <code>?story-url=https://…/story.mvsj</code>
          </p>
        </section>
      </div>
    </main>
  );
}
