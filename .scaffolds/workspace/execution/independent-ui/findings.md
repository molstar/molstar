# Findings: independent-ui

## Lanes and gates

| Lane or gate | Merged | Items | Failures | Polish | Left |
|---|---|---|---|---|---|
| SCAF | 2026-12-22 (`8a723696d`) | 1 ✓ planted cases, self-checks; 2 ✓; 3 ✓ test types; 4 ✓; 5 ✓ | 1: a gate's tick said less than the gate asked; its evidence found in CI and written | 0 | struct slices 5 to 9 exempt by name: closed without a fold-back |
| PICS | 2026-12-22 (outside the repository) | 1 ✓ 2 ✓ 89 pictures; 3 ✓ two runs equal but one named scale-bar pixel, a planted pixel caught; 4 ✓; 5 ✓ | 0 | 0 | what looks wrong on the base, below; WebGPU and network loads not pictured |
| IDS | 2026-12-22 (`1a1d4772c`) | 1 ✓ 14 red id tests, one spec over every open door; 2 ✓ 3 red, 300,000 numbers 4.2 → 88.7 ms only with a long run of digits; 3 ✓ conformance over each codec; 4 ✓ | 5, by the review: ids rounded in a union's column, a list mixing short and long, 400 digits read as Infinity, a numbering named by digits, a helper written four times; all red, then fixed | 0 | `uint64` in Seq\* files refused until a source needs it; small ids of such a column are text in a rule |
| IDS, again | 2026-12-22 | a union tries the later members only when one rounded (depth 18: 64 ms → 0.01); an integer meets text by its digits, `:id` still tells `1` from `"1"`; the types of Seq\*'s tests and stories green | 71 types: 2 its own, 69 older; two were real faults (a track drawn with "content" for its height, a harness reader without `validators`) | 0 | two `*.quick.ts` performance files only type-checked |
| CORESMALL | 2026-12-22 | 1 ✓ the real cycle refused before, a planted dev-only one; 2 ✓ 1M atoms 113 → 79 ms; 3 ✓; 4 ✓ Struct\*'s viewer files 11 to 20% faster, ui's none, so the helper lies in Struct\*'s fixture; 5 ✓ | 0 | 1: a moved test drew at another size, put back | on this Mac's Dawn 15 tests of `webgpu-merged-arena-surfaces` and the smoothed colours' export fail, on the base too: graphics', CI is green |
| BUGS | 2026-12-22 | 1 to 9, 11 to 13 ✓ each red on the old source; 10 is FIELDS's | 4, by the review: black not picked in a light theme (then lost by undo and a session), Cancel that did not cancel, Stop lost at a start, a stale "Nothing found."; fixed | 0 | `openMenuBelow` and its kin measure once: FLOAT |
| CUT | 2026-12-22 | 1 ✓ 2 ✓ 3 ✓ 7 commits; 85 of 89 pictures the same, 3 by a spot of 4 × 2 px, the base's own on two retakes | 4, by the review: tests of what still exists gone with removed ones (rings and Shift in lists, a form's search; two more found by a second look), a host without Home given a plain icon, a design naming a parser that is gone, stale citations; fixed | 0 | pictures not taken again after the fixes: LAYERS takes them |
| SEQOWN | 2026-12-22 | 1 ✓ to 5 ✓ red first; the plasmid's ring looked at in a browser from 340 to 1000 px, before and after | 4, by the review: rings jumping at one size, labels sized from the wrong digits over a far range, "REA" where no pill is drawn, a nameless item said by its row's number; fixed | 1: at 340 px the ring's title lies over its rings, not compared with the base | a legend's eye menu has no title: SEQDOM |
| IDKEYS | 2026-12-22 | 1 to 5 ✓ 36 of 115 red on the old source; links, marks, bookmarks, a template's track reached | 3, by the review, all from the brief's own rule (a key of its written form): the answer still hung on other rows, saved addresses missed, `#3` could be a real id; the rule replaced by one without a list, less code than before | 0 | pairs read by region: `:id` finds none, as on the base; a numbered row beside an id of its digits has no address |
| VIDEO | 2026-12-22 | 1 ✓ to 4 ✓ videos decoded frame by frame; Struct\*'s export the base's to the byte (MP4, WebM, WebM at 2 Mbps), the classic one decoded, both cancelled midway | 6, by the review, all on the new entry: frames sharing a time, settings dropped unsaid, a refusal naming the wrong cause, transparency refused by default, bitmaps left open, a reused buffer; fixed | 0 | the classic export not compared with the base's; both exports look for a stop between frames only |
| VIDEO, again | 2026-12-22 | a WebGPU canvas: 40 of 40 frames right in Chrome each way it is handed over, blank a task late, said in the README; the packed package with core alone type-checks, bundles and encodes in a browser (`smoke/run.mjs frames`, by hand, not in CI) | 2, found by a hung script: a stop did not end a wait for a frame or the encoder, a lost device gave blank frames; fixed. The hang itself was not seen again | 0 | without a `signal` an encoder that never answers is waited for |
| UNDO | 2026-12-22 | the first undo after a load, 8 each, builds alternated: hide 6 ms on the base, 307 before, 7 after; colour 6, 19, 6; an added representation 5, 19, 5. The checkpoint held a changed copy of the canvas's look (BUGS), so each restore wrote it again; held by a count of the writes | read by the orchestrator, no separate review | 0 | software GL only, not a real GPU; heavy lane at the close |
| LAYERS | 2026-12-22 | 70 imports the wrong way, now none, a lint; min kB: a view's row 166 to 57, tree 183 to 123, log 185 to 137, history 175 to 121, command menu 409 to 297, params form 345 to 323; 89 pictures: no difference of this lane's | 1 and small ones: a form's level hung on which sheet loaded first; about 130 such pairs, none left, a lint | 1, by the browser: a form in a plain element lost its level; fixed. The re-review: 2 small, fixed | a timeline in a row is 32 px in a 24 px row, as before; three stories' outline never drawn |
| FIELDS | 2026-12-23 | 1 to 6 ✓ red first; every dragged field: live, one step, none when cancelled, a host two frames late; a move costs 0.13 to 0.15 ms, base 0.14 to 0.16; mouse, touch, keys, Escape in Chrome | 8 and 1 of mine (five controls followed the drag no more): fixed | 6 smaller, a lost selection on a cancel among them; fixed, one end for every edit; the last round read by the orchestrator | a commit by another in mid-drag splits the step, Escape then drops the later part; two fingers in jsdom only; `commands/command-menu/choices.tsx` keeps its own range |
| CMD | 2026-12-23 | 1 to 8 ✓; the menu opens in 3.4 to 5.4 ms, base 5.6 to 6.3; the catalogue of 435 commands 1 to 2 ms, at most 14 | 6: a stub's first pick got other arguments than its second, a search in a group said nothing matches; fixed | 7 small ones; fixed, a pending load has one end; the last round read by the orchestrator | 36 stubs do not say what they take before their part loads (Struct\*'s TODO) |
| SEQALLOC | 2026-12-23 | no lane's: with every case run the base fails the same three guards (gene pan 64.6 kB a step, rail hover 16 B; the first comparison ran the base filtered); both put right: 63.1 kB and 0 B; 171 cases within 0.2 % of the base or under | none: read by the orchestrator, 8 lines | | the gene's zoom is 1 % under its bound; a short run of the guards is in Seq\*'s merge check, the whole at the close |
| THEME | 2026-12-23 | 1 to 5 ✓; Seq\*'s canvas right in every theme, by pictures | a blocker (canvas and band black under forced colours) and 3 more (a host's `color-scheme`, a watcher a canvas, exports in forced colours); fixed, red first | none a second time: the fix round read by the orchestrator | rows declared through the plugin's root hid features' commands from a host: viewer and kinemage declare on the table's module |
| DOORS | 2026-12-23 | kB min, before and after: an icon 39.3, 2.7; tree 184.6, 117.4; commands 195.6, 94.7; form 345, 318; shell view 289, 262 | 5, none blocks: a missing reader was silent, a bound let 300 kB in; fixed | none a second time: read by the orchestrator | headless models 223 to 234, causes beside the bound; Struct\*'s bounds passed on the base already, now what is measured |
| INPUT | 2026-12-23 | today's keys held on the old code first, 10 of 10; `viewer.tsx` 801 to 664 lines | 5: in a shadow root things opened under a resting pointer, M dead on a focused row, a menu took another viewer's key; fixed, red first | none a second time: read by the orchestrator | with the focus outside an open menu Escape ends the tool before it closes the menu: three older tests hold it, kept |
| EXPORT | 2026-12-23 | 1 to 3 ✓; kB min: a picture's part without DOM 3.5, the crop 48.1; the app's crop by mouse, touch, keys; a print PNG opened, 850 × 709 | 8, none blocks: the crop measured its wrapper, a thin crop jumped when the image was refused, inches a pixel short; fixed | none a second time: read by the orchestrator | Auto-crop past WebP's side fails only at encoding (Struct\*'s TODO); no Safari, no touch device |
| BRIDGE | 2026-12-23 | a photo album in React of the library's parts alone, 519 kB min (react-dom 130), 17 steps by mouse and keys, strict mode, four closes leave no listener or sheet | none: read by the orchestrator | | seven hard places, below; React 19 not tried |

## Open items

- **failure**: the nightly heavy tests fail on the main line at `e6918d9ee`, before this work. Done when: the close's heavy
  lane is compared with the base's failures, so ours are told from those.

- Seen on the base's pictures, each for the lane named; done when its after picture is right:
  - **failure**: a log row's details run into "Retry"; a text band's bar covers the last letter; the command menu's last row
    is cut (FIND, TEXT).
  - **failure**: tab labels run together at 390 px (SHELL); the selection bar covers the scale bar (TOOLS).
  - **failure**: the fold button lies over the end of Struct\*'s band, where the ruler ends (SHELL).
  - **failure**: Seq\*'s canvas stays light in blue and contrast; Struct\*'s band and toolbar keep a blue accent in contrast
    (BUGS 11, THEME).
- On the base too: a command's form in the menu: what is under its list ("Options", a row of choices) starts left of the rows and is
  cut at the foot, with two lines over it. Done when: it stands on the rows' line, whole (FIND).
- What a page from outside met (BRIDGE), each for the lane named; done when `examples/ui-react` needs no way around:
  - Undo and Redo grey only by the manager's `context`: the app had to put the history's state in it (ACTION).
  - `Icon` brings the whole set, 22 kB, into a page whose icons are few (ACTION: an action's icon may be a glyph).
  - `installTooltips`: disposing its scope leaves the tip's element (FLOAT).
  - A part's children cannot be React nodes: a crop's picture needs a file in the library's JSX (OUTSIDE).
  - `ListSelection`'s `disabled` does not stop a click (OUTSIDE).
  - `TextInput` has no commit on blur and no gesture, so no undo step (OUTSIDE).
  - `CommandMenu` always carries the find mode, 6 kB (FIND), `Tree` its rows' moving, 8 kB (kept: measured, small).
- **failure**, graphics' (not owned): on this Mac's Dawn the export of smoothed colours reads 50 black vertices, alone on the
  base 7 of 7 runs too, so not from its move (`webgpu-arena-export.test.ts`). It has passed in CI in its old file; in the new
  one CI has not run it. Done when: the pull request's WebGPU job is read; its message says so.
- **failure**, on the base too: the genome ring's story at 420 px usually has no legend, now and then it has (0 of 4 loads over ten
  seconds, 1 of 4 pictures); it never comes later, a resize does not bring it. So `seq-ring-small` differs by chance. Done when:
  the cause is named, and the legend is there on every load, or never by a rule (SEQDOM).
- On the base too: in Struct\*'s command menu "spacefill" finds nothing, and "cartoon" lists "Clear the focus" and other
  scattered letters under its one true match. Done when: a representation's name finds its command, and scattered letters do not
  follow a whole word (CMD: done; FIND looks again).

## Questions for the next gate
