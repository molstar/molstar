# Code review: the palette offers to load what is typed

By code and in Chrome (dev build of `apps/struct-viewer`, every outside request answered by the test).

## To mend, worst first

1. **High. A typed session or story address drops the scene, and Undo does not bring it back.**
   - Case: 1CBS and 1CRN loaded, `https://files.test/y.molsx` typed (a session with 1CBS), Enter. The row says only
     "Load y.molsx from files.test". After: 1CBS alone, steps still `crn.cif, kept.bcif`, no step for the session. Undo
     says "Undid crn.cif" and changes nothing; the next Undo empties the scene. `x.mvsj` the same: the scene replaced, no
     step.
   - Not the row's own fault: `data.load-url` run by code and `data.load-files` (a `.molsx`) do the same. `session.open`
     with the same bytes is right: a step "Open session", and its Undo brings both structures back (`_spec/session.md`:
     "commit: one undo step"). So the step is lost when `session.open` runs inside the load's group (`openWith`,
     `load/pipeline.ts`). Why there was not traced; whether master has it was not checked.
   - Cure: one undo step by every door, with a test that loads a scene, opens a session by address and by file, and
     undoes. The row should say what it does: "Open session y.molsx from files.test (replaces the scene)".
2. **Medium. A plain number of 4 digits loads an entry.** `1000`, `1200`, `2024`, `9999`: the only row is "Load 1000 from
   PDB", highlighted, so Enter downloads it. A number is more often a residue, a year or a size than an entry. Cure: 4
   digits alone keep the row but not the highlight, or not the first place; an id with a letter stays as it is.
3. **Low. A load row goes above a match in the scene.** `2ecc` (1CBS loaded): "Load 2ECC from PDB" is first, "Select
   entity 2: RETINOIC ACID" second. Rare, by the shape of the text; the same cure is not needed.
4. **Low. A row for an address the app will refuse.** `http://files.test/x.pdb` and `https://u:PASS@files.test/x.pdb` are
   offered as if they load, then "the scheme http: is not allowed" / "credentials in the location". Nothing is asked of
   the network. Cure: the policy's answer as the row's `reason` (it needs no request).
5. **Low. One source that throws takes all rows away.** A host's `reads` that throws: no row for `1jj2`, `1000` or an
   `https:` address, though PDB reads them (said once in the Log). `reads` that gives `true` or a promise makes "Load Data
   from SWISS-MODEL". Cure: a `try` around each source in `loadRows`, and only a non-empty string taken.
6. **Low. A long name hides the host.** With a name of 200 letters the row is cut at the menu's edge before "from
   files.test", with no ellipsis, at 1300 and 400 px. Cure: cut the name, keep the host.
7. **Low. `withoutPassword`'s new form takes some plain text for a password.** `?q=a:b@c.d` becomes `?q=c.d`. Kept as they
   are: `npm:react@18.2.0`, `mailto:me@b.test`, `12:30@home`. Erring this way is the safe one; worth a line in the comment.

## Holds

- **Words**: none of the 946 titles, ids, aliases and group titles of the app's commands, nor any beginning of one or of a
  word in it, has the shape of an id. `undo`, `move`, `3d`, `ret`, `1cbs 1jj2`, `1cbs/A`, `1cbs.cif` give no load row.
- **Enter takes the text as typed**, not the row still drawn: `1jj2` changed to `1cbs` with Enter in the same task loaded
  1CBS; text and Enter in the same task as the menu opened loaded 1JJ2 (3 of 3); `1jj22` loaded nothing. On this loaded
  machine the first row was drawn 0.3 to 4 s after the menu opened, the old list shown until then.
- **Passwords and keys**: `PASS` and `S3CRET` of `https://u:PASS@files.test/x.pdb?token=S3CRET` were in no row, attribute,
  visible text, open Log, status, `localStorage`, `sessionStorage` or console, after a refused and after a failed load.
  The recent list keeps the command alone, without its arguments, and the row's pick adds nothing to it.
  `?u=user:PASS@b.test/x`, encoded too, is now cleaned.
- **Schemes**: no row for `file:`, `javascript:`, `data:`, `blob:`, `//host/…` or a host without a scheme.
- **Private hosts** (`localhost`, `127.0.0.1`, `192.168.1.4`, `[::1]`, `169.254.169.254`, `nas.local`) are offered and named
  in the row; `https://192.168.1.4/x.pdb` was asked for after Enter. It is the person's own typing, so no fault here.
- **Nothing fetched while typing**: no request but the app's own code over 46 texts.
- **One id, one row** with the app's sources. A host's source that reads the same id gives a second row that names itself.
- **Structures add**: `1jj2` with a scene loaded kept it and made one step. Opening the menu and typing changed nothing.
  The same id typed again while it loads joined the load under way.
- **Keys and reader**: combobox, `aria-controls`, `aria-activedescendant` on an option whose text is "Load 1JJ2 from PDB",
  `aria-selected`. The row stays the same node while the scene changes behind it. Nothing says a new row by a live region.
- **A slow `reads`**: asked once a key. At 120 ms each, 12 characters and Enter took 1.5 s, and loaded the right entry.
- **`withoutPassword`'s speed**: at most 64 ms on a made-up 9,000 letters (`=a:` repeated), under 1 ms on the others.

## Not checked

A real screen reader (only the attributes); IME typing; the page menu; Safari and Firefox; an app without
`data.load-entry` or `data.load-url`. Seen beside it, not followed: an answer that is no PDB file logs a `TypeError` from
`trajectoryProps` (`engine/core/src/state/formats/trajectory/helpers.ts`) in the console before the load fails.

## Second read: a scene replaced is one step (finding 1)

- **Mended.** By address, file and `session.open`, each session or story is one step, and Undo and Redo bring the right scene: several steps, after Next, the same one twice (two steps), two files, `append`, two opened quickly in every order tried; a failed story or one stopped by ✕ gives the old scene back without Undo, no step. `host` and `script` loads make one step each, as a person's (the same `document` again none). In Chrome the row says "Open MolViewSpec x.mvsj from files.test (replaces the scene)".
- **Medium, open: the story is not part of it.** ✕ while it builds (reading is safe) and a story that fails keep the old scene but leave the new story's steps, the old story lost for good (`Old 0..2` → `New 0, New 1`, no title; after the failure Next fails too), though `LoadsModel.cancel` says "nothing of it stays". After Undo the panel still says "Step 0, 1/2" of the undone story, and Next replaces the restored scene with no step and drops Redo. Undo does not stop playback: in Chrome the playing story was back over the undone scene within 2.5 s. Cure: put the old list, title and current step back on ✕ and failure; keep them with the replacing step for Undo and Redo; stop playback on Undo.
- **Low, open:** Undo brings the scene but not the view: the person's camera is framed anew and the sequence zoom (51-79) is back to the whole chain (`_spec/session.md`: the view is not undone; a scene replaced may deserve the exception). A session whose file cannot be read still answers "Loaded s.molsx" over an empty scene (the Log says why; Undo works). Not checked: a real `playOnLoad` session, camera of a Redo by eye, whether master does the same.

## Third read: the story and the view go with their scene

Mended: story, camera, sequence zoom at Undo, Redo and a failed load; what plays stops (✕ this time by reading and the author's test alone). Open, worst first:

1. **High. A session that cannot be opened can take the loaded scene with it.** 1CBS loaded by address, then the server answers 404 for everything; a `.molsx` file of 1CRN is opened. It fails, and so does the scene's way back: "Not brought back: 1CBS (Download failed with status code 404)", an empty "Structure" left. With the server answering again, Undo and Redo still do not bring it back. An offline page that opens a session loses its work so. Cause: the old scene's files are let go with its cells, and the restore downloads them again (each Undo over a replaced scene does: `1cbs.cif` asked anew). Said honestly, but lost. Not checked: whether it was so before this change. Cure: hold the old scene's files until the new one is made (best, as long as the step is kept, inside the byte bound), and try failed cells again at the next restore.
2. **Medium. Kept stories are not in the byte bound.** `size` is cells × 90 bytes; the lists in `ofScene` and their pictures are not counted. 24 stories with a 2 MB picture each: 11 pictures stay (the limit of 10 and the one shown), 22 MB, no issue said; 40 steps of 1 MB each would be about 440 MB against `maxCheckpointBytes` of 200 MB (worked out, not run). They are freed: all but the last after a new step dropped Redo, all after 12 other steps.
3. **Medium. Undo waits for a step that is being read.** Next on a story whose file does not answer, then Undo: nothing in 2.5 s; it ran once the file came (`still` waits for `#showing`). Cure: abort that read instead of waiting for it.
4. **Low. A password in a cell's label is said.** A session whose cell is labelled `https://user:PASS@a.test/gone.cif?token=S3CRET` answers "Nothing in the session could be made: '"https://user:PASS@a.test/gone.cif?token…"'". Only where the file's own label is an address; addresses in `url` are cleaned, and the Log was clean. By reading, `notRestored` (`commands/checkpoint.ts`) gives `label` out unredacted too. Cure: `redactText` on the label in both.

Holds: a story edited (renamed, a step added, one removed), then replaced and undone, came back as edited, on both sides of Redo, and its steps can be shown; Undo while it plays took 15 ms, nothing came over it later (Chrome, 2.5 s); Undo while a load is read stops the load; `dropFrames` and `keep` are additions the classic viewer never calls, `setEntry`'s frame queue is otherwise the same, and the engine's snapshot tests pass, as does `replaced-view.test.ts`; `ViewModel.restore` is an addition, run by no code of Seq\* itself. Chrome: the camera and the sequence at 51-79 were back exactly, also after the window went to 900 × 700 and back.

Not checked: the classic viewer and mvs-stories run by hand, Seq\* alone in a browser, Undo during a camera's ease, the Retry button.

## Fourth read: a step holds its scene's files

1. **Medium, new. The same address read with two rights in one scene: Undo loses one.** A document read `https://a.test/x.cif` without cookies, the host then loaded the same address with `credentials: 'include'` beside it; scene cleared, Undo: "Not brought back: x.cif (…: a redirect is not followed)", at every Undo and Redo; the reason is untrue (no redirect; the net options differ). With `keep` taken away the same Undo brings both back. Cause: `KeptFiles` keys a file by its address, body and headers, so both cells get the first one's bytes, which the asset's own net options then refuse. Cure: the asset's id, or the read's credentials and redirect, in the key; and `bounded` not taking every error with "redirect" in it for a refused redirect.
2. **Medium, not new. The files go, the structures do not.** After 6 loads of 8 MB of text, each cleared, and 12 steps more (none of them in history), the files' own holders are freed, but 51 MB of buffers stay: a heap snapshot leads from `StructTargetReader`'s `#cache` (256 targets, bounded by count alone) to each structure and through it to the file's bytes. HEAD has the cache too. `maxCheckpointBytes` counts none of it. Cure: drop the targets of a structure once no cell and no step has it.
3. **Low. Two files told apart by their query alone have one name.** `…/get?id=1cbs` and `…/get?id=1crn`: steps, failures and Log all say "get", with no detail to open, and "Read again: get" names two files once. Cure: a count ("get (2)") and, on the row, the parameters that `KeyName` does not match.

**Rights.** Undo and Redo widen nothing: each kept file is judged again as its cell's reader, before its bytes are given, and a replaced scene got its own bytes back (cookies' answer to the host's cell, the other to the document's). What does share is older: a document beside a scene that holds the address was given the cookies' answer at once ("1CBS" twice, though its own request without cookies got 1CRN). `_spec/security.md` says so ("served with the net options it was first read with") and HEAD has the rule; with `credentials: 'include'` it lets a stranger's document show what only the host could read. Worth a decision.

**Holds.** Files out of history are freed (each holder, by weak references); one file in four scenes is read once and counted once enough for a bound of 1.5 files; a scene bigger than the bound comes back after a failed open, and "Read again: 1cbs.cif" was said when, and only when, the server was asked; a server that never answers is ended by Cancel ("(stopped)") and the next Undo brings the scene. A bound smaller than the tree alone turns Undo off, as said. An MVSX archive past the bound cannot be read again: "an arcp: archive the plugin did not open" is true but no help to a person. For the classic viewer `AssetManager` adds `keep` and `openRequests`, which it does not call; what changes there is the words (a task names the file, not its address) and that inflated bytes go with their last holder.

Not checked: memory after dispose (the test itself still held the plugin); the classic viewer run; Chrome; an address in a Copy beyond a search of the viewer (it copies a node's number and the camera, no address found).

## Last read: rights, memory, names

- **Mended.** Two rights at one address, both orders, beside and replaced: each reader has its own answer, at Undo and Redo too; the same by an MVSX that names the address, a map, a picture in the text and a session. A stranger's document that names an entry of the host's opened archive (`arcp://<its hash>/in.cif`) still gets it, as `_spec/security.md` says. Memory: six cleared loads of 8 MB leave 1 MB of buffers once 12 steps have passed (42 MB while in history), 1 MB and no plugin after dispose; no structure stays.
- **Low to medium, open: `locationName` shows secrets under names it does not know.** `/get?code=S3CRETS3CRET` is named whole; so are `otp`, `pin`, `pw`, `ticket`, `cred`, `hmac`, `bearer`, `invite`, `access`, `share`, `nonce`, and any value of up to 20 plain characters. Before, the query was never said. Cure: the other way round, a list of names that say a file (`id`, `file`, `name`, `entry`, `pdb`, …) and values of up to about 12.
- **Read once?** Yes for a document with two downloads of a file, a story of two steps, two copies by hand. **No for a map by `data.load-url`** (person or host, format given or not): two whole downloads, `data.load-volume` one. Not the new rule: with the partition taken off it is the same. The read ahead has no size bound and the volume command's has (`boundedUrlCell`), and the bound is part of the byte cache's key (`urlCacheKey`), so the second does not find the first.
- Not run again: an MVSX past the bound. Not done: the names above and the map's second download stand in the way.
