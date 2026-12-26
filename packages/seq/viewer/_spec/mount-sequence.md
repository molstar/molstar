# One call: `mountSequence`

`@molstar/seq-viewer/mount-sequence`: a sequence in an element, for a page that wants no viewer of its own to compose.

- **`mountSequence(element | id, what): { ready, update, dispose }`**. `what`: letters (spaces and line ends are none),
  or a SeqViewSpec. `ready` and `update` are values `{ ok, issues }`, never rejections; of two updates the last is shown
  and the one before says `seq.mount.overtaken`. `dispose` leaves the element as it was; twice is once.
- **A wrong call throws before anything is made**. A text with a digit is refused, naming both ways (an entry's sequence
  is its structure's; one's own is its letters): `'1cbs'` is what is guessed first, and no sequence has a digit.
  `sequence-call.ts` imports nothing, so who loads the viewer late still refuses at the call.
- **`ok` is "all of it is shown"**: the spec's own check (`checkSeqSpec`) is run, since what a version does not read is
  left out of a picture without a word; any issue above `info` is not ok, and a spec with no section shown is `empty`.
- **One an element**, a sequence or a `mount`'s scene, whichever came first (`holderOf`, `takeElement`): one mark for
  both, on the element, since a page may have more than one of `molstar`'s files.
- **An update to a spec with nothing to show empties the picture** (a new viewer in its place), as if mounted first: the
  viewer keeps the old one's letters and legend.
- **Letters are wrapped text with a ruler**, groups of ten. Their alphabet is read from them: only A, C, G, T (N) are
  DNA, only A, C, G, U (N) RNA, the rest protein. A peptide of only those letters needs a spec.
- `@molstar/struct-viewer/mount-sequence` is the fuller one: a structure view too.
