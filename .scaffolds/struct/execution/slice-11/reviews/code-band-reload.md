# The band's room and Reload: the code read and run

Read: `reload.ts`, `compose.ts`, `page-reload.ts`, `load-module.ts`, `session/io.ts`, `sequence-band.ts`, `bands.ts`, the
plugin's `features/sequence`. Run: the app built for production in a scratch folder (the code of 18:30), in Chrome, a
lazy panel's chunk answered 404 and its Reload pressed; the canvas's box and buffer read at every frame.

## Findings

1. **High: a scene kept but not reloaded comes back later, in place of what was asked for.** `keep` writes the storage
   before it is known whether the person is asked. Seen: a scene with a file of the disk; Reload; asked; no answer. Later
   the tab opened `?structure-url=…1tup`: 1CBS of the old scene came, 1TUP did not, with "1 part could not be made". The
   same for a plain F5 hours later. Also a write that fails (too large) leaves the text of an earlier one (seen). Cure:
   take the old one out first; write only where the page reloads next (at once, or on the answer's Reload), and keep the
   page's address with it: another address drops it.
2. **High: a scene from a private host is lost without being asked about.** Loaded by the person from
   `https://localhost:9443` and `https://192.168.1.5` (allowed: theirs), Reload went at once, and the app came up empty:
   the kept scene is opened as a stranger's file, whose reads there are refused. Cure: the kept text is the page's own,
   so its reads are judged as those that made it; or `keep` counts such addresses as missing, and asks.
3. **Medium: a kept scene is gone if it does not open the first time.** It is taken out before it is opened. With the
   data's host down for that one start, two structures came to nothing, and a reload with the host up again was empty.
   Reload is pressed when a network is in doubt (`perhaps`). Cure: remove it once it has opened, or offer Retry.
4. **Medium: the canvas moves twice where the band is not 98 px high.** The room is `heightPx` until the band has drawn,
   then its content's height, after the first picture. AlphaFold's P04637: 98, then 134 px, 270 ms later (phone: 180 ms);
   1BNA's file: 98, then 114. 1CBS, 1TUP, 2OCJ, 21NR, 1GRM and 7QPD: once. Cure: the room from the tracks the structure
   will have (their number is known as it is built), or no picture's frame before the band's height is told.
5. **Low: an access key is in `sessionStorage`** (`?token=…` of a file's address; its warning is left out on purpose).
   For a reload it is short, and the page's address often has it too; with finding 1 it stays as long as the tab, and a
   duplicated tab takes a copy. Finding 1's cure is enough. A password in an address is refused at the load.

## Checked and right

- **Comes back**: a structure from the address, a map from an address; a second reload starts as the address says.
- **Asked first**: a file of the disk, a load in progress (after 5 s; the button is busy meanwhile), a full storage.
  Storage that the browser refuses: by reading, and by the test there is. A failed load only: reloads at once.
- **Embedded**: neither offers nor takes a kept scene (by reading).
- **The canvas** moves once for a protein, a second protein (not at all), two loads at once and a protein after a ligand,
  and before "Loaded"; not at all for a ligand, a map or a coarse model; at 390 px the same for one
  load. The band's code 3 s late
  moves nothing. The buffer follows the box one to four frames later; whether a frame is seen stretched was not looked at.
- Not looked at: whether the camera and the selection come back; Safari and Firefox.

## Second read: the mended code, built at 19:31

- **1 to 5 are mended** (run): asked and not answered leaves nothing, and 1TUP's address opens 1TUP; the answer's Reload brings back what has an address. The private network's part is asked about by the file's name only, no host nor path. A host that was down: Retry, and a plain reload, bring it all. P04637 and 1BNA move the canvas once, the phone too.
- **Low, new: a record that is not used is lost without a word.** The clock an hour back, 61 s between leaving and starting (a slow network after a deploy), or a session of another version: an empty app, nothing on the status line (the last one only in the Log). Cure: ask the navigation's type (`reload`) in place of the clock, and say it on the line when a record of this address did not open.
- **Right**: a hash stays; another order of the query is another address, dropped (by reading); a duplicated tab opens the same scene at the same address, and only while the record waits for its Retry; another scene loaded takes Retry and the record away; an ordinary file's save says nothing more, a private host's names the file. The record has the page's own address, a password in it too, until the scene opens.
