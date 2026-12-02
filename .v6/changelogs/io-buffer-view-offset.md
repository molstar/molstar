## Fixes: binary readers over a view

- `SimpleBuffer.fromUint8Array` and `FileHandle.fromBuffer` read a `Uint8Array` that starts inside its buffer (a file
  held in a zip archive, a `subarray`) at its own offsets: they read from the start of the whole `ArrayBuffer`, so a
  CCP4 map held in a session failed with 'missing "MAP " string'
