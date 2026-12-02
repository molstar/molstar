## Fixes: volume streaming between states, the Log from an error

- Volume streaming: a state that streams other maps than the one before (an MVS state with
  `molstar_volume_streaming`, then another that streams an EM map) recreates the streaming behavior instead of failing
  with "Cannot destructure property 'emDefaultContourLevel'" (#2023)
