# ADV reference files

`layout{1,2,3,5,6,7,8,9,10}.adv` were written by the reference library ADVCore
(https://github.com/AstroDigitalVideo/ADVCore, revision bbcda85214540c2e8996b7715887c358f68141cd, MPL-2.0) with
`mkadv.cpp` (this folder), one file per image layout: 64 × 48 pixels, 5 frames, pixel value
`(100 + ((x ÷ 8 + y ÷ 8) % 2)·50 + (x == y ? 120 : 0) + (x % 5 == 0 ? 3 : 0) + 7k + (x > 50 && y > 30 ? (3x + y) % 40 : 0)) % 2^bpp`
(0-based x, y, frame k), UTC start 388281600.123456789 s after 2010-01-01 + 40 ms·k, exposure 40 ms, status entries
SystemTime (start + 5 ms), Gain (2.5 + k), TrackedSatellites (7 + k) and Error ("test error", frame 3 only).

Build (Linux, g++): `g++ -O1 -w -std=c++11 -I ADVCore/src -o mkadv mkadv.cpp ADVCore/src/*.cpp ADVCore/src/quicklz.c`
excluding `dllmain.cpp`, `AdvLib.Core.cpp` and `stdafx.cpp`; then `./mkadv <outdir>`. `mkadv.cpp` includes the headers as
`src/src/…` (path of a clone named `src`).
