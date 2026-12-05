// Writes ADV v2 test files with the reference ADVCore library (one file per image layout).
#include "src/src/stdafx.h"
#include "src/src/adv_lib.h"
#include <cstdio>
#include <cstring>
#include <vector>
#include <string>
static unsigned short pix(int x, int y, int k, int maxv) {
    return (unsigned short)((100 + ((x / 8 + y / 8) % 2) * 50 + (x == y ? 120 : 0) + (x % 5 == 0 ? 3 : 0) + k * 7 + (x > 50 && y > 30 ? (x * 3 + y) % 40 : 0)) % (maxv + 1));
}
int main(int argc, char** argv) {
    const int W = 64, H = 48, N = 5;
    struct L { int id; const char* type; const char* comp; int bpp; int data; };
    L ls[] = {{1, "FULL-IMAGE-RAW", "UNCOMPRESSED", 16, 16}, {2, "FULL-IMAGE-RAW", "LAGARITH16", 16, 16},
              {3, "FULL-IMAGE-RAW", "QUICKLZ", 16, 16}, {5, "FULL-IMAGE-RAW", "UNCOMPRESSED", 8, 8},
              {6, "FULL-IMAGE-RAW", "QUICKLZ", 8, 8}, {7, "FULL-IMAGE-RAW", "LAGARITH16", 8, 8},
              {8, "12BIT-IMAGE-PACKED", "UNCOMPRESSED", 12, 12}, {9, "12BIT-IMAGE-PACKED", "LAGARITH16", 12, 12},
              {10, "12BIT-IMAGE-PACKED", "QUICKLZ", 12, 12}};
    for (auto& l : ls) {
        char fn[256]; snprintf(fn, sizeof fn, "%s/layout%d.adv", argv[1], l.id);
        AdvVer2_NewFile(fn, true);
        AdvVer2_DefineExternalClockForMainStream(10000000, 1);
        AdvVer2_DefineExternalClockForCalibrationStream(10000000, 1);
        AdvVer2_DefineImageSection(W, H, l.data);
        AdvVer2_DefineImageLayout(l.id, l.type, l.comp, l.bpp);
        AdvVer2_AddOrUpdateImageSectionTag("IMAGE-BYTE-ORDER", "LITTLE-ENDIAN");
        AdvVer2_DefineStatusSection(1000000);
        unsigned int tSys, tGain, tSat, tErr;
        AdvVer2_DefineStatusSectionTag("SystemTime", 3, &tSys);
        AdvVer2_DefineStatusSectionTag("Gain", 4, &tGain);
        AdvVer2_DefineStatusSectionTag("TrackedSatellites", 0, &tSat);
        AdvVer2_DefineStatusSectionTag("Error", 5, &tErr);
        AdvVer2_AddFileTag("RECORDER-SOFTWARE", "mkadv test");
        AdvVer2_AddFileTag("OBSERVER", "Test");
        int maxv = (1 << l.data) - 1;
        std::vector<unsigned short> p(W * H);
        std::vector<unsigned char> b(W * H);
        for (int k = 0; k < N; k++) {
            long long start = 388281600LL * 1000000000LL + 123456789LL + k * 40000000LL; // 2022-04-21 + ...
            long long t0 = 1000000LL + k * 400000LL;
            AdvVer2_BeginFrameWithTicks(0, t0, t0 + 400000LL, t0 - 1000000LL, start, 40000000u);
            for (int y = 0; y < H; y++) for (int x = 0; x < W; x++) { p[y * W + x] = pix(x, y, k, maxv); b[y * W + x] = (unsigned char)p[y * W + x]; }
            AdvVer2_FrameAddStatusTag64(tSys, start + 5000000LL);
            AdvVer2_FrameAddStatusTagReal(tGain, 2.5f + k);
            AdvVer2_FrameAddStatusTagUInt8(tSat, (unsigned char)(7 + k));
            if (k == 2) AdvVer2_FrameAddStatusTagUTF8String(tErr, "test error");
            if (l.bpp == 8) AdvVer2_FrameAddImageBytes(l.id, b.data(), 8);
            else AdvVer2_FrameAddImage(l.id, p.data(), 16);   // 16-bit pixels; the library packs 12-bit layouts itself
            AdvVer2_EndFrame();
        }
        AdvVer2_EndFile();
        printf("%s\n", fn);
    }
    return 0;
}
