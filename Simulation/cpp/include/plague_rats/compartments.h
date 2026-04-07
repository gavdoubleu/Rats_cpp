#pragma once

namespace plague_rats {

// ── Erlang chain depths (edit here; rebuild to change) ───────────────────────
constexpr int N_JUV  = 1;   // juvenile rat sub-stages
constexpr int N_LARV = 1;   // flea larval sub-stages

// ── Total compartments per node ──────────────────────────────────────────────
// Layout: RS RI RR | hSS hES hIS | hSI hEI hII | hSR hER hIR | FS FE FI
//       | J[0..N_JUV-1] | hSJ hEJ hIJ | L[0..N_LARV-1]
constexpr int N_COMPS = 15 + N_JUV + 3 + N_LARV;  // 20 for (1,1)

// ── Fixed compartment indices ─────────────────────────────────────────────────
constexpr int RS  = 0;
constexpr int RI  = 1;
constexpr int RR  = 2;

constexpr int hSS = 3;
constexpr int hES = 4;
constexpr int hIS = 5;

constexpr int hSI = 6;
constexpr int hEI = 7;
constexpr int hII = 8;

constexpr int hSR = 9;
constexpr int hER = 10;
constexpr int hIR = 11;

constexpr int FS  = 12;
constexpr int FE  = 13;
constexpr int FI  = 14;

// ── Dynamic block base indices ────────────────────────────────────────────────
constexpr int J_STAGE_0 = 15;                       // J[i] = J_STAGE_0 + i
constexpr int hSJ = J_STAGE_0 + N_JUV;             // 16
constexpr int hEJ = J_STAGE_0 + N_JUV + 1;         // 17
constexpr int hIJ = J_STAGE_0 + N_JUV + 2;         // 18
constexpr int L_STAGE_0 = J_STAGE_0 + N_JUV + 3;  // L[i] = L_STAGE_0 + i  (19)

}  // namespace plague_rats
