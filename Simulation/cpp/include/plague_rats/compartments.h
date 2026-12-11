#pragma once

namespace plague_rats {

// ── Erlang chain depths (edit here; rebuild to change) ───────────────────────
constexpr int N_JUV  = 4;   // juvenile rat sub-stages
constexpr int N_LARV = 4;   // flea larval sub-stages

// ── Total compartments per node ──────────────────────────────────────────────
// Layout: RS RI RR | HSS HES HIS | HSI HEI HII | HSR HER HIR | FS FE FI
//       | J[0..N_JUV-1] | L[0..N_LARV-1]
// Juveniles carry no fleas, so there are no juvenile flea-burden compartments.
constexpr int N_COMPS = 15 + N_JUV + N_LARV;  // 23 for (4,4)

// ── Fixed compartment indices ─────────────────────────────────────────────────
constexpr int RS  = 0;
constexpr int RI  = 1;
constexpr int RR  = 2;

constexpr int HSS = 3;
constexpr int HES = 4;
constexpr int HIS = 5;

constexpr int HSI = 6;
constexpr int HEI = 7;
constexpr int HII = 8;

constexpr int HSR = 9;
constexpr int HER = 10;
constexpr int HIR = 11;

constexpr int FS  = 12;
constexpr int FE  = 13;
constexpr int FI  = 14;

constexpr int N_FLEA_STATES = 3;  // S, E, I

// ── Dynamic block base indices ────────────────────────────────────────────────
constexpr int J_STAGE_0 = 15;                  // J[i] = J_STAGE_0 + i
constexpr int L_STAGE_0 = J_STAGE_0 + N_JUV;  // L[i] = L_STAGE_0 + i  (19)

}  // namespace plague_rats
