// phy/nr/pdcch.h
// NR PDCCH / DCI processing.
//   * TS 38.212 7.3.2/7.3.3/7.3.4: CRC24C with RNTI masking, Polar, rate matching.
//   * TS 38.211 7.3.2.3: PDCCH scrambling (c_init = n_RNTI*2^16 + n_ID).
#pragma once

#include <cstdint>
#include <vector>

#include "phy/common/types.h"

namespace phy::nr {

// Encode a DCI message: dciBits (12..140) -> rate-matched codeword of length E.
// The CRC24C is computed over a 24-ones prefix + the DCI bits (the 5G Toolbox
// construction) and then XOR-masked with the RNTI.
void dci_encode(const std::uint8_t* dci, int Kin, int rnti, int E, bvec& out);

// Decode E LLRs with the given RNTI. Returns true and fills `dci` if the masked CRC24C
// checks out (Kin = E-derived length must be provided by the caller).
bool dci_decode(const float* llr, int E, int rnti, int Kin, bvec& dci);

// PDCCH scrambling over the coded bits (in place), TS 38.211 7.3.2.3.
void pdcch_scramble(bvec& bits, int nid, int nrnti);
// Descrambling of coded-bit LLRs (sign flip).
void pdcch_descramble_llr(fvec& llr, int nid, int nrnti);

// Masked CRC24C helper (exposed for tests): the 24-bit CRC of a 24-ones prefix + `dci`,
// XOR-ed with the low 16 bits of `rnti`.
std::uint32_t dci_crc(const std::uint8_t* dci, int Kin, int rnti);

}  // namespace phy::nr
