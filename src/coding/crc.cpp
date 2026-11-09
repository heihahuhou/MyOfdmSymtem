// phy/coding/crc.cpp
#include "phy/coding/crc.h"

#include <stdexcept>

namespace phy::coding {

int crc_length(CrcType t) {
  switch (t) {
    case CrcType::CRC24A:
    case CrcType::CRC24B:
    case CrcType::CRC24C: return 24;
    case CrcType::CRC16: return 16;
    case CrcType::CRC11: return 11;
    case CrcType::CRC6: return 6;
    case CrcType::CRC8: return 8;
  }
  return 0;
}

std::uint32_t crc_generator(CrcType t) {
  switch (t) {
    case CrcType::CRC24A: return 0x864CFBu;
    case CrcType::CRC24B: return 0x800063u;
    // 38.212 5.1: g = D^24+D^23+D^21+D^20+D^17+D^15+D^13+D^12+D^8+D^4+D^2+D+1
    // (verified against the polynomial table in the 5G Toolbox nrCRCEncode.m)
    case CrcType::CRC24C: return 0xB2B117u;
    case CrcType::CRC16: return 0x1021u;
    case CrcType::CRC11: return 0x621u;
    case CrcType::CRC6: return 0x21u;
    case CrcType::CRC8: return 0x9Bu;
  }
  return 0;
}

std::uint32_t crc_compute(const std::uint8_t* bits, std::size_t nbits, CrcType t) {
  const int L = crc_length(t);
  if (L <= 0 || L > 24) throw std::runtime_error("crc_compute: invalid CrcType");
  const std::uint32_t poly_full = (1u << L) | crc_generator(t);  // degree-L polynomial as L+1 bits
  const std::uint32_t top = 1u << (L - 1);
  const std::uint32_t mask = (1u << L) - 1u;

  std::uint32_t crc = 0;
  for (std::size_t i = 0; i < nbits; ++i) {
    crc ^= (static_cast<std::uint32_t>(bits[i] & 1u)) << (L - 1);
    if (crc & top)
      crc = ((crc << 1) ^ poly_full) & mask;
    else
      crc = (crc << 1) & mask;
  }
  return crc;
}

void crc_append(bvec& data, CrcType t) {
  const int L = crc_length(t);
  const std::uint32_t crc = crc_compute(data.data(), data.size(), t);
  for (int j = 0; j < L; ++j) data.push_back(static_cast<std::uint8_t>((crc >> (L - 1 - j)) & 1u));
}

bool crc_check(const bvec& data, CrcType t) {
  const int L = crc_length(t);
  if (static_cast<int>(data.size()) < L) return false;
  const std::uint32_t crc = crc_compute(data.data(), data.size() - static_cast<std::size_t>(L), t);
  std::uint32_t expected = 0;
  for (int j = 0; j < L; ++j)
    expected |= static_cast<std::uint32_t>(data[data.size() - static_cast<std::size_t>(L) + static_cast<std::size_t>(j)] & 1u)
                << (L - 1 - j);
  return crc == expected;
}

}  // namespace phy::coding
