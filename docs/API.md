# PHYSim API 参考

本文列出当前源码中**实际存在**的公开接口（截至 v1.1.0 / M0–M9 + MIMO/CSI 升级）。所有接口位于 `include/phy/` 下，按命名空间分模块；以下签名摘自头文件，未列出的辅助函数、表数据请直接查阅对应头文件。

公共类型定义于 `phy/common/types.h`：

```cpp
namespace phy {
using cf = std::complex<float>;    using cd = std::complex<double>;
using cvec = std::vector<cf>;      using dvec = std::vector<cd>;
using fvec = std::vector<float>;   using bvec = std::vector<std::uint8_t>;
}
```

---

## 1. `phy::common` / `phy::dsp` / `phy::ch`（基础设施）

```cpp
// phy/common/json.h
namespace phy::json {
class Value {
 public:
  enum class Type { Null, Bool, Number, String, Array, Object };
  static Value make_object(), make_array(), make_number(double), make_string(std::string), make_bool(bool);
  static Value parse(const std::string& text);
  double as_double(double def) const;  int as_int(int def) const;
  bool as_bool(bool def) const;        std::string as_string(const std::string& def) const;
  bool has(const std::string& key) const;
  const Value& operator[](const std::string& key) const;  const Value& at(std::size_t i) const;
  void set(const std::string& key, Value v);  void push(Value v);
  std::string dump(int indent = 2) const;
};
bool load_file(const std::string& path, Value& out, std::string& err);
bool save_file(const std::string& path, const Value& v, int indent = 2);
}

// phy/common/mathx.h
namespace phy::math {
inline float db2lin(float db), lin2db(float x);
inline bool is_pow2(std::size_t n);
inline std::size_t next_pow2(std::size_t n), log2_ceil(std::size_t n);
inline double qfunc(double x), qam_ber_awgn_theory(int bits_per_sym, double esn0_db), bessel_i0(double x);
}

// phy/common/random.h
namespace phy::rnd {
class Rng {
 public:
  explicit Rng(std::uint64_t seed = 0x5EED5EEDULL);
  void seed(std::uint64_t s);
  float uniform();  float gauss();  cf cgauss();
  void random_bits(bvec& out, std::size_t n);
};
}

// phy/dsp/fft.h
namespace phy::dsp {
class Fft {
 public:
  explicit Fft(std::size_t n);
  std::size_t size() const;  bool is_radix2() const;
  void forward(cf* x) const; void inverse(cf* x) const;
  void forward(cvec& x) const; void inverse(cvec& x) const;
};
inline int fftshift_index(int k, int n);
}

// phy/channel/awgn.h, phy/channel/delay_line.h
namespace phy::ch {
inline void add_awgn(cvec& x, float noise_var, rnd::Rng& rng);
inline float noise_var_from_snr_db(float snr_db);
inline float time_noise_from_re_noise(float re_noise_var, int n_fft);
struct DelayLineProfile { std::string name; double doppler_hz; std::vector<double> delays_ns, powers_db; };
DelayLineProfile profile_awgn(double doppler_hz = 5.0), profile_epa(double), profile_eva(double),
                  profile_etu(double), profile_tdl_a(double delay_spread_ns, double doppler_hz);
DelayLineProfile profile_from_name(const std::string& name, double doppler_hz, double delay_spread_ns);
class DelayLineChannel {
 public:
  DelayLineChannel(const DelayLineProfile& profile, double sample_rate, rnd::Rng& rng);
  std::size_t num_taps() const;
  void process(const cf* x, std::size_t n, cf* out);  void process(cvec& x);
};
}
```

---

## 2. `phy::nr`（NR，TS 38.211/38.212）

### 2.1 `modulation.h` — 调制与 LLR

```cpp
enum class Qam { kQPSK = 2, kQAM16 = 4, kQAM64 = 6, kQAM256 = 8 };
enum class BitOrder { kBlockI = 0, kInterleaved = 1 };
inline int qam_bits(Qam q);  inline int qam_order(Qam q);
Qam qam_from_string(const std::string& s);  const char* qam_to_string(Qam q);
float qam_norm(Qam q);
void qam_modulate(const bvec& bits, std::size_t n_sym, Qam q, cf* out, BitOrder order = BitOrder::kInterleaved);
void qam_llr(const cf* in, std::size_t n_sym, Qam q, float noise_var, float* llr,
             BitOrder order = BitOrder::kInterleaved);
inline std::uint8_t llr_hard(float l);
```

### 2.2 `ofdm.h` — CP-OFDM 波形

```cpp
struct Numerology { int mu = 0; float scs_khz() const; double symbol_us() const;
                    int slot_symbols() const; static Numerology from_scs_khz(int scs_khz); };
int cp_samples(int n_fft, int mu, int l);
struct OfdmParams { int n_fft, mu, n_rb, n_sym; bool extended_cp;
                    float scs_khz() const; double sample_rate_hz() const;
                    int occupied_sc() const; int fft_offset() const;
                    int cp_len(int l) const; int slot_samples() const; };
struct OfdmGrid { int n_sym, n_sc; cvec data; void resize(int sym, int sc);
                  cf& at(int l, int k); const cf& at(int l, int k) const; };
void ofdm_modulate(const OfdmParams& p, const OfdmGrid& grid, cvec& time_out);
void ofdm_demodulate(const OfdmParams& p, const cvec& time_in, OfdmGrid& grid_out);
```

### 2.3 `sequence.h` / `dmrs.h` — Gold/ZC 序列与 DM-RS

```cpp
class GoldSequence {
 public:
  explicit GoldSequence(std::uint32_t c_init);
  void reset(std::uint32_t c_init);  std::uint8_t next();
  void generate(std::uint8_t* out, std::size_t n);  void advance(std::size_t n);
};
void nr_scramble(bvec& bits, std::uint32_t c_init);
inline std::uint32_t c_init_rnti(std::uint32_t n_rnti, std::uint32_t q, std::uint32_t n_id);
void zc_sequence(int n_zc, int u, int cv, cvec& out);

struct DmrsConfig { int n_id, n_scid, l0; };
void pdsch_dmrs_type1(const DmrsConfig& cfg, int slot, int n_sc, cvec& pilots_even);
```

### 2.4 `ssb.h` / `pbch.h` — SSB 与 PBCH

```cpp
void pss_sequence(int ncellid, std::vector<std::int8_t>& out);
void sss_sequence(int ncellid, std::vector<std::int8_t>& out);
void ssb_place_pss_sss(int ncellid, OfdmGrid& grid, int pss_sym, int sc_offset);
struct CellIdResult { int ncellid, nid1, nid2; float pss_metric, sss_metric; };
CellIdResult ssb_detect_cell_id(const cvec& pss_rx, const cvec& sss_rx);
void pbch_re_indices(int ncellid, std::vector<int>& data_idx, std::vector<int>& dmrs_idx);
void ssb_build(int ncellid, int ibar_ssb, const cvec& pbch_sym, const cvec& dmrs_sym, OfdmGrid& grid);

void pbch_prbs(int ncellid, int v, int n, bvec& out);
void pbch_dmrs(int ncellid, int ibar_ssb, cvec& out);
void bch_build_payload(const std::uint8_t* mib24, int sfn, int hrf, int Lssb, int idx_offset,
                       int ncellid, bvec& a32);
void bch_encode(const std::uint8_t* mib24, int sfn, int hrf, int Lssb, int idx_offset,
                int ncellid, bvec& coded864);
void pbch_scramble(bvec& bits864, int ncellid, int v);
void pbch_descramble_llr(fvec& llr, int ncellid, int v);
bool bch_decode(const float* llr864, int Lssb, int ncellid, bvec& aBar32, bvec& mib24);
```

### 2.5 `pdcch.h` — PDCCH / DCI

```cpp
void dci_encode(const std::uint8_t* dci, int Kin, int rnti, int E, bvec& out);
bool dci_decode(const float* llr, int E, int rnti, int Kin, bvec& dci);
void pdcch_scramble(bvec& bits, int nid, int nrnti);
void pdcch_descramble_llr(fvec& llr, int nid, int nrnti);
std::uint32_t dci_crc(const std::uint8_t* dci, int Kin, int rnti);
void pdcch_re_indices(int n_rb, int duration, int al, int cce_start, std::vector<int>& data_idx,
                      std::vector<int>& dmrs_idx, bool interleaved = false, int L = 6, int R = 2,
                      int n_shift = 0);
void pdcch_dmrs(int n_id, int al, cvec& out, int n_rb, int n_sf = 0, int l0 = 0);
void pdcch_dmrs_symbol(int n_id, int l, int n_sf, cvec& out);
```

### 2.6 `prach.h` — 随机接入

```cpp
enum class PrachRestrictedSet { kUnrestricted = 0, kTypeA = 1, kTypeB = 2 };
struct PrachFormatInfo { std::string name; int L_ra, n_cs, n_shifts; PrachRestrictedSet restricted; };
PrachFormatInfo prach_format(const std::string& name, PrachRestrictedSet restricted = PrachRestrictedSet::kUnrestricted);
std::vector<int> prach_cyclic_shifts(const PrachFormatInfo& f, int u);
void prach_preamble(const PrachFormatInfo& f, int u, int cv_idx, cvec& out);
struct PrachDetectResult { bool detected; int cv_idx, ta_samples; float peak, noise; };
PrachDetectResult prach_detect(const PrachFormatInfo& f, int u, const cvec& rx_freq, int max_ta);
```

### 2.7 `uci.h` — UCI 与 PUCCH format 0/1/2/3/4

```cpp
void triangular_perm(int E, std::vector<int>& perm);
void uci_encode(const std::uint8_t* uci, int A, int Euci, bvec& out);
bool uci_decode(const float* llr, int Euci, int A, bvec& uci);
void pucch2_scramble(bvec& bits, int nid, int rnti);  void pucch2_descramble_llr(fvec& llr, int nid, int rnti);
void pucch2_dmrs(int nid, int rnti, int n_rb, int n_sym, cvec& out);
void pucch_low_papr_base(int u, cvec& out);  void pucch_cyclic_shift(const cvec& base, int m, cvec& out);
void pucch0_sequence(const std::uint8_t* bits, int n_bits, int u, int m0, int n_sym, cvec& out);
void pucch1_sequence(const cvec& base, int m0, int m_cs, cf d, const std::vector<cf>& occ, cvec& out);
void pucch34_scramble(bvec& bits, int nid, int rnti);  void pucch34_descramble_llr(fvec& llr, int nid, int rnti);
void pucch4_occ(int sf, int occ_idx, std::vector<cf>& w);
void pucch3_sequence(const bvec& uciCW, int nid, int rnti, int m_rb, cvec& out);
void pucch4_sequence(const bvec& uciCW, int nid, int rnti, int sf, int occ_idx, cvec& out);
```

---

## 3. `phy::lte`（LTE，TS 36.211/36.212）

```cpp
// phy/lte/ofdm.h
struct LteOfdmParams { int n_rb, n_fft; bool extended_cp;
  int occupied_sc() const; int n_sym() const; int slot_symbols() const;
  double sample_rate_hz() const; double scs_khz() const; };
LteOfdmParams lte_ofdm_params(int n_rb, bool extended_cp);
int lte_cp_samples(const LteOfdmParams& p, int l);
std::vector<int> lte_cp_lengths(const LteOfdmParams& p);
struct LteGrid { int n_sym, n_sc; std::vector<cf> data; void resize(int ns, int nsc);
                 cf& at(int l, int k); const cf& at(int l, int k) const; };
void lte_ofdm_modulate(const LteOfdmParams& p, const LteGrid& grid, cvec& out);
void lte_ofdm_demodulate(const LteOfdmParams& p, const cvec& in, LteGrid& grid);

// phy/lte/ctrl.h —— DCI/PCFICH/BCH/PHICH/PDCCH REG 映射
void lte_dci_encode(const std::uint8_t* dci, int K, int rnti, int outlen, bvec& out);
bool lte_dci_decode(const float* llr, int outlen, int rnti, int K, bvec& dci);
void lte_pdcch_scramble(bvec& bits, int n_cell_id, int ns);
void lte_pdcch_descramble_llr(fvec& llr, int n_cell_id, int ns);
void lte_pcfich(int cfi, int n_cell_id, int ns, cvec& symbols);
const std::uint8_t* lte_pcfich_codeword(int cfi);
void lte_bch_encode(const std::uint8_t* mib24, int n_ports, bvec& out1920);
bool lte_bch_decode(const float* llr1920, int n_ports, bvec& mib24);
std::uint16_t lte_bch_crc_mask(int n_ports);
void lte_phich(int n_group, int n_seq, int hi, int n_cell_id, int ns, cvec& symbols);
void lte_pdcch_reg_indices(const LteOfdmParams& p, int n_cell_id, int n_pdcch_sym,
                           std::vector<std::vector<int>>& regs, std::vector<int>& pcfich_regs,
                           std::vector<int>& phich_regs, int cce_start, int al, std::vector<int>& re);
void lte_phich_reg_indices(const LteOfdmParams& p, int n_cell_id, int n_pdcch_sym,
                           const std::string& duration, int n_group, int m, std::vector<int>& re);
void lte_pbch_indices(int n_rb, int n_cell_id, bool extended_cp, std::vector<int>& re,
                      std::vector<int>& ks, std::vector<int>& ls);
void lte_pbch_scramble(bvec& bits, int n_cell_id);
void lte_pbch_descramble_llr(fvec& llr, int n_cell_id);

// phy/lte/pdsch.h
void lte_crs_port0(const LteOfdmParams& p, int n_cell_id, std::vector<int>& indices, cvec& symbols);
void lte_pdsch_re_indices(const LteOfdmParams& p, int n_cell_id, int n_pdcch_sym, std::vector<int>& idx);
void lte_pdsch_scramble(bvec& bits, int rnti, int q, int ns);
void lte_pdsch_descramble_llr(fvec& llr, int rnti, int q, int ns);

// phy/lte/prach.h
struct PrachFormatInfo { int format, n_zc, total_samples, tot_subframes; };
PrachFormatInfo lte_prach_format(int format);
void lte_prach_preamble(int n_zc, int u, int cv, cvec& out);
int lte_prach_physical_root(int logical_index);
int lte_prach_ncs(int zero_correlation_zone_config, int set_type);
struct PrachDetectResult { bool detected; int cv, ta_samples; float peak, noise; };
PrachDetectResult lte_prach_detect(int n_zc, int u, const cvec& rx_freq);

// phy/lte/pucch.h —— PUCCH format 1/1a/1b
struct Pucch1Info { int u; int n_cs[2][4]; int orth[2]; int scr_phase[2]; };
void lte_pucch1_resource_map(int n1_pucch, int& orth0, int& orth1, int& scr0, int& scr1);
void lte_pucch1(int n_cell_id, int n_subframe, int n1_pucch, const std::vector<int>& ack,
                cvec& symbols, Pucch1Info* info = nullptr);

// phy/lte/ul.h —— SC-FDMA / PUSCH DM-RS
int lte_scfdma_nfft(int n_rb);
struct LtePuschConfig { int n_cell_id, cyclic_shift, dyn_cyclic_shift, seq_group, n_tx_ants;
                        std::string hopping; };
void lte_ul_sequence(int m_sc, int u, int v, int n_cs, cvec& out, int* q_out = nullptr, int* nzc_out = nullptr);
struct PuschDmrsSlotInfo { int u, v, q, n_cs, n_zc; };
void lte_pusch_dmrs(const LtePuschConfig& cfg, int n_rb_alloc, int prb_start, cvec& symbols,
                    std::vector<PuschDmrsSlotInfo>& slot_info);
void lte_pusch_scramble(bvec& bits, int rnti, int q, int ns);
void lte_pusch_descramble_llr(fvec& llr, int rnti, int q, int ns);
void lte_scfdma_modulate(int n_rb_alloc, int prb_start, int n_rb_fft, bool extended_cp,
                         const std::vector<cf>& grid_symbols, int n_sym, cvec& out);
```

---

## 4. `phy::coding`（信道编码族）

```cpp
// phy/coding/crc.h
enum class CrcType { CRC24A, CRC24B, CRC24C, CRC16, CRC11, CRC6, CRC8 };
int crc_length(CrcType t);  std::uint32_t crc_generator(CrcType t);
std::uint32_t crc_compute(const std::uint8_t* bits, std::size_t nbits, CrcType t);
void crc_append(bvec& data, CrcType t);  bool crc_check(const bvec& data, CrcType t);

// phy/coding/ldpc.h
enum class LdpcBg { BG1 = 1, BG2 = 2 };
struct LdpcParams { int bgn, K_b, N_b, M_b, Zc, K, N; };
LdpcParams ldpc_params(int bgn, int K);  int ldpc_set_index(int Zc);
void ldpc_encode(const std::uint8_t* info, int K, int bgn, bvec& codeword);
void ldpc_decode(const float* llr_in, int K, int bgn, int max_iter, float alpha, fvec& llr_out);
void ldpc_decode_bits(const float* llr_in, int K, int bgn, int max_iter, float alpha, bvec& info_bits);
void ldpc_rate_match(const std::uint8_t* coded, int K, int F, int bgn, int E, int rv, int Qm, bvec& out);
void ldpc_rate_recover(const float* llr, int K, int F, int bgn, int E, int rv, int Qm, fvec& out);

// phy/coding/polar.h
struct PolarInfo { int K, E, N, n, nPC; bvec frozen; std::vector<int> qI, qPC; };
int polar_get_n(int K, int E, int nMax);  void polar_construct(int K, int E, int nMax, PolarInfo& info);
std::vector<int> polar_input_interleave(int K), polar_subblock_interleave(int N);
void polar_encode_mother(const std::uint8_t* msg, int K, int E, int nMax, bool iIL, bvec& coded);
void polar_rate_match(const bvec& coded, int K, int E, bvec& out);
void polar_encode(const std::uint8_t* msg, int K, int E, int nMax, bool iIL, bvec& out);
void polar_decode_sc(const float* llr_in, int K, int E, int nMax, bool iIL, bvec& out);
void polar_decode_scl(const float* llr_in, int K, int E, int nMax, bool iIL, int list_size,
                      bvec& out, std::vector<float>* pms = nullptr);

// phy/coding/turbo.h
void turbo_encode(const std::uint8_t* d, int K, bvec& out);
void turbo_decode(const float* llr_sys, const float* llr_p1, const float* llr_p2, int K,
                  int iterations, fvec& llr_out);
void turbo_decode_bits(const float* llr_sys, const float* llr_p1, const float* llr_p2, int K,
                       int iterations, bvec& out);

// phy/coding/conv.h
void conv_encode(const std::uint8_t* d, int K, bvec& out);
void conv_decode(const float* llr_in, int K, bvec& out);

// phy/coding/segment.h —— NR 码块分段
struct LdpcSegInfo { int B, bgn, C, K, Zc, Kb, Kd, L, F; };
LdpcSegInfo ldpc_segmentation_info(int B, int bgn);
void ldpc_segment(const std::uint8_t* tb, int B, int bgn, std::vector<bvec>& cbs);
void ldpc_desegment(const std::vector<bvec>& cbs, int B, int bgn, bvec& tb);

// phy/coding/lte_segment.h —— LTE 分段与速率匹配
struct LteSegInfo { int B, C, K_plus, K_minus, C_plus, C_minus, F; bool segmented; };
LteSegInfo lte_seg_info(int B);
void lte_segment(const bvec& blk, std::vector<std::vector<int8_t>>& blocks);
bool lte_desegment(const std::vector<std::vector<int8_t>>& blocks, bvec& blk);
void lte_rate_match_turbo(const std::vector<int8_t>& d3, int E, int rv, bvec& out);
void lte_rate_match_conv(const std::vector<int8_t>& d3, int E, bvec& out);
void lte_rate_recover_turbo(const float* llr, int E, int Kp, int rv, std::vector<float>& d3llr);
void lte_rate_recover_conv(const float* llr, int E, int Kp, std::vector<float>& d3llr);
```

---

## 5. `phy::est`（信道估计与均衡，`channel_estimation.h` 为 header-only）

```cpp
inline void ls_estimate(const cvec& rx_pilots, const cvec& tx_pilots, cvec& h_pilots);
inline void moving_average_frequency(const cvec& in, int window, cvec& out);
inline void interp_frequency_even(const cvec& h_even, cvec& h_all);
inline void equalize_mmse(const cvec& h, const cvec& rx, float noise_var,
                          cvec& out, fvec& eff_noise_var);
inline void equalize_zf(const cvec& h, const cvec& rx, cvec& out);
```

---

## 6. `phy::mimo`（M5：矩阵、码本、层映射、CSI/AMC、干扰）

```cpp
// phy/mimo/matrix.h
struct CMatrix { int rows, cols; std::vector<cf> data;
  CMatrix(int r, int c, cf fill = cf(0.f, 0.f));
  cf& at(int r, int c); const cf& at(int r, int c) const; bool empty() const; };
inline CMatrix identity(int n), multiply(const CMatrix& a, const CMatrix& b),
               conj_transpose(const CMatrix& a), scaled(const CMatrix& a, float s),
               add_scaled_identity(const CMatrix& a, float s);
inline cvec mat_vec(const CMatrix& a, const cvec& v);
inline float norm_fro_sq(const CMatrix& a);
inline bool inverse(const CMatrix& a, CMatrix& out);   // Gauss-Jordan 部分主元
inline cf determinant(const CMatrix& a);

// phy/mimo/codebook.h —— 38.214 Type I 单面板双极化（codebookMode 1）
enum class TypeIPanelLayout { kAuto, kFourByOne, kTwoByTwo };
struct TypeIPanelInfo { int n1, n2, o1, o2; };
struct TypeIIndices { int i1_1, i1_2, i1_3, i2; };
TypeIPanelInfo typei_panel_info(int n_tx, TypeIPanelLayout layout = TypeIPanelLayout::kAuto);
int typei_codebook_size(int n_tx, int layers, TypeIPanelLayout layout = TypeIPanelLayout::kAuto);
TypeIIndices typei_decode_pmi(int n_tx, int layers, int pmi, TypeIPanelLayout layout = TypeIPanelLayout::kAuto);
CMatrix typei_codebook_matrix(int n_tx, int layers, int pmi,
                              TypeIPanelLayout layout = TypeIPanelLayout::kAuto);
int dft_codebook_size(int n_tx, int layers);              // 保留的基线对照
std::vector<int> dft_codebook_columns(int n_tx, int layers, int pmi);
CMatrix dft_codebook_matrix(int n_tx, int layers, int pmi);
inline int codebook_size(int n_tx, int layers);           // 默认 Type I
inline CMatrix codebook_matrix(int n_tx, int layers, int pmi);

// phy/mimo/dmrs_est.h —— 多端口 DM-RS 非理想信道估计
struct MultiPortDmrsConfig { int n_tx, n_id, n_scid, l0; };
std::vector<cvec> pdsch_dmrs_multi_port(const MultiPortDmrsConfig& cfg, int slot, int n_sc);
std::vector<cvec> observe_dmrs(const std::vector<CMatrix>& Hk, const std::vector<cvec>& refs,
                               int n_rx, float tx_gain, float noise_var, rnd::Rng& rng);
std::vector<CMatrix> estimate_channel_from_dmrs(const std::vector<cvec>& rx_pilots,
                                                const std::vector<cvec>& refs, int n_rx,
                                                float tx_gain, int n_sc, int n_fft);
float dmrs_estimation_mse(const std::vector<CMatrix>& estimated,
                          const std::vector<CMatrix>& true_h, float tx_gain);

// phy/mimo/layer_mapping.h
void precode_symbol(const cvec& layers, const CMatrix& W, cvec& ports);
cvec precode_symbol(const cvec& layers, const CMatrix& W);

// phy/mimo/csi.h
struct CsiReport { int ri, pmi, cqi; float capacity_bps_hz, sinr_db; CMatrix W; };
CsiReport select_csi(const CMatrix& H, int max_layers, float noise_var, int n_tx);
CMatrix effective_channel(const CMatrix& H, const CMatrix& W);

// phy/mimo/amc.h
struct Mcs { int cqi; nr::Qam qam; double code_rate; };
inline double spectral_efficiency(const Mcs& m);
Mcs mcs_from_cqi(int cqi);
int cqi_from_sinr_db(float sinr_db), cqi_from_spectral_efficiency(double se);
Mcs mcs_from_sinr_db(float sinr_db);

// phy/mimo/interference.h
void add_mimo_interference(std::vector<cvec>& rx_ports, float signal_power,
                           float sir_db, rnd::Rng& rng);
```

---

## 7. `phy::sim`（链路级仿真与报告导出）

公共配置 `phy/sim/common_config.h`：

```cpp
struct LinkConfig {
  std::string name;  nr::OfdmParams ofdm;  nr::Qam qam;  nr::BitOrder bit_order;
  float snr_start_db, snr_stop_db, snr_step_db;
  double target_errors;  std::uint64_t max_bits;  int min_slots;
  std::uint64_t seed;  std::uint32_t rnti;  int n_threads;
};
```

报告类型 `phy/sim/report.h`：

```cpp
struct SweepPoint { float snr_db; double ber_sim, ber_theory; std::uint64_t errors, bits; };
struct SweepResult { std::string sim_type, name, qam; int mu, n_fft, n_rb, n_sym;
  std::vector<SweepPoint> points; double elapsed_s, throughput_mbps;
  std::map<std::string, double> metrics; };
bool write_csv(const std::string& path, const SweepResult& r);
bool write_html(const std::string& path, const SweepResult& r);
std::string to_json(const SweepResult& r), console_table(const SweepResult& r);
```

各链路（头文件 `phy/sim/link_*.h`，配置结构体均继承 `LinkConfig`）：

```cpp
struct OfdmAwgnConfig : LinkConfig {};
std::uint64_t slot_bits(const OfdmAwgnConfig& c);
SweepResult run_ofdm_awgn_sweep(const OfdmAwgnConfig& cfg, bool verbose = true);

struct PdschTdlConfig : LinkConfig {
  std::string channel; double doppler_hz, delay_spread_ns;
  int dmrs_l0, est_smooth; std::string fade_mode; };
std::uint64_t pdsch_slot_bits(const PdschTdlConfig& c);
SweepResult run_pdsch_tdl_sweep(const PdschTdlConfig& cfg, bool verbose = true);

struct PdschCodedConfig : LinkConfig {
  double code_rate; std::string channel; double doppler_hz, delay_spread_ns;
  int dmrs_l0, est_smooth, ldpc_iter, max_retx; bool transform_precoding;
  std::string fade_mode; };
SweepResult run_pdsch_coded_sweep(const PdschCodedConfig& cfg, bool verbose = true);

struct PdschMimoConfig : LinkConfig {
  int n_tx, n_rx, n_layers, pmi; bool amc; double code_rate; float sir_db, tx_power_db;
  std::string channel; int dmrs_l0, ldpc_iter; };
SweepResult run_pdsch_mimo_sweep(const PdschMimoConfig& cfg, bool verbose = true);

struct PdcchConfig : LinkConfig { int ncellid, dci_len, true_al, cce_start;
  std::string channel; double doppler_hz, delay_spread_ns; };
SweepResult run_pdcch_sweep(const PdcchConfig& cfg, bool verbose = true);

struct SsbSearchConfig : LinkConfig { int true_ncellid; std::string channel;
  double doppler_hz, delay_spread_ns; };
SweepResult run_ssb_search_sweep(const SsbSearchConfig& cfg, bool verbose = true);
struct SsbFullConfig : LinkConfig { int ncellid, ibar_ssb, sfn, hrf, Lssb, kssb;
  std::string channel; double doppler_hz, delay_spread_ns; };
SweepResult run_ssb_full_sweep(const SsbFullConfig& cfg, bool verbose = true);

struct LtePdschConfig : LinkConfig { int n_pdcch_sym, tbs, n_cell_id, max_iter;
  std::string channel; double doppler_hz, delay_spread_ns; };
SweepResult run_lte_pdsch_sweep(const LtePdschConfig& cfg, bool verbose = true);
struct LtePuschConfig : LinkConfig { int tbs, n_cell_id, cyclic_shift, max_iter;
  std::string channel; double doppler_hz, delay_spread_ns; };
SweepResult run_lte_pusch_sweep(const LtePuschConfig& cfg, bool verbose = true);
struct LtePdcchConfig : LinkConfig { int n_pdcch_sym, dci_len, true_al, n_cell_id;
  std::string channel; double doppler_hz, delay_spread_ns; };
SweepResult run_lte_pdcch_sweep(const LtePdcchConfig& cfg, bool verbose = true);

struct PbchConfig { std::string name; int n_rb, n_cell_id, n_ports; bool extended_cp;
  std::string channel, fade_mode; double doppler_hz, delay_spread_ns;
  float snr_start_db, snr_stop_db, snr_step_db; double target_errors;
  std::uint64_t max_frames; int min_frames; std::uint64_t seed; int n_threads; };
SweepResult run_pbch_sweep(const PbchConfig& cfg, bool verbose = true);

struct PhichChannel { int group_index, seq_index, hi; };
struct PhichConfig : LinkConfig { int n_cell_id; bool extended_cp;
  std::string phich_duration, phich_ng; std::vector<PhichChannel> channels;
  std::string channel; double doppler_hz, delay_spread_ns; };
SweepResult run_phich_sweep(const PhichConfig& cfg, bool verbose = true);
```

并行工具 `phy/sim/parallel.h`（header-only，`std::thread`，无 OpenMP）：

```cpp
inline constexpr std::uint64_t kSlotChunk = 16;
inline int resolve_threads(int requested);           // 环境变量 PHY_SIM_THREADS 可覆盖
template <typename F> inline void parallel_for(int n_threads, std::uint64_t count, F&& body);
inline std::uint64_t slot_seed(std::uint64_t base, std::uint64_t snr_idx, std::uint64_t slot);
```

---

## 8. `phy::conformance`（M6，部分接口已存在）

`phy/conformance/compare.h` 提供完整曲线对比和单点门限（anchor）对比。内置两条公开引用的 FRC 门限 CSV；完整 38.141/36.141 BLER 曲线仍需授权数据（见 `docs/CONFORMANCE.md`）：

```cpp
struct CurvePoint { double snr_db, bler; };
struct CurveComparison { double ref_snr_db, sim_snr_db, gap_db, max_bler_delta; bool ok; std::string note; };
struct AnchorComparison { double ref_snr_db, ref_bler, sim_bler, sim_snr_db, gap_db;
                          bool ok; std::string note; };
bool load_curve_csv(const std::string& path, std::vector<CurvePoint>& out, std::string& err);
bool save_curve_csv(const std::string& path, const std::vector<CurvePoint>& curve);
double bler_at_snr(const std::vector<CurvePoint>& curve, double snr_db);
double snr_at_bler(const std::vector<CurvePoint>& curve, double target_bler);
CurveComparison compare_curves(const std::vector<CurvePoint>& sim, const std::vector<CurvePoint>& ref,
                               double target_bler, double tol_db);
AnchorComparison compare_anchor(const std::vector<CurvePoint>& sim, double ref_snr_db,
                                double ref_bler, double tol_db);
```

---

## 9. `phy::ai`

`include/phy/ai/` 与 `src/ai/` 提供 `Module` 统一接口、零依赖张量与 MLP、首个任务“神经信道估计”；已接入两套构建并有单元测试。ONNX 后端未实现。

```cpp
// phy/ai/module.h
namespace phy::ai {
class Module {
 public:
  virtual ~Module() = default;
  virtual std::string name() const = 0;
  virtual void forward(const Tensor& x, Tensor& y) const = 0;
  virtual bool load(const std::string& path) = 0;
  virtual bool save(const std::string& path) const = 0;
};
}

// phy/ai/nn/tensor.h —— 行优先 float 张量；复数信号按 [re0, im0, re1, im1, ...] 交错存放
namespace phy::ai {
class Tensor {
 public:
  Tensor() = default;
  explicit Tensor(std::vector<std::size_t> shape);
  Tensor(std::vector<std::size_t> shape, std::vector<float> data);
  static std::size_t element_count(const std::vector<std::size_t>& shape);
  Tensor& reshape(std::vector<std::size_t> shape);
  float& at(std::size_t linear);  float& at(std::initializer_list<std::size_t> indices);
  const std::vector<std::size_t>& shape() const;  std::size_t size() const;
  std::vector<float>& data();  float* data_ptr();  std::string to_string() const;
};
}
namespace phy::ai::nn { using Tensor = phy::ai::Tensor; }

// phy/ai/nn/mlp.h —— Dense + ReLU（末层线性），文本序列化
namespace phy::ai::nn {
struct Dense { std::size_t in, out; bool relu; std::vector<float> w, b; };
struct FitOptions { std::size_t epochs = 120; float lr = 0.01f;
                    std::size_t batch_size = 32; unsigned seed = 1u; };
class Mlp : public Module {
 public:
  explicit Mlp(std::initializer_list<std::size_t> widths);
  explicit Mlp(const std::vector<std::size_t>& widths);
  std::string name() const override;
  void forward(const Tensor& x, Tensor& y) const override;
  float fit(const Tensor& x, const Tensor& target, const FitOptions& opt = {});
  float mse(const Tensor& x, const Tensor& target) const;
  bool load(const std::string& path) override;  bool save(const std::string& path) const override;
  bool load(std::istream& is);  bool save(std::ostream& os) const;
  std::size_t input_size() const;  std::size_t output_size() const;
  const std::vector<Dense>& layers() const;
};
}

// phy/ai/tasks/channel_estimation.h —— 从导频 LS 估计全带信道
namespace phy::ai::tasks {
struct ChannelSample { Tensor pilots, full; };
struct ChannelEstConfig { std::size_t num_subcarriers = 64, num_pilots = 8;
                          std::vector<std::size_t> hidden = {32, 24}; unsigned seed = 20261126u; };
class NeuralChannelEstimator : public Module {
 public:
  explicit NeuralChannelEstimator(ChannelEstConfig cfg = {});
  std::string name() const override;
  void forward(const Tensor& x, Tensor& y) const override;
  void infer(const Tensor& pilot_ls, Tensor& h_full) const;
  ChannelSample make_sample(float noise_std, phy::rnd::Rng& rng) const;
  std::vector<ChannelSample> make_dataset(std::size_t n, float noise_std, unsigned seed) const;
  float train(std::size_t epochs = 200, float lr = 0.01f, std::size_t batch_size = 32,
              float noise_std = 0.03f, std::size_t num_samples = 512, unsigned seed = 7u);
  float mse(const std::vector<ChannelSample>& samples) const;
  float mse(const Tensor& pilot_ls, const Tensor& true_h) const;
  float baseline_mse() const;  float trained_mse() const;
  const nn::Mlp& mlp() const;
  bool load(const std::string& path) override;  bool save(const std::string& path) const override;
};
}
```

---

## 10. `phy::web`

`include/phy/web/http_server.h`、`src/web/http_server.cpp`、`apps/phy_web.cpp` 与 `web/` 前端资源已加入仓库，并已接入两套构建。仪表盘仅用于本地/可信网络，无鉴权。

```cpp
// include/phy/web/http_server.h
namespace phy::web {
class HttpServer {
 public:
  HttpServer(int port, std::string web_root);
  ~HttpServer();
  HttpServer(const HttpServer&) = delete;
  HttpServer& operator=(const HttpServer&) = delete;
  bool start();   // 创建并绑定监听 socket
  void run();     // 阻塞服务循环（可在工作线程中调用以便 stop()）
  void stop();
};
}
```

`apps/phy_web.cpp` 的命令行参数为 `--port <n>`（默认 8080）与 `--web-root <dir>`（默认 `web`）；启动方式见 `docs/USER_GUIDE.md` 第 6 节。
