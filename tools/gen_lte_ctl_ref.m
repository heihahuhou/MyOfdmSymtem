function gen_lte_ctl_ref(outdir)
% gen_lte_ctl_ref  Reference data for the LTE control channels:
%   * lteDCIEncode  (PDCCH: CRC16 + RNTI mask + tail-biting convolutional code + rate match)
%   * ltePCFICH     (CFI codeword + scrambling + QPSK)
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\lte_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end

  % ---- DCI encode ----
  fid = fopen(fullfile(outdir, 'lte_dci_ref.txt'), 'w');
  cases = {20, 4660, 72; 27, 1, 144; 43, 0, 288; 12, 65535, 72; 55, 12345, 576};
  for i = 1:size(cases, 1)
    Kin = cases{i,1}; rnti = cases{i,2}; outlen = cases{i,3};
    rng(8000 + i);
    dci = randi([0 1], Kin, 1, 'int8');
    ue = struct('RNTI', rnti, 'PDCCHFormat', 0);
    [cw, mcrc] = lteDCIEncode(ue, dci, outlen);
    fprintf(fid, '%d %d %d %d %d\n', Kin, rnti, outlen, numel(cw), mcrc);
    fprintf(fid, '%d', dci); fprintf(fid, '\n');
    fprintf(fid, '%d', cw); fprintf(fid, '\n');
  end
  fclose(fid);
  fprintf('wrote lte_dci_ref.txt\n');

  % ---- PCFICH ----
  fid = fopen(fullfile(outdir, 'lte_pcfich_ref.txt'), 'w');
  for cfi = 1:3
    enb = struct('NDLRB', 25, 'NCellID', 42, 'NSubframe', 0, 'CyclicPrefix', 'Normal', 'CellRefP', 1);
    cw = lteCFI(struct('CFI', cfi));
    sym = ltePCFICH(enb, cw);
    fprintf(fid, '%d %d\n', cfi, numel(sym));
    fprintf(fid, '%d ', cw(:)'); fprintf(fid, '\n');
    fprintf(fid, '%d ', round(real(sym(:))' * 1e6)); fprintf(fid, '\n');
    fprintf(fid, '%d ', round(imag(sym(:))' * 1e6)); fprintf(fid, '\n');
  end
  fclose(fid);
  fprintf('wrote lte_pcfich_ref.txt\n');
end
