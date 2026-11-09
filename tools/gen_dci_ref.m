function gen_dci_ref(outdir)
% gen_dci_ref  Reference for the DCI masked CRC24C (the PDCCH-specific construction):
% CRC24C over [1 x 24, dci] XOR rnti. Uses the exact bitwise CRC from nrCRCEncode.m.
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\dci_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end
  gPoly = [1 1 0 1 1 0 0 1 0 1 0 1 1 0 0 0 1 0 0 0 1 0 1 1 1]';
  gLen = 24;

  cases = {40, 4660; 24, 1; 100, 65519; 12, 0; 140, 12345};
  fid = fopen(fullfile(outdir, 'dci_ref.txt'), 'w');
  for i = 1:size(cases, 1)
    Kin = cases{i,1}; rnti = cases{i,2};
    rng(6000 + i);
    dci = randi([0 1], Kin, 1);
    padded = [ones(24,1); dci];
    crcBits = crcEncodeLocal(padded, gPoly, gLen);
    maskBits = de2bi(double(rnti), gLen, 'left-msb')';
    masked = xor(crcBits, maskBits > 0);
    fprintf(fid, '%d %d\n', Kin, rnti);
    fprintf(fid, '%d', dci); fprintf(fid, '\n');
    fprintf(fid, '%d', masked); fprintf(fid, '\n');
  end
  fclose(fid);
  fprintf('wrote dci_ref.txt\n');
end

function out = crcEncodeLocal(in, gPoly, gLen)
  inPad = [in; zeros(gLen,1)];
  remBits = [0; inPad(1:gLen,1)];
  for i = 1:length(inPad)-gLen
    dividendBlk = [remBits(2:end); inPad(i+gLen)];
    if dividendBlk(1) == 1
      remBits = mod(gPoly + dividendBlk, 2);
    else
      remBits = dividendBlk;
    end
  end
  out = remBits(2:end);
end
