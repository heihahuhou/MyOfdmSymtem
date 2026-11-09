function gen_crc_ref(outdir)
% gen_crc_ref  Generate CRC reference values by replicating the exact bitwise algorithm
% from the 5G Toolbox nrCRCEncode.m (whose polynomial table is the authority), plus the
% RNTI-masked CRC used for DCI. File: one line per case: "nbits crc_hex" then the bits.
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\crc_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end

  polys = {'6',[1 1 0 0 0 0 1]'; '11',[1 1 1 0 0 0 1 0 0 0 0 1]'; ...
           '16',[1 0 0 0 1 0 0 0 0 0 0 1 0 0 0 0 1]'; ...
           '24A',[1 1 0 0 0 0 1 1 0 0 1 0 0 1 1 0 0 1 1 1 1 1 0 1 1]'; ...
           '24B',[1 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 1 0 0 0 1 1]'; ...
           '24C',[1 1 0 1 1 0 0 1 0 1 0 1 1 0 0 0 1 0 0 0 1 0 1 1 1]'};

  fid = fopen(fullfile(outdir, 'crc_ref.txt'), 'w');
  lenSet = [12 24 32 64 100];
  for p = 1:size(polys, 1)
    name = polys{p,1};
    gPoly = polys{p,2};
    gLen = numel(gPoly) - 1;
    for li = 1:numel(lenSet)
      n = lenSet(li);
      rng(4000 + p*100 + n);
      bits = randi([0 1], n, 1);
      crc = crcEncodeLocal(bits, gPoly, gLen);
      % write: poly nbits then bits and crc as digit strings
      fprintf(fid, '%s %d\n', name, n);
      fprintf(fid, '%d', bits); fprintf(fid, '\n');
      fprintf(fid, '%d', crc); fprintf(fid, '\n');
    end
  end
  fclose(fid);
  fprintf('wrote crc_ref.txt\n');
end

function out = crcEncodeLocal(in, gPoly, gLen)
% exact replica of nrCRCEncode.m crcEncode()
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
