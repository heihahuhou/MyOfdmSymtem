function gen_bch_ref(outdir)
% gen_bch_ref  Replicate the nrBCH payload/interleave/scramble stage (no polar/CRC, which
% are already validated elsewhere) and dump 32-bit post-scramble payloads for comparison.
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\bch_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end
  A = 32;
  G = [16 23 18 17 8 30 10 6 24 7 0 5 3 2 1 4 9 11 12 13 14 15 19 20 21 22 25 26 27 28 29 31];
  cases = {321, 8, 18, 1, 10; 0, 4, 0, 0, 0; 1007, 64, 13, 1, 2047; 500, 8, 31, 0, 1023};

  for i = 1:size(cases, 1)
    nid = cases{i,1}; Lssb = cases{i,2}; idxoff = cases{i,3}; hrf = cases{i,4}; sfn = cases{i,5};
    rng(3000 + i);
    trblk = randi([0 1], 24, 1, 'int8');
    aBar = zeros(A, 1, 'int8');
    aBar(1:24) = trblk;
    aBar(25:28) = de2bi(mod(sfn,16), 4, 'left-msb')';
    aBar(29) = hrf;
    if Lssb == 64
      aBar(30:32) = de2bi(floor(idxoff/8), 3, 'left-msb')';
    else
      aBar(30:32) = [de2bi(floor(idxoff/16), 1, 'left-msb')'; 0; 0];
    end

    jSFN = 1; jHRF = 11; jSSB = 12; jOTH = 15;
    a = zeros(A, 1, 'int8'); isScr = true(A, 1);
    for idx = 0:A-1
      if ((idx > 0 && idx <= 6) || (idx >= 24 && idx <= 27))
        a(G(jSFN)+1) = aBar(idx+1);
        if (idx == 25) || (idx == 26), isScr(G(jSFN)+1) = false; end
        jSFN = jSFN + 1;
      elseif idx == 28
        a(G(jHRF)+1) = aBar(idx+1); isScr(G(jHRF)+1) = false;
      elseif idx >= 29 && idx <= 31
        a(G(jSSB)+1) = aBar(idx+1);
        if Lssb == 64, isScr(G(jSSB)+1) = false; end
        jSSB = jSSB + 1;
      else
        a(G(jOTH)+1) = aBar(idx+1); jOTH = jOTH + 1;
      end
    end

    if Lssb == 64, M = A - 6; else, M = A - 3; end
    v = aBar(26)*2 + aBar(27);
    full = nr5g.internal.PRBS(double(nid), v*M + M);
    seqSet = double(full(end-M+1:end));
    seq = false(A, 1); seq(isScr) = seqSet;
    aScr = double(xor(logical(a), seq));

    name = sprintf('bch_nid%d_L%d_k%d_h%d_s%d.txt', nid, Lssb, idxoff, hrf, sfn);
    fid = fopen(fullfile(outdir, name), 'w');
    fprintf(fid, '%d %d %d %d %d\n', nid, Lssb, idxoff, hrf, sfn);
    fprintf(fid, '%d', trblk); fprintf(fid, '\n');
    fprintf(fid, '%d', aScr); fprintf(fid, '\n');
    fclose(fid);
    fprintf('wrote %s\n', name);
  end
end
