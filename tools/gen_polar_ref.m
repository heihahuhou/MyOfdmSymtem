function gen_polar_ref(outdir)
% gen_polar_ref  Generate NR Polar reference codewords (rate-matched) using the internal
% 5G Toolbox functions (no license needed). Replicates nrPolarEncode + nrRateMatchPolar
% for the downlink config (nMax=9, iIL=true).
% File format: line1 "K E N", line2 msg bits, line3 rate-matched codeword bits.
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\polar_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end

  cases = {36 108; 56 864; 40 100; 132 256; 100 300; 24 72; 164 512};

  for k = 1:size(cases,1)
    K = cases{k,1}; E = cases{k,2};
    nMax = 9; iIL = true;
    rng(5000 + k);
    msg = randi([0 1], K, 1);

    pi = nr5g.internal.polar.interleaveMap(K);
    inIntr = msg(pi+1);
    [F, qPC] = nr5g.internal.polar.construct(K, E, nMax);
    N = length(F);
    nPC = length(qPC);
    u = zeros(N,1);
    if nPC > 0
      y0=0; y1=0; y2=0; y3=0; y4=0; kk=1;
      for idx=1:N
        yt=y0; y0=y1; y1=y2; y2=y3; y3=y4; y4=yt;
        if F(idx)
          u(idx)=0;
        else
          if any(idx==(qPC+1)), u(idx)=y0;
          else, u(idx)=inIntr(kk); kk=kk+1; y0=bitxor(y0,u(idx));
          end
        end
      end
    else
      u(F==0) = inIntr;
    end

    n = log2(N);
    ak0 = [1 0; 1 1]; G = ak0;
    for i = 1:n-1, G = kron(G, ak0); end
    coded = mod(u'*G, 2)';

    jn = nr5g.internal.polar.subblockInterleaveMap(N);
    y = coded(jn+1);
    if E >= N
      outE = zeros(E,1);
      for kk = 0:E-1, outE(kk+1) = y(mod(kk,N)+1); end
    elseif K/E <= 7/16
      outE = y(end-E+1:end);
    else
      outE = y(1:E);
    end

    name = sprintf('polar_k%d_e%d.txt', K, E);
    fid = fopen(fullfile(outdir, name), 'w');
    fprintf(fid, '%d %d %d\n', K, E, N);
    fprintf(fid, '%d', msg); fprintf(fid, '\n');
    fprintf(fid, '%d', outE.'); fprintf(fid, '\n');
    fclose(fid);
    fprintf('wrote %s\n', name);
  end
end
