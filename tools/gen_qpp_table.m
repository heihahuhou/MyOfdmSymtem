function gen_qpp_table(outfile)
% gen_qpp_table  Recover the LTE turbo QPP interleaver (f1, f2) for all legal block
% sizes by reverse-engineering the licensed lteTurboEncode.
%
% The interleaver is c'_i = c_{pi(i)}. Feeding a single "1" at input position i puts the
% "1" at position pi^{-1}(i) in the interleaved stream; the RSC parity at that instant is
% 1, so q(i) = pi^{-1}(i) = first nonzero index of the P2 stream. We then brute-force
% (f1, f2) from the inverse equations  f1*q(i) + f2*q(i)^2 = i (mod K).
  if nargin < 1, outfile = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\lte_qpp.txt'; end

  Ks = [40:8:512 528:16:1024 1056:32:2048 2112:64:6144];  % TS 36.212 Table 5.1.3-3

  fid = fopen(outfile, 'w');
  if fid < 0, error('cannot open %s', outfile); end
  for idx = 1:numel(Ks)
    K = Ks(idx);
    q = zeros(1, 3);
    for i = 1:3
      e = zeros(K, 1); e(i+1) = 1;           % position i (0-based)
      out = lteTurboEncode(e);
      P2 = out(2*(K+4)+1 : 3*(K+4));
      q(i) = find(P2, 1, 'first') - 1;       % pi^{-1}(i)
    end

    % brute force f1 (odd), f2 (even) from the inverse equations (vectorized, double)
    f1s = 1:2:K-1;
    f2s = 0:2:K-1;
    [F1, F2] = ndgrid(f1s, f2s);
    ok = (mod(F1*q(1) + F2*q(1)^2, K) == 1) & ...
         (mod(F1*q(2) + F2*q(2)^2, K) == 2) & ...
         (mod(F1*q(3) + F2*q(3)^2, K) == 3);
    [r, c] = find(ok, 1);
    if isempty(r), fprintf('WARNING: no fit K=%d q=[%d %d %d]\n', K, q(1), q(2), q(3)); continue; end
    fprintf(fid, '%d %d %d\n', K, f1s(r), f2s(c));
  end
  fclose(fid);
  fprintf('done: %s\n', outfile);
end
