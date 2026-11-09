function probe_lte_rm_binary(outdir)
% probe_lte_rm_binary  Identify the LTE turbo rate-matcher permutation exactly.
% K = 3072 -> Kp = 1024, R = C = 32, no <NULL> padding, so the sub-block interleaver is a
% pure permutation. Run 12 times with in[i] = bit r of i; the 12-bit signature recovered
% from each output position identifies the exact source bit (0..4095 needs 12 bits, using
% only 11 aliases indices >= 2048).
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\lte_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end
  len = 3072; E = 3072; rv = 0;
  fid = fopen(fullfile(outdir, 'binary_probe.txt'), 'w');
  fprintf(fid, '%d %d %d %d\n', len, E, rv, 12);
  for r = 0:11
    in = zeros(len, 1, 'int8');
    for i = 0:len-1
      in(i+1) = bitand(bitshift(i, -r), 1);
    end
    out = lteRateMatchTurbo(in, E, rv);
    fprintf(fid, '%d', out(:)');
    fprintf(fid, '\n');
  end
  fclose(fid);
  fprintf('wrote binary_probe.txt\n');
end
