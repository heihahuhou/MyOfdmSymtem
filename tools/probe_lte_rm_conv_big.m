function probe_lte_rm_conv_big(outdir)
% probe_lte_rm_conv_big  Convolutional rate-matcher probe with NO <NULL> padding:
% K = 3072 -> 3 sub-blocks of Kp = 1024, which is a multiple of 32, so R = 32 and the
% sub-block interleaver is a pure permutation of its input.
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\lte_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end
  len = 3072; E = 3072; nb = 12;
  fid = fopen(fullfile(outdir, 'conv_probe_big.txt'), 'w');
  fprintf(fid, '%d %d %d\n', len, E, nb);
  for r = 0:nb-1
    in = zeros(len, 1, 'int8');
    for i = 0:len-1
      in(i+1) = bitand(bitshift(i, -r), 1);
    end
    out = lteRateMatchConvolutional(in, E);
    fprintf(fid, '%d', out(:)');
    fprintf(fid, '\n');
  end
  fclose(fid);
  fprintf('wrote conv_probe_big.txt\n');
end
