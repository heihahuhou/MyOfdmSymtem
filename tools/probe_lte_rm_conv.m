function probe_lte_rm_conv(outdir)
% probe_lte_rm_conv  Binary-signature probe of lteRateMatchConvolutional.
% K' = 44 per sub-block (3 streams, 132 bits in) -> R = 2, C = 32, K_Pi = 64, with <NULL>
% padding, so the signature also reveals where the dummy bits sit.
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\lte_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end
  len = 132; E = 192; nb = 8;  % 132 < 256 so 8 bits suffice
  fid = fopen(fullfile(outdir, 'conv_probe.txt'), 'w');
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
  fprintf('wrote conv_probe.txt\n');
end
