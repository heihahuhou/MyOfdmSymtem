function probe_lte_rm_full(outdir)
% probe_lte_rm_full  Dump the full LTE turbo rate-matcher response to every unit impulse
% (Kp = 44, E = 192 = full circular buffer) so the interleaver mapping can be recovered.
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\lte_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end
  Kp = 44; len = 3*Kp; E = 192;
  fid = fopen(fullfile(outdir, 'impulse_full.txt'), 'w');
  for p = 0:len-1
    in = zeros(len, 1, 'int8'); in(p+1) = 1;
    out = lteRateMatchTurbo(in, E, 0);
    fprintf(fid, '%d:', p);
    fprintf(fid, ' %d', find(out) - 1);
    fprintf(fid, '\n');
  end
  fclose(fid);
  fprintf('wrote impulse_full.txt\n');
end
