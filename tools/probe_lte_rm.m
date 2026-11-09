function probe_lte_rm(outdir)
% probe_lte_rm  Reverse-engineer the LTE turbo rate matcher by feeding single-impulse
% inputs and recording where each bit lands in the (unpunctured, E = full-length) output.
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\lte_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end
  Kp = 44; len = 3*Kp; E = 192;
  fid = fopen(fullfile(outdir, 'impulse_probe.txt'), 'w');
  for p = [0 1 2 20 31 32 43 44 45 80 88 131]
    in = zeros(len, 1, 'int8'); in(p+1) = 1;
    out = lteRateMatchTurbo(in, E, 0);
    fprintf(fid, '%d:', p);
    idx = find(out);
    fprintf(fid, ' %d', idx - 1);
    fprintf(fid, '\n');
  end
  fclose(fid);
  fprintf('wrote impulse_probe.txt\n');
end
