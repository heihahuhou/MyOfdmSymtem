function dump_polar_frozen(outdir)
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\polar_ref'; end
  cases = {100 300; 164 512; 24 72; 56 864};
  for c = 1:size(cases,1)
    K = cases{c,1}; E = cases{c,2};
    [F,qPC] = nr5g.internal.polar.construct(K,E,9);
    name = sprintf('frozen_k%d_e%d.txt', K, E);
    fid = fopen(fullfile(outdir,name), 'w');
    fprintf(fid, '%d', F');
    fclose(fid);
    fprintf('F k%d_e%d N=%d nPC=%d\n', K, E, length(F), length(qPC));
  end
end
