function gen_lte_ofdm_ref(outdir)
% gen_lte_ofdm_ref  Reference values from lteOFDMInfo for the LTE frame structure:
% Nfft, cyclic prefix lengths and sampling rate for each bandwidth / CP type.
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\lte_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end
  fid = fopen(fullfile(outdir, 'lte_ofdm_ref.txt'), 'w');
  nrbs = [6 15 25 50 75 100];
  cps = {'Normal', 'Extended'};
  for i = 1:numel(nrbs)
    for j = 1:numel(cps)
      enb = struct('NDLRB', nrbs(i), 'CyclicPrefix', cps{j}, 'NCellID', 0);
      info = lteOFDMInfo(enb);
      fprintf(fid, '%d %s %d %d %d\n', nrbs(i), cps{j}, info.Nfft, ...
              round(info.SamplingRate), numel(info.CyclicPrefixLengths));
      fprintf(fid, '%d ', info.CyclicPrefixLengths);
      fprintf(fid, '\n');
      fprintf(fid, '%d %d\n', info.Nfft, numel(info.CyclicPrefixLengths));
    end
  end
  fclose(fid);
  fprintf('wrote lte_ofdm_ref.txt\n');
end
