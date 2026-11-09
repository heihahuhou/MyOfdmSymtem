function gen_lte_ul_ref(outdir)
% gen_lte_ul_ref  Reference data for the LTE uplink: SC-FDMA parameters (lteSCFDMAInfo) and
% PUSCH demodulation reference signals (ltePUSCHDRS), including the per-slot u/v/alpha used.
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\lte_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end

  % ---- SC-FDMA info ----
  fid = fopen(fullfile(outdir, 'lte_scfdma_ref.txt'), 'w');
  nrbs = [6 15 25 50 75 100];
  cps = {'Normal', 'Extended'};
  for i = 1:numel(nrbs)
    for j = 1:numel(cps)
      ue = struct('NULRB', nrbs(i), 'CyclicPrefixUL', cps{j});
      info = lteSCFDMAInfo(ue);
      fprintf(fid, '%d %s %d %d %d\n', nrbs(i), cps{j}, info.Nfft, ...
              round(info.SamplingRate), numel(info.CyclicPrefixLengths));
      fprintf(fid, '%d ', info.CyclicPrefixLengths);
      fprintf(fid, '\n');
    end
  end
  fclose(fid);
  fprintf('wrote lte_scfdma_ref.txt\n');

  % ---- PUSCH DMRS ----
  fid = fopen(fullfile(outdir, 'lte_pusch_dmrs_ref.txt'), 'w');
  cases = {42, 0, 6, 0, 'Off'; ...   % NCellID, CyclicShift, NRB, PRB start, Hopping
           42, 3, 6, 0, 'Off'; ...
           0,  0, 6, 0, 'Group'; ...
           7,  2, 25, 0, 'Off'; ...
           500, 5, 15, 0, 'Sequence'; ...
           42, 1, 6, 6, 'Off'};
  for i = 1:size(cases, 1)
    nid = cases{i,1}; cs = cases{i,2}; nrb = cases{i,3}; prbStart = cases{i,4};
    hop = cases{i,5};
    ue = struct('NCellID', nid, 'NSubframe', 0, 'CyclicPrefixUL', 'Normal', ...
                'NTxAnts', 1, 'Hopping', hop, 'CyclicShift', cs, 'SeqGroup', 0);
    chs = struct('PRBSet', (prbStart:prbStart+nrb-1).', 'NLayers', 1, 'DynCyclicShift', 0);
    [sym, info] = ltePUSCHDRS(ue, chs);
    fprintf(fid, '%d %d %d %d %s %d\n', nid, cs, nrb, prbStart, hop, numel(sym));
    fprintf(fid, '%d ', info(1).Alpha); fprintf(fid, '\n');
    fprintf(fid, '%d ', info(1).SeqGroup); fprintf(fid, '\n');
    fprintf(fid, '%d ', info(1).SeqIdx); fprintf(fid, '\n');
    fprintf(fid, '%d ', info(1).RootSeq); fprintf(fid, '\n');
    fprintf(fid, '%d ', info(1).NCS); fprintf(fid, '\n');
    fprintf(fid, '%d ', round(real(sym(:))' * 1e6)); fprintf(fid, '\n');
    fprintf(fid, '%d ', round(imag(sym(:))' * 1e6)); fprintf(fid, '\n');
  end
  fclose(fid);
  fprintf('wrote lte_pusch_dmrs_ref.txt\n');
end
