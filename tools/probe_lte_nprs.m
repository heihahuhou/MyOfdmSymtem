function probe_lte_nprs(outdir)
% probe_lte_nprs  Extract the cyclic-shift hopping value n_PRS(N_ID, slot) for many cell IDs.
% With CyclicShift=0 and DynCyclicShift=0, info.NCS equals n_PRS directly.
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\lte_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end
  fid = fopen(fullfile(outdir, 'lte_nprs_ref.txt'), 'w');
  for nid = 0:89
    ue = struct('NCellID', nid, 'NSubframe', 0, 'CyclicPrefixUL', 'Normal', ...
                'NTxAnts', 1, 'Hopping', 'Off', 'CyclicShift', 0, 'SeqGroup', 0);
    chs = struct('PRBSet', (0:5).', 'NLayers', 1, 'DynCyclicShift', 0);
    [~, info] = ltePUSCHDRS(ue, chs);
    % NCS = (n1 + n2 + n_PRS) mod 12 with n1 = n2 = 0
    ncs = info(1).NCS;
    fprintf(fid, '%d %d %d\n', nid, ncs(1), ncs(2));
  end
  fclose(fid);
  fprintf('wrote lte_nprs_ref.txt\n');
end
