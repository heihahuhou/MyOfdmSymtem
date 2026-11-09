function probe_lte_fgh(outdir)
% probe_lte_fgh  Build the full f_gh(floor(N_ID/30)) table by sampling ltePUSCHDRS with
% Hopping='Group' at N_ID = 30*floor (f_ss = 0 in every bucket).
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\lte_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end
  fid = fopen(fullfile(outdir, 'lte_fgh_ref.txt'), 'w');
  for floorv = 0:16
    nid = floorv * 30;
    ue = struct('NCellID', nid, 'NSubframe', 0, 'CyclicPrefixUL', 'Normal', ...
                'NTxAnts', 1, 'Hopping', 'Group', 'CyclicShift', 0, 'SeqGroup', 0);
    chs = struct('PRBSet', (0:5).', 'NLayers', 1, 'DynCyclicShift', 0);
    [~, info] = ltePUSCHDRS(ue, chs);
    u = info(1).SeqGroup;
    fprintf(fid, '%d %d %d\n', floorv, u(1), u(2));
  end
  fclose(fid);
  fprintf('wrote lte_fgh_ref.txt\n');
end
