function probe_lte_pucch1(outdir)
% probe_lte_pucch1  Build the resource-index -> (n_cs, n_oc, scrambling phase) mapping table
% for LTE PUCCH format 1/1a/1b by sampling ltePUCCH1 across resource indices.
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\lte_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end
  fid = fopen(fullfile(outdir, 'lte_pucch1_map.txt'), 'w');
  nerr = 0;
  for ds = [1 2 3]
    for ridx = 0:47
      ue = struct('NCellID', 0, 'NSubframe', 0, 'CyclicPrefixUL', 'Normal');
      chs = struct('ResourceIdx', ridx, 'DeltaShift', ds, 'CyclicShifts', 0);
      try
        [~, info] = ltePUCCH1(ue, chs, 1);
        o = info.OrthSeqIdx;
        sc = info.ScrambSeq;
        p0 = 0; if imag(sc(1)) ~= 0, p0 = 1; end
        p1 = 0; if numel(sc) > 1 && imag(sc(2)) ~= 0, p1 = 1; end
        fprintf(fid, '%d %d %d %d %d %d\n', ds, ridx, o(1), o(2), p0, p1);
      catch
        nerr = nerr + 1;
      end
    end
  end
  fclose(fid);
  fprintf('wrote lte_pucch1_map.txt (%d errors)\n', nerr);
end
