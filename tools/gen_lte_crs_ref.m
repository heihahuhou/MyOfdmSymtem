function gen_lte_crs_ref(outdir)
% gen_lte_crs_ref  Cell-specific reference signal reference data (port 0) from lteCellRS /
% lteCellRSIndices, plus the position of every CRS-bearing RE.
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\lte_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end
  fid = fopen(fullfile(outdir, 'lte_crs_ref.txt'), 'w');
  cases = {6, 0, 'Normal'; 6, 1, 'Normal'; 6, 42, 'Normal'; 25, 500, 'Normal'; 6, 7, 'Extended'};
  for i = 1:size(cases, 1)
    enb = struct('NDLRB', cases{i,1}, 'NCellID', cases{i,2}, 'CyclicPrefix', cases{i,3}, ...
                 'CellRefP', 1, 'NSubframe', 0);
    sym = lteCellRS(enb, 0);
    idx = lteCellRSIndices(enb, 0);
    % convert 1-based column-major indices to 0-based linear (l*n_sc + k)
    nsc = cases{i,1} * 12;
    lin = double(idx(:)) - 1;
    fprintf(fid, '%d %d %s %d\n', cases{i,1}, cases{i,2}, cases{i,3}, numel(lin));
    fprintf(fid, '%d ', lin); fprintf(fid, '\n');
    % symbols: real and imaginary scaled by 1e6 and rounded, to keep the file textual
    fprintf(fid, '%d ', round(real(sym(:))' * 1e6)); fprintf(fid, '\n');
    fprintf(fid, '%d ', round(imag(sym(:))' * 1e6)); fprintf(fid, '\n');
    fprintf(fid, '%d\n', nsc);
  end
  fclose(fid);
  fprintf('wrote lte_crs_ref.txt\n');
end
