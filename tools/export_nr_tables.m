function export_nr_tables(outdir)
% export_nr_tables  Export NR LDPC base graphs (and any loaded fields) to CSV.
% Uses base MATLAB file I/O only (no 5G Toolbox license check).
  if nargin < 1
    outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data';
  end
  if ~exist(outdir, 'dir'), mkdir(outdir); end

  S = load('D:\Program Files\Polyspace\R2020b\toolbox\5g\5g\+nr5g\+internal\+ldpc\baseGraph.mat');
  fn = fieldnames(S);
  for k = 1:numel(fn)
    f = fn{k};
    v = S.(f);
    fprintf('%s size=%s class=%s\n', f, mat2str(size(v)), class(v));
    w = full(v);
    % dump as a flat row-major integer vector so C++ can read it unambiguously
    path = fullfile(outdir, [f '.csv']);
    dlmwrite(path, w(:).', 'delimiter', ',', 'precision', '%d');
    fprintf('wrote %s\n', path);
  end
end
