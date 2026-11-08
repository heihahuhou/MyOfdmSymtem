function gen_ldpc_ref(outdir)
% gen_ldpc_ref  Generate bit-exact NR LDPC reference codewords using the internal
% encoder (works without a 5G Toolbox license). Format per file:
%   line1: "bgn Zc K N"
%   line2: info bits as a 0/1 string
%   line3: codeword bits as a 0/1 string
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\ldpc_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end

  cases = {1,10; 1,13; 1,15; 1,22; ...
           2,10; 2, 7; 2,15; 2,22};

  for k = 1:size(cases,1)
    bgn = cases{k,1};
    Zc  = cases{k,2};
    Kb  = (bgn == 1) * 22 + (bgn == 2) * 10;
    K   = Kb * Zc;
    N   = Zc * ((bgn == 1) * 66 + (bgn == 2) * 50 + 2);

    rng(1000 + k);
    info = randi([0 1], K, 1);
    cw = nr5g.internal.ldpc.encode(double(info), bgn, Zc);
    cw = mod(cw, 2);

    name = sprintf('bg%d_zc%d.txt', bgn, Zc);
    fid = fopen(fullfile(outdir, name), 'w');
    fprintf(fid, '%d %d %d %d\n', bgn, Zc, K, N);
    fprintf(fid, '%d', info); fprintf(fid, '\n');
    fprintf(fid, '%d', cw(:).'); fprintf(fid, '\n');
    fclose(fid);
    fprintf('wrote %s\n', name);
  end
end
