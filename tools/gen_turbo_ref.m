function gen_turbo_ref(outdir)
% gen_turbo_ref  Generate LTE turbo reference codewords via the licensed lteTurboEncode.
% File format: line1 "K", line2 msg bits, line3 codeword bits (length 3*(K+4)).
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\turbo_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end
  Ks = [40 96 200 512 6144];
  for i = 1:numel(Ks)
    K = Ks(i);
    rng(7000 + i);
    msg = randi([0 1], K, 1);
    out = lteTurboEncode(msg);
    name = sprintf('turbo_k%d.txt', K);
    fid = fopen(fullfile(outdir, name), 'w');
    fprintf(fid, '%d\n', K);
    fprintf(fid, '%d', msg); fprintf(fid, '\n');
    fprintf(fid, '%d', out.'); fprintf(fid, '\n');
    fclose(fid);
    fprintf('wrote %s\n', name);
  end
end
