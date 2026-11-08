function gen_conv_ref(outdir)
% gen_conv_ref  Generate LTE convolutional code reference via the licensed
% lteConvolutionalEncode. File: line1 K, line2 msg, line3 codeword (length 3*K).
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\conv_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end
  Ks = [40 100 200];
  for i = 1:numel(Ks)
    K = Ks(i);
    rng(8000 + i);
    msg = randi([0 1], K, 1);
    out = lteConvolutionalEncode(msg);
    name = sprintf('conv_k%d.txt', K);
    fid = fopen(fullfile(outdir, name), 'w');
    fprintf(fid, '%d\n', K);
    fprintf(fid, '%d', msg); fprintf(fid, '\n');
    fprintf(fid, '%d', out.'); fprintf(fid, '\n');
    fclose(fid);
    fprintf('wrote %s\n', name);
  end
end
