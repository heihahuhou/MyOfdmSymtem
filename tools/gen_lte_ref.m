function gen_lte_ref(outdir)
% gen_lte_ref  Reference data for LTE code block segmentation and rate matching,
% produced by the licensed LTE Toolbox functions (lteCodeBlockSegment,
% lteRateMatchTurbo, lteRateMatchConvolutional, lteTurboEncode).
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\lte_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end

  % ---- code block segmentation ----
  segLens = [40 1000 6144 6145 10000 40000 75376];
  fid = fopen(fullfile(outdir, 'lte_segment_ref.txt'), 'w');
  for i = 1:numel(segLens)
    B = segLens(i);
    rng(7000 + i);
    blk = randi([0 1], B, 1, 'int8');
    cbs = lteCodeBlockSegment(blk);
    C = numel(cbs);
    fprintf(fid, '%d %d\n', B, C);
    fprintf(fid, '%d', blk); fprintf(fid, '\n');
    for c = 1:C
      v = cbs{c};
      fprintf(fid, '%d\n', numel(v));
      fprintf(fid, '%d', v); fprintf(fid, '\n');
    end
  end
  fclose(fid);
  fprintf('wrote lte_segment_ref.txt\n');

  % ---- turbo rate matching (UL-SCH style, no soft buffer limit) ----
  rmCases = {132, 100, 0; 132, 100, 1; 132, 300, 2; 3072, 2000, 0; 3072, 5000, 3; 6144, 30576, 0};
  fid = fopen(fullfile(outdir, 'lte_ratematch_ref.txt'), 'w');
  for i = 1:size(rmCases, 1)
    K = rmCases{i,1}; E = rmCases{i,2}; rv = rmCases{i,3};
    rng(7100 + i);
    in = randi([0 1], K, 1, 'int8');
    out = lteRateMatchTurbo(in, E, rv);
    fprintf(fid, '%d %d %d %d\n', K, E, rv, numel(out));
    fprintf(fid, '%d', in); fprintf(fid, '\n');
    fprintf(fid, '%d', out); fprintf(fid, '\n');
  end
  fclose(fid);
  fprintf('wrote lte_ratematch_ref.txt\n');

  % ---- convolutional rate matching (input length must be a multiple of 3) ----
  ccCases = {132, 100; 132, 300; 33, 20; 66, 200; 132, 50; 99, 500; 309, 800; 6, 12};
  fid = fopen(fullfile(outdir, 'lte_ratematch_conv_ref.txt'), 'w');
  for i = 1:size(ccCases, 1)
    K = ccCases{i,1}; E = ccCases{i,2};
    rng(7200 + i);
    in = randi([0 1], K, 1, 'int8');
    out = lteRateMatchConvolutional(in, E);
    fprintf(fid, '%d %d %d\n', K, E, numel(out));
    fprintf(fid, '%d', in); fprintf(fid, '\n');
    fprintf(fid, '%d', out); fprintf(fid, '\n');
  end
  fclose(fid);
  fprintf('wrote lte_ratematch_conv_ref.txt\n');

  % ---- turbo encode (K, 3 streams) ----
  encCases = [40 6144];
  fid = fopen(fullfile(outdir, 'lte_turbo_ref.txt'), 'w');
  for i = 1:numel(encCases)
    K = encCases(i);
    rng(7300 + i);
    in = randi([0 1], K, 1, 'int8');
    out = lteTurboEncode(in);
    fprintf(fid, '%d %d\n', K, numel(out));
    fprintf(fid, '%d', in); fprintf(fid, '\n');
    fprintf(fid, '%d', out); fprintf(fid, '\n');
  end
  fclose(fid);
  fprintf('wrote lte_turbo_ref.txt\n');
end
