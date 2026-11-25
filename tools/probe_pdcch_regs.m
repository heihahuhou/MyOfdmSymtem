function probe_pdcch_regs(outdir)
% probe_pdcch_regs  For several (N_RB, N_ID, CFI) configurations, report the PCFICH and PHICH
% resource positions AND the position of every PDCCH RE, so the REG numbering convention can
% be reverse-engineered.
  if nargin < 1, outdir = 'F:\13-DSH-workspace\02_OFDM_System\tools\data\lte_ref'; end
  if ~exist(outdir, 'dir'), mkdir(outdir); end
  fid = fopen(fullfile(outdir, 'pdcch_regs_probe.txt'), 'w');
  cases = {6,0,1; 6,42,1; 25,0,1; 25,42,1; 25,42,2; 50,42,1; 100,42,1};
  for i = 1:size(cases,1)
    nrb = cases{i,1}; nid = cases{i,2}; cfi = cases{i,3};
    enb = struct('NDLRB',nrb,'NCellID',nid,'NSubframe',0,'CyclicPrefix','Normal', ...
                 'CellRefP',1,'CFI',cfi,'Ng','Sixth','PHICHDuration','Normal','DuplexMode','FDD');
    nsc = nrb*12;
    a1 = ltePCFICHIndices(enb);        ip = mod(double(a1(:)')-1, nsc);
    a2 = ltePHICHIndices(enb);         ih = mod(double(a2(:)')-1, nsc);
    a3 = ltePDCCHIndices(enb,'0based'); id = mod(double(a3(:,1)')', nsc);
    fprintf(fid, '%d %d %d %d %d %d\n', nrb, nid, cfi, numel(ip), numel(ih), numel(id));
    fprintf(fid, '%d ', sort(ip)); fprintf(fid, '\n');
    fprintf(fid, '%d ', sort(ih)); fprintf(fid, '\n');
  end
  fclose(fid);
  fprintf('wrote pdcch_regs_probe.txt\n');
end
