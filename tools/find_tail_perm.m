function find_tail_perm
% find_tail_perm  Determine the LTE turbo tail-bit permutation (12 source bits -> 12
% output positions) by matching my computed termination bits against lteTurboEncode's
% tail across several random inputs.
  K = 40; f1 = 3; f2 = 10; D = K + 4;
  src = []; tgt = [];
  for trial = 1:30
    rng(9000 + trial);
    d = randi([0 1], K, 1);
    out = lteTurboEncode(d);
    obs = [out(K+1:K+4); out(D+K+1:D+K+4); out(2*D+K+1:2*D+K+4)];  % [S_tail; P1_tail; P2_tail]

    % my termination (enc1)
    s0=0;s1=0;s2=0; for k=0:K-1, dd=d(k+1); fb=bitxor(bitxor(dd,s1),s2); s2=s1;s1=s0;s0=fb; end
    x1=zeros(1,3);z1=zeros(1,3); for t=1:3, f=bitxor(s1,s2); z=bitxor(s0,s2); x1(t)=f; z1(t)=z; s2=s1;s1=s0;s0=0; end
    cp=zeros(1,K); for i=0:K-1, cp(i+1)=d(mod(f1*i+f2*i*i,K)+1); end
    s0=0;s1=0;s2=0; for k=0:K-1, dd=cp(k+1); fb=bitxor(bitxor(dd,s1),s2); s2=s1;s1=s0;s0=fb; end
    x2=zeros(1,3);z2=zeros(1,3); for t=1:3, f=bitxor(s1,s2); z=bitxor(s0,s2); x2(t)=f; z2(t)=z; s2=s1;s1=s0;s0=0; end

    src = [src; x1 z1 x2 z2];      % 12 source bits (order: x1[0..2], z1[0..2], x2[0..2], z2[0..2])
    tgt = [tgt; obs(:)'];          % 12 target bits (order: S[0..3], P1[0..3], P2[0..3])
  end
  % for each target position, find source positions that match across all trials
  names = {'x1_0','x1_1','x1_2','z1_0','z1_1','z1_2','x2_0','x2_1','x2_2','z2_0','z2_1','z2_2'};
  tnames = {'S0','S1','S2','S3','P10','P11','P12','P13','P20','P21','P22','P23'};
  for t = 1:12
    cand = [];
    for s = 1:12
      if all(src(:, s) == tgt(:, t)), cand = [cand s]; end
    end
    fprintf('%s <- %s\n', tnames{t}, strjoin(names(cand), ','));
  end
end
