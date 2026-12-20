function run_mm(mode)
%RUN_MM Mismatch robustness of the learned MAS gate (energy gate).
%
%   run_mm()      -- all phases
%   run_mm('BC')  -- only the phases listed in the string (e.g. 'BC', 'D')
%
%   Phase 0 : detection quality of the gate (P_d, P_fa) vs channel mismatch,
%             no decoding at all -- cheap and explanatory.
%   Phase A : RS(31,15), the gate trained on C2 (p=0.20, T=10, burst=1,
%             eps=1.15, gamma=4, mfl=0) transferred to mismatched channels.
%   Phase B : RS(31,15), oracle retrain on two mismatched channels
%             (upper bound: how much is lost by NOT retraining).
%   Phase C : RS(31,19), transfer check on two mismatched channels.
%   Phase D : RS(31,15), threshold transfer eps = 1.15 -> 1.60
%             (fix for the interference-free mismatch found in phase A).
%
%   All decoders see the same channel realizations (common random numbers),
%   so every comparison is paired.

if nargin < 1 || isempty(mode), mode = '0ABCDE'; end
mode = upper(mode);
if strcmp(mode,'ALL'), mode = '0ABCDE'; end

want = @(ch) any(mode == ch);

diary('run_mm.log'); diary on;
fprintf('START run_mm(%s) %s\n', mode, datestr(now));
t0 = tic;

if want('0')
    p0 = phase0();
    save('results_mm_gate.mat','p0');
    fprintf('[phase0 done, %.1f min]\n', toc(t0)/60);
end

if want('A')
    A = phaseA();
    save('results_mm_A.mat','A');
    fprintf('[phaseA done, %.1f min]\n', toc(t0)/60);
end

if want('B')
    B = phaseB();
    save('results_mm_B.mat','B');
    fprintf('[phaseB done, %.1f min]\n', toc(t0)/60);
end

if want('C')
    C = phaseC();
    save('results_mm_C.mat','C');
    fprintf('[phaseC done, %.1f min]\n', toc(t0)/60);
end

if want('D')
    D = phaseD();
    save('results_mm_D.mat','D');
    fprintf('[phaseD done, %.1f min]\n', toc(t0)/60);
end

if want('E')
    E = phaseE();
    save('results_mm_E.mat','E');
    fprintf('[phaseE done, %.1f min]\n', toc(t0)/60);
end

fprintf('DONE run_mm(%s) %.1f min\n', mode, toc(t0)/60);
diary off;
end

% =====================================================================
%  PHASE 0 -- gate detection quality, no decoding
% =====================================================================
function S = phase0()
q = 32; n = 31; k = 15; N = 1500; kg = 6;
ETH = [1.15 1.35 1.60 1.85];
conds = mm_conds15();

S = struct('tag',{},'p',{},'T',{},'burst',{},'EbN0',{}, ...
           'ethr',{},'pd',{},'pfa',{},'gf',{},'perr',{});
fprintf('\n===== PHASE 0: gate detection quality (n=%d, N=%d frames) =====\n', n, N);
fprintf('%-8s %5s %5s %5s %6s | %s\n', 'channel','p','T','burst','EbN0', ...
        '  ethr :   Pd     Pfa    gated  (Pd+Pfa-1)');

for ic = 1:numel(conds)
    c = conds{ic};
    aw = strcmp(c.type,'awgn');
    if aw
        p = 0; T = 0; Lb = 1;
    else
        prm = c.prm; p = prm.p; T = prm.T; Lb = prm.burst;
    end
    EbN0 = c.EbN0(round(numel(c.EbN0)/2));
    EsN0 = 10^(EbN0/10)*log2(q)*(k/n);

    rng(7000 + ic);
    hit = burstmask(N, n, p, Lb);
    tx  = randi(q, N, n) - 1;
    sm  = zeros(N, n, q);
    sm(sub2ind([N n q], repmat((1:N)',1,n), repmat(1:n,N,1), tx+1)) = 1;
    sg2 = 1/(1 + p*T);
    v2  = sg2*(1 + T*hit);
    nz  = sqrt(v2/2).*(randn(N,n,q) + 1i*randn(N,n,q));
    r2  = abs(sqrt(EsN0)*sm + nz).^2;

    % normalized symbol energy exactly as in rs_feats
    Sf = sum(sum(r2,3),2);
    Ei = n*squeeze(sum(r2,3))./Sf;

    for ith = 1:numel(ETH)
        g = 1./(1 + exp(kg*(Ei - ETH(ith))));
        cl = g < 0.5;
        pd  = mean(cl(hit));
        pfa = mean(cl(~hit));
        gf  = mean(cl(:));
        S(end+1) = struct('tag',c.tag,'p',p,'T',T,'burst',Lb,'EbN0',EbN0, ...
                          'ethr',ETH(ith),'pd',pd,'pfa',pfa,'gf',gf, ...
                          'perr',pd + pfa - 1); %#ok<AGROW>
        fprintf('%-8s %5.2f %5.1f %5d %6.2f | %5.2f : %6.3f  %6.3f  %6.3f   %+6.3f\n', ...
                c.tag, p, T, Lb, EbN0, ETH(ith), pd, pfa, gf, pd+pfa-1);
    end
end
end

% =====================================================================
%  PHASE A -- RS(31,15): transfer of the C2-trained gate
% =====================================================================
function A = phaseA()
conds = mm_conds15();
th = mkth(4, 1.15, 0, 4);        % learned on C2 (p=.20, T=10, burst=1)

A = struct('tag',{},'EbN0',{},'fer_bdd',{},'fer_chase',{},'fer_lam4',{}, ...
           'fer_gate',{},'errs',{},'frames',{},'gate',{},'ms',{}, ...
           'gain_gate',{},'gain_vs_chase',{});
fprintf('\n===== PHASE A: RS(31,15), gate trained on C2 -> mismatched channels =====\n');
fprintf('%-8s %6s | %7s %7s %7s %7s | %6s %5s %6s\n', ...
        'channel','Eb/N0','BDD','Chase3','lam4','gate','gf','ms','errs');

for ic = 1:numel(conds)
    c = conds{ic};
    fprintf('\n--- A/%s : %s ---\n', c.tag, mat2str(c.EbN0));
    r = rs_eval(struct('ch',struct('type',c.type,'prm',c.prm), ...
        'EbN0',c.EbN0,'n',31,'k',15,'q',32, ...
        'decs',{{'bdd','chase3','lam4','gC2'}}, ...
        'minFrames',400,'maxFrames',400,'targetErr',1e9, ...
        'seed',300+ic,'tag',c.tag,'quiet',true, ...
        'thmap',struct('gC2',th), ...
        'out',sprintf('results_mm_A_%s.mat', c.tag)));

    fadj = @(x,nn) max(x, 0.5./max(nn,1));
    f4 = fadj(r.lam4.fer, r.lam4.frames);
    fg = fadj(r.gC2.fer,  r.gC2.frames);
    fc = fadj(r.chase3.fer, r.chase3.frames);

    [g4, ok4] = gain_at(fg, r.EbN0, f4, 0.10);
    [gc, okc] = gain_at(fg, r.EbN0, fc, 0.10);

    for j = 1:numel(r.EbN0)
        fprintf('%-8s %6.2f | %7.4f %7.4f %7.4f %7.4f | %6.2f %5.0f %6d\n', ...
            c.tag, r.EbN0(j), r.bdd.fer(j), r.chase3.fer(j), r.lam4.fer(j), ...
            r.gC2.fer(j), r.gC2.gate(j), r.gC2.ms(j), r.gC2.errs(j));
    end
    % anchor row: the scanned SNR where ungated KV is closest to FER = 0.1
    [~, ia] = min(abs(r.lam4.fer - 0.10));
    fprintf('   ANCHOR %.2f dB (lam4=%.4f): bdd=%.4f chase=%.4f lam4=%.4f gate=%.4f  ratio lam4/gate=%.1f\n', ...
        r.EbN0(ia), r.lam4.fer(ia), r.bdd.fer(ia), r.chase3.fer(ia), ...
        r.lam4.fer(ia), r.gC2.fer(ia), r.lam4.fer(ia)/max(r.gC2.fer(ia),1/400));

    if ok4, fprintf('   gain gate vs lam4 at FER=0.1 : %+.2f dB\n', g4);
    else,   fprintf('   gain gate vs lam4 at FER=0.1 : not bracketed (gate below target over scan)\n'); end
    if okc, fprintf('   gain gate vs Chase3 at FER=0.1 : %+.2f dB\n', gc);
    else,   fprintf('   gain gate vs Chase3 at FER=0.1 : not bracketed\n'); end

    A(end+1) = struct('tag',c.tag,'EbN0',r.EbN0, ...
        'fer_bdd',r.bdd.fer,'fer_chase',r.chase3.fer,'fer_lam4',r.lam4.fer, ...
        'fer_gate',r.gC2.fer,'errs',r.gC2.errs,'frames',r.gC2.frames, ...
        'gate',r.gC2.gate,'ms',r.gC2.ms, ...
        'gain_gate',g4,'gain_vs_chase',gc); %#ok<AGROW>
end
end

% =====================================================================
%  PHASE B -- RS(31,15): oracle retrain on mismatched channels
% =====================================================================
function B = phaseB()
tg = mm_retrain_targets();
GAM  = [4 6];
ETHR = [1.15 1.35];
MFL  = [0 1];
NF = 120; NV = 300;

B = struct('tag',{},'EbN0',{},'grid',{},'fer',{},'cost',{},'best',{},'val',{});
fprintf('\n===== PHASE B: RS(31,15), oracle retrain (bound on mismatch loss) =====\n');

for it = 1:numel(tg)
    c = tg{it};
    fprintf('\n--- B/%s at %.2f dB ---\n', c.tag, c.EbN0);

    thmap = struct(); names = {}; grid = [];
    for g = GAM
        for e = ETHR
            for mf = MFL
                kk = numel(names) + 1;
                nm = sprintf('q%d', kk);
                names{end+1} = nm; %#ok<AGROW>
                thmap.(nm) = mkth(g, e, mf, 4);
                grid(end+1,:) = [g e mf]; %#ok<AGROW>
            end
        end
    end

    rg = rs_eval(struct('ch',struct('type',c.type,'prm',c.prm), ...
        'EbN0',c.EbN0,'n',31,'k',15,'q',32, ...
        'decs',{[{'lam4'} names]}, ...
        'minFrames',NF,'maxFrames',NF,'targetErr',1e9, ...
        'seed',400+it,'tag',c.tag,'quiet',true,'thmap',thmap));

    fer = zeros(numel(names),1); cost = zeros(numel(names),1);
    for kk = 1:numel(names)
        fer(kk)  = rg.(names{kk}).fer(1);
        cost(kk) = rg.(names{kk}).cost(1);
        fprintf('   g=%g eps=%.2f mfl=%d : FER=%.4f cost=%5.0f\n', ...
            grid(kk,1), grid(kk,2), grid(kk,3), fer(kk), cost(kk));
    end
    [fbest, ib] = min(fer);
    % tie-break by cost among configurations that reach the best FER exactly
    cand = find(fer == fbest);
    [~, ic2] = min(cost(cand));
    ib = cand(ic2);
    fprintf('   BEST: g=%g eps=%.2f mfl=%d (FER=%.4f)\n', ...
        grid(ib,1), grid(ib,2), grid(ib,3), fer(ib));
    thOr = mkth(grid(ib,1), grid(ib,2), grid(ib,3), 4);

    rv = rs_eval(struct('ch',struct('type',c.type,'prm',c.prm), ...
        'EbN0',c.EbN0,'n',31,'k',15,'q',32, ...
        'decs',{{'bdd','chase3','lam4','gC2','gOr'}}, ...
        'minFrames',NV,'maxFrames',NV,'targetErr',1e9, ...
        'seed',500+it,'tag',c.tag,'quiet',true, ...
        'thmap',struct('gC2',mkth(4,1.15,0,4),'gOr',thOr), ...
        'out',sprintf('results_mm_B_%s.mat', c.tag)));
    fprintf('   validation (%d frames): bdd=%.4f chase=%.4f lam4=%.4f gC2=%.4f gOr=%.4f\n', ...
        NV, rv.bdd.fer(1), rv.chase3.fer(1), rv.lam4.fer(1), rv.gC2.fer(1), rv.gOr.fer(1));
    fprintf('   ms: bdd=%.1f chase=%.1f lam4=%.1f gC2=%.1f gOr=%.1f  gate gC2=%.2f gOr=%.2f\n', ...
        rv.bdd.ms(1), rv.chase3.ms(1), rv.lam4.ms(1), rv.gC2.ms(1), rv.gOr.ms(1), ...
        rv.gC2.gate(1), rv.gOr.gate(1));

    B(end+1) = struct('tag',c.tag,'EbN0',c.EbN0,'grid',grid, ...
        'fer',fer,'cost',cost,'best',grid(ib,:),'val',rv); %#ok<AGROW>
end
end

% =====================================================================
%  PHASE C -- RS(31,19): transfer check
% =====================================================================
function C = phaseC()
q = 32; n = 31; k = 19;
th = mkth(4, 1.15, 0, 4);        % learned on C2 for RS(31,19)
NF = 300;

conds = { ...
 struct('tag','C2mat19','prm',struct('p',0.20,'T',10,'burst',1),'EbN0',[2.0 2.5 3.0]), ...
 struct('tag','p030-19','prm',struct('p',0.30,'T',10,'burst',1),'EbN0',[3.0 3.5 4.0]), ...
 struct('tag','b4-19',  'prm',struct('p',0.20,'T',10,'burst',4),'EbN0',[5.0 5.5 6.0]) ...
};

C = struct('tag',{},'EbN0',{},'fer_bdd',{},'fer_chase',{},'fer_lam4',{}, ...
           'fer_gate',{},'errs',{},'gate',{},'ms',{},'gain_gate',{});
fprintf('\n===== PHASE C: RS(31,19), gate trained on C2 -> mismatched channels =====\n');

for ic = 1:numel(conds)
    c = conds{ic};
    fprintf('\n--- C/%s : %s ---\n', c.tag, mat2str(c.EbN0));
    r = rs_eval(struct('ch',struct('type','impulsive','prm',c.prm), ...
        'EbN0',c.EbN0,'n',n,'k',k,'q',q, ...
        'decs',{{'bdd','chase3','lam4','gC2'}}, ...
        'minFrames',NF,'maxFrames',NF,'targetErr',1e9, ...
        'seed',600+ic,'tag',c.tag,'quiet',true, ...
        'thmap',struct('gC2',th), ...
        'out',sprintf('results_mm_C_%s.mat', c.tag)));

    fadj = @(x,nn) max(x, 0.5./max(nn,1));
    [g4, ok4] = gain_at(fadj(r.gC2.fer,r.gC2.frames), r.EbN0, ...
                        fadj(r.lam4.fer,r.lam4.frames), 0.10);
    for j = 1:numel(r.EbN0)
        fprintf('%-9s %6.2f | %7.4f %7.4f %7.4f %7.4f | %6.2f %5.0f %6d\n', ...
            c.tag, r.EbN0(j), r.bdd.fer(j), r.chase3.fer(j), r.lam4.fer(j), ...
            r.gC2.fer(j), r.gC2.gate(j), r.gC2.ms(j), r.gC2.errs(j));
    end
    if ok4, fprintf('   gain gate vs lam4 at FER=0.1 : %+.2f dB\n', g4);
    else,   fprintf('   gain gate vs lam4 at FER=0.1 : not bracketed\n'); end

    C(end+1) = struct('tag',c.tag,'EbN0',r.EbN0, ...
        'fer_bdd',r.bdd.fer,'fer_chase',r.chase3.fer,'fer_lam4',r.lam4.fer, ...
        'fer_gate',r.gC2.fer,'errs',r.gC2.errs,'gate',r.gC2.gate, ...
        'ms',r.gC2.ms,'gain_gate',g4); %#ok<AGROW>
end
end

% =====================================================================
%  PHASE D -- threshold transfer: eps = 1.15 -> 1.60
% =====================================================================
function D = phaseD()
n = 31; k = 15; q = 32; NF = 300;

conds = { ...
 struct('tag','awgn','type','awgn','prm',struct(),'EbN0',[4.0 4.5]), ...
 struct('tag','C2mat','type','impulsive', ...
        'prm',struct('p',0.20,'T',10,'burst',1),'EbN0',[2.0 2.5]) ...
};

D = struct('tag',{},'EbN0',{},'fer_lam4',{},'fer_e115',{},'fer_e160',{}, ...
           'gate_e115',{},'gate_e160',{},'ms_e115',{},'ms_e160',{});
fprintf('\n===== PHASE D: RS(31,15), threshold transfer eps=1.15 vs eps=1.60 =====\n');
fprintf('%-8s %6s | %7s %7s %7s | %6s %6s | %5s %5s\n', ...
        'channel','Eb/N0','lam4','eps1.15','eps1.60','gf1.15','gf1.60','ms1','ms2');

for ic = 1:numel(conds)
    c = conds{ic};
    thmap = struct('gA',mkth(4,1.15,0,4), 'gB',mkth(4,1.60,0,4));
    r = rs_eval(struct('ch',struct('type',c.type,'prm',c.prm), ...
        'EbN0',c.EbN0,'n',n,'k',k,'q',q, ...
        'decs',{{'bdd','chase3','lam4','gA','gB'}}, ...
        'minFrames',NF,'maxFrames',NF,'targetErr',1e9, ...
        'seed',800+ic,'tag',c.tag,'quiet',true, ...
        'thmap',thmap,'out',sprintf('results_mm_D_%s.mat', c.tag)));
    for j = 1:numel(r.EbN0)
        fprintf('%-8s %6.2f | %7.4f %7.4f %7.4f | %6.2f %6.2f | %5.0f %5.0f\n', ...
            c.tag, r.EbN0(j), r.lam4.fer(j), r.gA.fer(j), r.gB.fer(j), ...
            r.gA.gate(j), r.gB.gate(j), r.gA.ms(j), r.gB.ms(j));
    end
    D(end+1) = struct('tag',c.tag,'EbN0',r.EbN0,'fer_lam4',r.lam4.fer, ...
        'fer_e115',r.gA.fer,'fer_e160',r.gB.fer, ...
        'gate_e115',r.gA.gate,'gate_e160',r.gB.gate, ...
        'ms_e115',r.gA.ms,'ms_e160',r.gB.ms); %#ok<AGROW>
end
end

% =====================================================================
%  PHASE E -- range completion (anchor rows near ungated FER = 0.1)
% =====================================================================
function E = phaseE()
NF15 = 400; NF19 = 300;
conds = { ...
 struct('tag','T05','prm',struct('p',0.20,'T',5,'burst',1), ...
        'EbN0',[2.5 3.0],'n',31,'k',15,'q',32,'NF',NF15,'seed',900), ...
 struct('tag','T15','prm',struct('p',0.20,'T',15,'burst',1), ...
        'EbN0',[1.5 2.0],'n',31,'k',15,'q',32,'NF',NF15,'seed',910), ...
 struct('tag','p030-19','prm',struct('p',0.30,'T',10,'burst',1), ...
        'EbN0',[4.5 5.0],'n',31,'k',19,'q',32,'NF',NF19,'seed',920), ...
 struct('tag','b4-19','prm',struct('p',0.20,'T',10,'burst',4), ...
        'EbN0',[6.5],'n',31,'k',19,'q',32,'NF',NF19,'seed',930) ...
};
th = mkth(4,1.15,0,4);

E = struct('tag',{},'k',{},'EbN0',{},'fer_bdd',{},'fer_chase',{}, ...
           'fer_lam4',{},'fer_gate',{},'errs',{},'gate',{},'ms',{});
fprintf('\n===== PHASE E: range completion =====\n');
fprintf('%-9s %2s %6s | %7s %7s %7s %7s | %6s %5s\n', ...
        'channel','k','Eb/N0','BDD','Chase3','lam4','gate','gf','ms');

for ic = 1:numel(conds)
    c = conds{ic};
    r = rs_eval(struct('ch',struct('type','impulsive','prm',c.prm), ...
        'EbN0',c.EbN0,'n',31,'k',c.k,'q',32, ...
        'decs',{{'bdd','chase3','lam4','gC2'}}, ...
        'minFrames',c.NF,'maxFrames',c.NF,'targetErr',1e9, ...
        'seed',c.seed,'tag',c.tag,'quiet',true, ...
        'thmap',struct('gC2',th), ...
        'out',sprintf('results_mm_E_%s.mat', c.tag)));
    for j = 1:numel(r.EbN0)
        fprintf('%-9s %2d %6.2f | %7.4f %7.4f %7.4f %7.4f | %6.2f %5.0f\n', ...
            c.tag, c.k, r.EbN0(j), r.bdd.fer(j), r.chase3.fer(j), ...
            r.lam4.fer(j), r.gC2.fer(j), r.gC2.gate(j), r.gC2.ms(j));
    end
    E(end+1) = struct('tag',c.tag,'k',c.k,'EbN0',r.EbN0, ...
        'fer_bdd',r.bdd.fer,'fer_chase',r.chase3.fer,'fer_lam4',r.lam4.fer, ...
        'fer_gate',r.gC2.fer,'errs',r.gC2.errs,'gate',r.gC2.gate, ...
        'ms',r.gC2.ms); %#ok<AGROW>
end
end

% =====================================================================
%  helpers
% =====================================================================
function c = mm_conds15()
% RS(31,15). C2 = p=0.20, T=10, burst=1 is the TRAINING channel.
c = { ...
 struct('tag','C2mat','type','impulsive', ...
        'prm',struct('p',0.20,'T',10,'burst',1),'EbN0',[2.0 2.5 3.0]), ...
 struct('tag','p010','type','impulsive', ...
        'prm',struct('p',0.10,'T',10,'burst',1),'EbN0',[1.0 1.5 2.0]), ...
 struct('tag','p030','type','impulsive', ...
        'prm',struct('p',0.30,'T',10,'burst',1),'EbN0',[2.5 3.0 3.5]), ...
 struct('tag','T05','type','impulsive', ...
        'prm',struct('p',0.20,'T',5,'burst',1),'EbN0',[1.0 1.5 2.0]), ...
 struct('tag','T15','type','impulsive', ...
        'prm',struct('p',0.20,'T',15,'burst',1),'EbN0',[2.5 3.0 3.5]), ...
 struct('tag','b4','type','impulsive', ...
        'prm',struct('p',0.20,'T',10,'burst',4),'EbN0',[4.0 4.5 5.0]), ...
 struct('tag','awgn','type','awgn', ...
        'prm',struct(),'EbN0',[3.5 4.0 4.5]) ...
};
end

function c = mm_retrain_targets()
c = { ...
 struct('tag','p030','type','impulsive', ...
        'prm',struct('p',0.30,'T',10,'burst',1),'EbN0',3.0), ...
 struct('tag','b4','type','impulsive', ...
        'prm',struct('p',0.20,'T',10,'burst',4),'EbN0',5.0) ...
};
end

function th = mkth(g, ethr, mfl, mmax)
ly = struct('alpha',0,'gamma',g,'beta',0,'mmax',mmax);
th = struct('mu',0.7,'Ts',1.0,'kappa',1,'costMax',5000, ...
            'layers',ly,'ethr',ethr,'mfl',mfl,'kg',6);
end

function [gdb, ok] = gain_at(fer_a, e, fer_b, target)
% SNR (dB) at which decoder A reaches the same FER as decoder B at `target`,
% by log-linear interpolation. Positive => A needs less power.
gdb = NaN; ok = false;
fa = fer_a(:)'; fb = fer_b(:)'; e = e(:)';
if numel(e) < 2, return; end
for i = 1:numel(e)-1
    a1 = fa(i); a2 = fa(i+1); b1 = fb(i); b2 = fb(i+1);
    if (b1-target)*(b2-target) > 0 || b1 == b2, continue; end
    t  = (log10(target) - log10(b1)) / (log10(b2) - log10(b1));
    eb = e(i) + t*(e(i+1)-e(i));
    [ea, oka] = sol_at(fa, e, target);
    if oka, gdb = eb - ea; ok = true; return; end
end
end

function [x, ok] = sol_at(f, e, target)
x = NaN; ok = false;
for i = 1:numel(e)-1
    if (f(i)-target)*(f(i+1)-target) > 0 || f(i) == f(i+1), continue; end
    t = (log10(target) - log10(max(f(i),1e-6))) / ...
        (log10(max(f(i+1),1e-6)) - log10(max(f(i),1e-6)));
    x = e(i) + t*(e(i+1)-e(i)); ok = true; return;
end
end

function hit = burstmask(N, n, p, L)
% identical to the mask used in rs_channels (Gilbert-Elliott when L > 1)
if L <= 1
    hit = rand(N,n) < p;
    return;
end
pon = min(max(p,1e-4), 1-1e-4);
a = 1/max(L,1);
b = pon/(1-pon)*a;
hit = false(N,n);
st = rand(N,1) < pon;
for t = 1:n
    if t > 1
        u  = rand(N,1);
        st = (st & (u >= a)) | (~st & (u < b));
    end
    hit(:,t) = st;
end
end
