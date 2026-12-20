function run_fx19()
% run_fx19.m -- сопоставление при равной средней сложности для RS(31,19)
diary('run_fx19.log'); diary on;
fprintf('START run_fx19 %s\n', datestr(now));
t0 = tic;

mkly = @(g) struct('alpha',0,'gamma',g,'beta',0,'mmax',4);
base = struct('mu',0.7,'Ts',1.0,'kappa',1,'costMax',5000);
thm = struct();
thm.ufA = base; thm.ufA.layers = [mkly(2) mkly(2)];
thm.ufB = base; thm.ufB.layers = [mkly(3) mkly(3)];
thm.ufC = base; thm.ufC.layers = [mkly(2) mkly(2) mkly(2)];
thm.ufD = base; thm.ufD.layers = [mkly(4) mkly(2)];

P = {};
P{1} = struct('tag','G1','type','awgn','prm',struct(), 'E',4.00,'nf',400);
P{2} = struct('tag','G2','type','impulsive', ...
              'prm',struct('p',0.20,'T',10,'burst',4), 'E',5.00,'nf',400);

decs = {'bdd','lcc2','lcc3','lcc4','lcc5','lam2','lam3','lam4','ufA','ufB','ufC','ufD'};

for i = 1:numel(P)
    p = P{i};
    fprintf('\n### %s (%s) Eb/N0=%.2f dB, %d кадров, RS(31,19) ###\n', ...
            p.tag, p.type, p.E, p.nf);
    cfg = struct();
    cfg.n = 31; cfg.k = 19; cfg.q = 32;
    cfg.ch   = struct('type', p.type, 'prm', p.prm);
    cfg.EbN0 = p.E;
    cfg.decs = decs;
    cfg.minFrames = p.nf; cfg.maxFrames = p.nf; cfg.targetErr = 1e9;
    cfg.seed = 400 + i;
    cfg.thmap = thm;
    cfg.tag  = p.tag;
    cfg.out  = sprintf('results_fx19_%s.mat', p.tag);
    cfg.quiet = true;
    r = rs_eval(cfg); %#ok<NASGU>
    fprintf('  %-5s %-8s %-8s %-8s %-8s %s\n', 'dec','FER','errs','ms','cost','layers');
    for j = 1:numel(decs)
        d = decs{j};
        fprintf('  %-5s %-8.4f %-8d %-8.1f %-8.1f %.1f\n', d, ...
            r.(d).fer, r.(d).errs, r.(d).ms, r.(d).cost, r.(d).layers);
    end
    fprintf('  (%.1f min)\n', toc(t0)/60);
end
fprintf('DONE run_fx19 %.1f min\n', toc(t0)/60);
diary off;
