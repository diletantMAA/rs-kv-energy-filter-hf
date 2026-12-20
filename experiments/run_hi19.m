function run_hi19()
% run_hi19.m -- высокостатистические кривые АБГШ для RS(31,19)/GF(32), M=32
diary('run_hi19.log'); diary on;
fprintf('START run_hi19 %s\n', datestr(now));
t0 = tic;

cfg = struct();
cfg.n = 31; cfg.k = 19; cfg.q = 32;
cfg.ch = struct('type','awgn','prm',struct());
cfg.EbN0 = 3.50:0.25:4.50;
cfg.decs = {'bdd','chase3','lam3','lam4'};
cfg.minFrames = 500;
cfg.maxFrames = 2000;
cfg.targetErr = 80;
cfg.seed = 71;
cfg.out = 'results_hi19.mat';
cfg.tag = 'HI19';

res = rs_eval(cfg); %#ok<NASGU>
for dn = cfg.decs
    d = res.(dn{1});
    fprintf('%-7s FER %s\n', dn{1}, mat2str(d.fer,4));
    fprintf('        ms  %s  cost %s\n', mat2str(round(d.ms)), mat2str(round(d.cost,1)));
end
save('results_hi19.mat','res');
fprintf('DONE run_hi19 %.1f min\n', toc(t0)/60);
diary off;
