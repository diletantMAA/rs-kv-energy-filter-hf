% run_hi.m -- статистика высокого объёма в канале АБГШ (п.4)
diary('run_hi.log'); diary on;
fprintf('СТАРТ run_hi %s\n', datestr(now));
t0 = tic;

cfg = struct();
cfg.ch = struct('type','awgn','prm',struct());
cfg.EbN0 = 4.00:0.25:5.00;
cfg.decs = {'bdd','chase3','lam3','lam4'};
cfg.minFrames = 600;
cfg.maxFrames = 2500;
cfg.targetErr = 100;
cfg.seed = 11;
cfg.out = 'results_hi.mat';
cfg.tag = 'HI';

res = rs_eval(cfg); %#ok<NASGU>
fprintf('ГОТОВО за %.1f мин\n', toc(t0)/60);
diary off;
