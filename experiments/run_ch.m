% run_ch.m -- кривые FER для сценариев C2-C4 (п.5)
diary('run_ch.log'); diary on;
fprintf('СТАРТ run_ch %s\n', datestr(now));
t0 = tic;

S = {};
S{1} = struct('tag','C2',  'type','impulsive', 'prm',struct('p',0.20,'T',10,'burst',1), ...
              'EbN0', 1:1:6);
S{2} = struct('tag','C2b', 'type','impulsive', 'prm',struct('p',0.20,'T',10,'burst',4), ...
              'EbN0', 1:1:6);
S{3} = struct('tag','C3',  'type','nbi',       'prm',struct('JSR',-9), ...
              'EbN0', 3:1:7);
S{4} = struct('tag','C4',  'type','watterson', 'prm',struct('fd',1.0,'tau',0.002,'Ts',1/93.75), ...
              'EbN0', 10:2:20);
S{5} = struct('tag','C4b', 'type','watterson', 'prm',struct('fd',0.5,'tau',0.001,'Ts',1/93.75), ...
              'EbN0', 10:2:18);

for i = 1:numel(S)
    s = S{i};
    fprintf('\n### %s (%s) ###\n', s.tag, s.type);
    cfg = struct();
    cfg.ch   = struct('type', s.type, 'prm', s.prm);
    cfg.EbN0 = s.EbN0;
    cfg.decs = {'bdd','chase3','lam3','lam4'};
    cfg.minFrames = 400; cfg.maxFrames = 600; cfg.targetErr = 60;
    cfg.seed = 20 + i;
    cfg.out  = sprintf('results_ch_%s.mat', s.tag);
    cfg.tag  = s.tag;
    r = rs_eval(cfg); %#ok<NASGU>
    fprintf('  сохранено: %s (%.1f мин от старта)\n', cfg.out, toc(t0)/60);
end
fprintf('ГОТОВО за %.1f мин\n', toc(t0)/60);
diary off;
