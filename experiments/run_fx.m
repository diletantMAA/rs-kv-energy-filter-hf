% run_fx.m -- сопоставление LCC / КВ / итеративного ASD при ФИКСИРОВАННОЙ
%             СРЕДНЕЙ СЛОЖНОСТИ (разд. 5.9 статьи)
%
% Мера сложности - среднее время декодирования кадра на одной и той же
% машине в одном и том же интерпретаторе (все реализации - MATLAB), плюс
% алгебраическая стоимость интерполяции sum m(m+1)/2 для семейств КВ/ASD.
% Точки выбраны так, чтобы у сильнейших декодеров FER был измерим (>=3%).
diary('run_fx.log'); diary on;
fprintf('СТАРТ run_fx %s\n', datestr(now));
t0 = tic;

mkly = @(g) struct('alpha',0,'gamma',g,'beta',0,'mmax',4);
base = struct('mu',0.7,'Ts',1.0,'kappa',1,'costMax',5000);
thm = struct();
thm.ufA = base; thm.ufA.layers = [mkly(2) mkly(2)];            % 2 слоя x lam=2
thm.ufB = base; thm.ufB.layers = [mkly(3) mkly(3)];            % 2 слоя x lam=3
thm.ufC = base; thm.ufC.layers = [mkly(2) mkly(2) mkly(2)];    % 3 слоя x lam=2
thm.ufD = base; thm.ufD.layers = [mkly(4) mkly(2)];            % lam=4, затем lam=2

P = {};
P{1} = struct('tag','F1','type','awgn','prm',struct(), ...
              'E',4.00,'nf',400);
P{2} = struct('tag','F2','type','impulsive', ...
              'prm',struct('p',0.20,'T',10,'burst',4), 'E',6.00,'nf',400);
P{3} = struct('tag','F3','type','nbi', ...
              'prm',struct('JSR',-9), 'E',4.00,'nf',400);
P{4} = struct('tag','F4','type','watterson', ...
              'prm',struct('fd',1.0,'tau',0.002,'Ts',1/93.75), 'E',12.0,'nf',300);

decs = {'bdd','lcc2','lcc3','lcc4','lcc5', ...
        'lam2','lam3','lam4','lam6', 'ufA','ufB','ufC','ufD'};

for i = 1:numel(P)
    p = P{i};
    fprintf('\n### %s (%s) Eb/N0=%.2f дБ, %d кадров ###\n', ...
            p.tag, p.type, p.E, p.nf);
    cfg = struct();
    cfg.ch   = struct('type', p.type, 'prm', p.prm);
    cfg.EbN0 = p.E;
    cfg.decs = decs;
    cfg.minFrames = p.nf; cfg.maxFrames = p.nf; cfg.targetErr = 1e9;
    cfg.seed = 300 + i;
    cfg.thmap = thm;
    cfg.tag  = p.tag;
    cfg.out  = sprintf('results_fx_%s.mat', p.tag);
    cfg.quiet = true;
    r = rs_eval(cfg);
    fprintf('  %-5s %-8s %-8s %-8s %-7s %s\n', ...
            'дек','FER','ошибок','мс','стоим','слоёв');
    for k = 1:numel(decs)
        d = decs{k};
        fprintf('  %-5s %-8.4f %-8d %-8.1f %-7.1f %.1f\n', d, ...
            r.(d).fer, r.(d).errs, r.(d).ms, r.(d).cost, r.(d).layers);
    end
    fprintf('  (%.1f мин от старта)\n', toc(t0)/60);
end
fprintf('\nГОТОВО за %.1f мин\n', toc(t0)/60);
diary off;
