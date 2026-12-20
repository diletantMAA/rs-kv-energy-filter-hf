function run_gate2()
% run_gate2.m -- окупается ли ИТЕРАТИВНОСТЬ при канально-зависимом правиле
%                (слой = итерация ASD; гейт наследуется всеми слоями)
diary('run_gate2.log'); diary on;
fprintf('СТАРТ run_gate2 %s\n', datestr(now));
t0 = tic;
mk = @(g) struct('alpha',0,'gamma',g,'beta',0,'mmax',4);
base = struct('mu',0.7,'Ts',1.0,'kappa',1,'costMax',5000,'ethr',1.35,'mfl',0,'kg',6);
thm = struct();
thm.g1  = base; thm.g1.layers  = mk(4);                 % один слой с гейтом
thm.g2  = base; thm.g2.layers  = [mk(4) mk(4)];         % два слоя
thm.g3  = base; thm.g3.layers  = [mk(4) mk(4) mk(4)];   % три слоя
thm.g2b = base; thm.g2b.layers = [mk(4) mk(2)];         % спад бюджета

P = {};
P{1} = struct('tag','G1','type','impulsive','prm',struct('p',0.20,'T',10,'burst',1), 'E',2.0);
P{2} = struct('tag','G2','type','impulsive','prm',struct('p',0.20,'T',10,'burst',4), 'E',[4 5 6]);

for i = 1:numel(P)
    p = P{i};
    fprintf('\n### %s, Eb/N0=%s, 300 кадров ###\n', p.tag, mat2str(p.E));
    r = rs_eval(struct('ch',struct('type',p.type,'prm',p.prm),'EbN0',p.E, ...
        'decs',{{'bdd','lam4','g1','g2','g3','g2b'}}, ...
        'minFrames',300,'maxFrames',300,'targetErr',1e9,'seed',71, ...
        'tag',p.tag,'quiet',true,'thmap',thm, ...
        'out',sprintf('results_gate2_%s.mat',p.tag)));
    dcs = {'bdd','lam4','g1','g2','g3','g2b'};
    fprintf('  %-5s', 'дБ');
    for k=1:numel(dcs), fprintf(' %-9s', dcs{k}); end
    fprintf('\n');
    for j = 1:numel(r.EbN0)
        fprintf('  %-5.1f', r.EbN0(j));
        for k=1:numel(dcs), fprintf(' %-9.4f', r.(dcs{k}).fer(j)); end
        fprintf('\n');
    end
    fprintf('  мс: ');
    for k=1:numel(dcs), fprintf('%s=%.0f ', dcs{k}, mean(r.(dcs{k}).ms,'omitnan')); end
    fprintf('\n  слоёв g2=%.2f g3=%.2f\n', mean(r.g2.layers,'omitnan'), mean(r.g3.layers,'omitnan'));
    fprintf('  (%.1f мин от старта)\n', toc(t0)/60);
end
fprintf('\nГОТОВО за %.1f мин\n', toc(t0)/60);
diary off;
end
