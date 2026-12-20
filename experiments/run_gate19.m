function run_gate19()
% run_gate19.m -- обучение канально-зависимого гейта MAS для RS(31,19), C2 и C2b
diary('run_gate19.log'); diary on;
fprintf('START run_gate19 %s\n', datestr(now));
t0 = tic;

NF = 120;    % кадров на конфигурацию при обучении
NV = 350;    % кадров на точку при проверке
GAM  = [4 6];
ETHR = [1.15 1.35 1.60 Inf];
MFL  = [0 1];

CH = {};
CH{1} = struct('tag','C2','type','impulsive', ...
    'prm',struct('p',0.20,'T',10,'burst',1), ...
    'scan',2.50:0.25:4.50, 'seed',80);
CH{2} = struct('tag','C2b','type','impulsive', ...
    'prm',struct('p',0.20,'T',10,'burst',4), ...
    'scan',4.00:0.50:6.50, 'seed',81);

for ic = 1:numel(CH)
    c = CH{ic};
    ch = struct('type', c.type, 'prm', c.prm);
    fprintf('\n===== %s (%s), k=19 =====\n', c.tag, c.type);

    % 1) рабочая точка: FER(lam4) ~ 0.10
    bestE = NaN; bestD = Inf;
    for e = c.scan
        r = ev(struct('ch',ch,'EbN0',e,'decs',{{'lam4'}}, ...
            'minFrames',80,'maxFrames',80,'targetErr',1e9, ...
            'seed',40,'tag','scan','quiet',true));
        fprintf('  %.2f dB: lam4 FER=%.3f\n', e, r.lam4.fer);
        if abs(r.lam4.fer-0.10) < bestD, bestD = abs(r.lam4.fer-0.10); bestE = e; end
    end
    fprintf('  рабочая точка: %.2f dB\n', bestE);

    % 2) эталоны на обучающих кадрах
    rb = ev(struct('ch',ch,'EbN0',bestE,'decs',{{'bdd','chase3','lam3','lam4'}}, ...
        'minFrames',NF,'maxFrames',NF,'targetErr',1e9, ...
        'seed',50,'tag','base','quiet',true));
    fprintf('  эталоны (%d): bdd=%.4f chase=%.4f l3=%.4f l4=%.4f\n', NF, ...
        rb.bdd.fer, rb.chase3.fer, rb.lam3.fer, rb.lam4.fer);

    % 3) сетка гейта по энергии символа
    res = [];
    for g = GAM
      for th_ = ETHR
        for mf = MFL
          th = mkth(g, th_, mf, 4);
          r = ev(struct('ch',ch,'EbN0',bestE,'decs',{{'learn'}}, ...
              'minFrames',NF,'maxFrames',NF,'targetErr',1e9,'seed',51, ...
              'tag','grid','quiet',true,'th',th));
          res(end+1,:) = [g th_ mf r.learn.fer r.learn.cost r.learn.ms r.learn.gate]; %#ok<SAGROW>
          fprintf('  g=%g ethr=%.2f mfl=%d: FER=%.4f cost=%5.0f %6.1f ms gate=%.2f\n', ...
              g, th_, mf, r.learn.fer, r.learn.cost, r.learn.ms, r.learn.gate);
        end
      end
    end
    [~, ib] = min(res(:,4));
    fprintf('  BEST: g=%g ethr=%.2f mfl=%d FER=%.4f\n', ...
        res(ib,1), res(ib,2), res(ib,3), res(ib,4));
    thBest = mkth(res(ib,1), res(ib,2), res(ib,3), 4);

    % 4) проверка на независимых кадрах
    val = [bestE-0.5 bestE bestE+0.5];
    rv = ev(struct('ch',ch,'EbN0',val, ...
        'decs',{{'bdd','chase3','lam3','lam4','learn'}}, ...
        'minFrames',NV,'maxFrames',NV,'targetErr',1e9,'seed',c.seed, ...
        'tag',c.tag,'th',thBest, ...
        'out',sprintf('results_val19_%s.mat',c.tag),'quiet',false));
    fprintf('  проверка (%d кадров/точка):\n', NV);
    for i = 1:numel(val)
        fprintf('    %.2f dB: bdd=%.4f chase=%.4f l3=%.4f l4=%.4f | learn=%.4f (cost %.0f, %.0f ms, gate %.2f)\n', ...
            val(i), rv.bdd.fer(i), rv.chase3.fer(i), rv.lam3.fer(i), rv.lam4.fer(i), ...
            rv.learn.fer(i), rv.learn.cost(i), rv.learn.ms(i), rv.learn.gate(i));
    end
    out = struct('tag',c.tag,'bestE',bestE,'NF',NF,'NV',NV, ...
                 'res',res,'theta',thBest,'base',rb,'val',val);
    save(sprintf('trained19_%s.mat', c.tag), 'out');
    fprintf('  (%.1f min)\n', toc(t0)/60);
end
fprintf('DONE run_gate19 %.1f min\n', toc(t0)/60);
diary off;
end

% ----------------------------------------------------------------------
function r = ev(cfg)
cfg.n = 31; cfg.k = 19; cfg.q = 32;
r = rs_eval(cfg);
end

function th = mkth(g, ethr, mfl, mmax)
ly = struct('alpha',0,'gamma',g,'beta',0,'mmax',mmax);
th = struct('mu',0.7,'Ts',1.0,'kappa',1,'costMax',5000, ...
            'layers',ly,'ethr',ethr,'mfl',mfl,'kg',6);
end
