% run_train3.m -- обучение параметров назначения кратностей в каналах C2-C4
%                 (канально-зависимый гейт, разд. 5.10)
%
% Семейство (слой = одна итерация ASD):
%   g_i   = 1/(1+exp(kg*(e_i - ethr)))          - гейт по энергии символа
%   m_{i,a} = clip(floor(gamma*pi_{i,a}*g_i + alpha*rho_{i,a} + beta),0,mmax)
%   в позициях с g_i < 1/2 остаётся одна гипотеза кратности mfl (0 или 1)
%   (опционально) в тонах с ta_a > tthr кратность ограничена единицей.
%
% Обучение - поиск по сетке на обучающей выборке фиксированного объёма при
% общих случайных числах; проверка - на независимых кадрах (другой seed).
function run_train3()
diary('run_train3.log'); diary on;
fprintf('СТАРТ run_train3 %s\n', datestr(now));
t0 = tic;

NF   = 120;                 % кадров на конфигурацию при обучении
NV   = 350;                 % кадров на точку при проверке
GAM  = [4 6];
ETHR = [1.15 1.35 1.60 Inf];
MFL  = [0 1];
TTHR = [1.15 1.30 1.60 Inf];

CH = {};
CH{1} = struct('tag','C2','type','impulsive', ...
    'prm',struct('p',0.20,'T',10,'burst',1), 'scan',2.0:0.5:3.0, ...
    'val',[2.0 2.5 3.0], 'seed',60);
CH{2} = struct('tag','C2b','type','impulsive', ...
    'prm',struct('p',0.20,'T',10,'burst',4), 'scan',4.0:0.5:5.5, ...
    'val',[4.0 4.5 5.0], 'seed',61);
CH{3} = struct('tag','C3','type','nbi', ...
    'prm',struct('JSR',-9), 'scan',3.5:0.5:4.5, ...
    'val',[3.5 4.0 4.5], 'seed',62);
CH{4} = struct('tag','C4','type','watterson', ...
    'prm',struct('fd',1.0,'tau',0.002,'Ts',1/93.75), 'scan',11:1:13, ...
    'val',[11 12 13], 'seed',63);

for ic = 1:numel(CH)
    c = CH{ic};
    ch = struct('type', c.type, 'prm', c.prm);
    fprintf('\n========== %s (%s) ==========\n', c.tag, c.type);

    % ---- 1) рабочая точка: FER(lam4) ~ 0.10 -------------------------
    bestE = NaN; bestD = Inf;
    for e = c.scan
        r = rs_eval(struct('ch',ch,'EbN0',e,'decs',{{'lam4'}}, ...
            'minFrames',80,'maxFrames',80,'targetErr',1e9, ...
            'seed',40,'tag','scan','quiet',true));
        fprintf('  %.2f дБ: lam4 FER=%.3f\n', e, r.lam4.fer);
        if abs(r.lam4.fer-0.10) < bestD, bestD = abs(r.lam4.fer-0.10); bestE = e; end
    end
    fprintf('  рабочая точка: %.2f дБ\n', bestE);

    % ---- 2) эталоны на обучающих кадрах ----------------------------
    rb = rs_eval(struct('ch',ch,'EbN0',bestE,'decs',{{'bdd','chase3','lam3','lam4'}}, ...
        'minFrames',NF,'maxFrames',NF,'targetErr',1e9, ...
        'seed',50,'tag','base','quiet',true));
    fprintf('  эталоны (%d кадров): bdd=%.4f chase=%.4f l3=%.4f l4=%.4f\n', NF, ...
        rb.bdd.fer, rb.chase3.fer, rb.lam3.fer, rb.lam4.fer);

    % ---- 3) сетка: гейт по энергии символа -------------------------
    res = [];
    for g = GAM
      for th_ = ETHR
        for mf = MFL
          th = mkth(g, th_, mf, [], 4);
          r = rs_eval(struct('ch',ch,'EbN0',bestE,'decs',{{'learn'}}, ...
              'minFrames',NF,'maxFrames',NF,'targetErr',1e9,'seed',51, ...
              'tag','grid','quiet',true,'th',th));
          res(end+1,:) = [g th_ mf r.learn.fer r.learn.cost r.learn.ms r.learn.gate]; %#ok<SAGROW>
          fprintf('  g=%g ethr=%.2f mfl=%d: FER=%.4f ст=%5.0f %6.1f мс гейт=%.2f\n', ...
              g, th_, mf, r.learn.fer, r.learn.cost, r.learn.ms, r.learn.gate);
        end
      end
    end
    [~, ib] = min(res(:,4));
    fprintf('  ЛУЧШИЙ (энергия символа): g=%g ethr=%.2f mfl=%d FER=%.4f\n', ...
        res(ib,1), res(ib,2), res(ib,3), res(ib,4));

    resT = [];
    % ---- 4) для C3 дополнительно гейт по тону ----------------------
    if strcmp(c.tag,'C3')
        for g = GAM
          for tt = TTHR
            th = mkth(g, Inf, 1, tt, 4);
            r = rs_eval(struct('ch',ch,'EbN0',bestE,'decs',{{'learn'}}, ...
                'minFrames',NF,'maxFrames',NF,'targetErr',1e9,'seed',52, ...
                'tag','gridT','quiet',true,'th',th));
            resT(end+1,:) = [g tt r.learn.fer r.learn.cost r.learn.ms]; %#ok<SAGROW>
            fprintf('  [тон] g=%g tthr=%.2f: FER=%.4f ст=%5.0f %6.1f мс\n', ...
                g, tt, r.learn.fer, r.learn.cost, r.learn.ms);
          end
        end
        [~, ibt] = min(resT(:,3));
        fprintf('  ЛУЧШИЙ (тон): g=%g tthr=%.2f FER=%.4f\n', ...
            resT(ibt,1), resT(ibt,2), resT(ibt,3));
    end

    % ---- 5) итоговые параметры: лучший из обоих семейств -----------
    fBest = res(ib,4);
    thBest = mkth(res(ib,1), res(ib,2), res(ib,3), [], 4);
    kind = 'символ';
    if ~isempty(resT) && min(resT(:,3)) < fBest
        [~, ibt] = min(resT(:,3));
        fBest = resT(ibt,3);
        thBest = mkth(resT(ibt,1), Inf, 1, resT(ibt,2), 4);
        kind = 'тон';
    end
    fprintf('  ВЫБРАНО (%s): FER(обуч)=%.4f\n', kind, fBest);

    % ---- 6) проверка на независимых кадрах -------------------------
    rv = rs_eval(struct('ch',ch,'EbN0',c.val, ...
        'decs',{{'bdd','chase3','lam3','lam4','learn'}}, ...
        'minFrames',NV,'maxFrames',NV,'targetErr',1e9,'seed',c.seed, ...
        'tag',c.tag,'th',thBest,'out',sprintf('results_val3_%s.mat',c.tag), ...
        'quiet',false));
    fprintf('  проверка (%d кадров/точка):\n', NV);
    for i = 1:numel(c.val)
        fprintf('    %.2f дБ: bdd=%.4f chase=%.4f l3=%.4f l4=%.4f | обуч=%.4f (ст %.0f, %.0f мс, гейт %.2f)\n', ...
            c.val(i), rv.bdd.fer(i), rv.chase3.fer(i), rv.lam3.fer(i), rv.lam4.fer(i), ...
            rv.learn.fer(i), rv.learn.cost(i), rv.learn.ms(i), rv.learn.gate(i));
    end

    out = struct('tag',c.tag,'bestE',bestE,'NF',NF,'NV',NV,'kind',kind, ...
                 'res',res,'resT',resT,'theta',thBest,'base',rb, ...
                 'gam',GAM,'ethr',ETHR,'mfl',MFL,'tthr',TTHR);
    save(sprintf('trained3_%s.mat', c.tag), 'out');
    fprintf('  (%.1f мин от старта)\n', toc(t0)/60);
end
fprintf('\nГОТОВО за %.1f мин\n', toc(t0)/60);
diary off;
end

% ----------------------------------------------------------------------
function th = mkth(g, ethr, mfl, tthr, mmax)
ly = struct('alpha',0,'gamma',g,'beta',0,'mmax',mmax);
th = struct('mu',0.7,'Ts',1.0,'kappa',1,'costMax',5000, ...
            'layers',ly,'ethr',ethr,'mfl',mfl,'kg',6);
if ~isempty(tthr), th.tthr = tthr; end
end
