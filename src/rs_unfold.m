function [best, info] = rs_unfold(L, G, n, k, Pi, th)
%RS_UNFOLD Развёрнутый итеративный ASD: слой = одна итерация ASD.
%
%   th.layers(t) : параметры правила MAS слоя t (см. rs_mas)
%   th.e, th.ta  : канальные признаки кадра (см. rs_feats); пробрасываются
%                  во все слои, если не заданы в самом слое
%   th.kappa     : температура мягкой информации, Pi_tilde ~ Pi.^(1/kappa)
%   th.mu        : коэффициент демпфирования обновления
%   th.Ts        : температура взвешивания списка
%   th.costMax   : предохранитель по СУММАРНОЙ стоимости интерполяции
%
%   Решение - кандидат объединённого списка с максимальным счётом
%   sum_i log Pi_tilde_{i,c_i}.
%
%   info.cost - суммарная стоимость интерполяции по всем выполненным слоям
%               (единицы sum m(m+1)/2), info.layers - число слоёв.

[nn, q] = size(Pi);
mu  = rs_getf(th, 'mu', 0.7);
Ts  = rs_getf(th, 'Ts', 1.0);
cM  = rs_getf(th, 'costMax', 460);
kap = rs_getf(th, 'kappa', 1);
T   = numel(th.layers);
e   = rs_getf(th, 'e', []);
ta  = rs_getf(th, 'ta', []);

Pt = Pi;
if abs(kap - 1) > 1e-9
    Pt = Pi.^(1/max(kap,1e-6));
    Pt = Pt ./ sum(Pt, 2);
end
lgS = log(Pt + 1e-300);        % tempering применяется только к СЧЁТУ

Pcur = Pi;                     % назначение кратностей - по исходной Pi
prev = [];
allc = zeros(0, nn);
costs = zeros(1, T);
used = T;
ng   = 0;

for t = 1:T
    ly = th.layers(t);
    % канальные признаки и параметры гейта наследуются из th, если не
    % заданы в самом слое
    for fn = {'e','ta','ethr','kg','mfl','tthr','tfl'}
        if ~isfield(ly, fn{1}) && isfield(th, fn{1}) && ~isempty(th.(fn{1}))
            ly.(fn{1}) = th.(fn{1});
        end
    end
    if ~isempty(e) && (~isfield(ly,'e') || isempty(ly.e)),   ly.e  = e;  end
    if ~isempty(ta) && (~isfield(ly,'ta') || isempty(ly.ta)), ly.ta = ta; end
    [M, inf1] = rs_mas(Pcur, ly);
    costs(t) = inf1.cost;
    ng = ng + inf1.gate;
    if sum(costs(1:t)) > cM, used = t; break; end
    [~, Ls, sc] = L.kv_dec_M(G, n, k, Pcur, M);
    if isempty(Ls), used = t; break; end
    allc = [allc; Ls]; %#ok<AGROW>
    [~, im] = max(sc);
    bcur = Ls(im,:);
    if ~isempty(prev) && isequal(bcur, prev)
        used = t; break;
    end
    prev = bcur;
    if t == T, break; end

    w = exp((sc(:) - max(sc))/max(Ts,1e-6));
    nl = size(Ls,1);
    subs = [repmat((1:nn)', nl, 1), reshape(Ls', [], 1) + 1];
    vals = reshape(repmat(w(:)', nn, 1), [], 1);
    Phat = accumarray(subs, vals, [nn q]);
    Phat = Phat ./ max(sum(Phat,2), 1e-300);
    Pcur = (1-mu)*Pcur + mu*Phat;
    Pcur = Pcur ./ sum(Pcur, 2);
end

info = struct('cost', sum(costs(1:max(used,1))), 'layers', used, ...
              'nlist', size(allc,1), 'gate', ng/max(used,1));
best = [];
if isempty(allc), return; end
allc = unique(allc, 'rows');
sc2 = zeros(size(allc,1),1);
for s = 1:size(allc,1)
    sc2(s) = sum(lgS(sub2ind([nn q], (1:nn)', allc(s,:)'+1)));
end
[~, im] = max(sc2);
best = allc(im,:);
end
