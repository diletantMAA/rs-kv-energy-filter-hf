function [M, info] = rs_mas(Pi, th)
%RS_MAS Параметризованное назначение кратностей с канальным гейтом.
%
%   s_{i,a} = alpha * rho_{i,a} + gamma * Pi_{i,a} + beta,
%   m_{i,a} = clip( round(s_{i,a}), 0, mmax ),
%   rho_{i,a} = log Pi_{i,a} - max_b log Pi_{i,b} <= 0.
%
%   Семейство содержит:
%     * классическое пропорциональное правило  m = floor(lambda*Pi)
%       ТОЧНО при alpha = 0, beta = 0, gamma = lambda (используется floor);
%     * правило по относительному зазору при gamma = 0;
%     * общий случай: сдвиг порога beta в (-1,1) и наклон alpha по зазору.
%
%   Канальный гейт (learning in C2-C4, §5.10):
%     th.e     - n x 1 нормированная энергия символа (см. rs_feats)
%     th.ethr  - порог: позиции с e_i > ethr считаются поражёнными
%     th.kg    - наклон логистического гейта g_i = 1/(1+exp(kg*(e_i-ethr)))
%     th.mfl   - кратность, оставляемая в поражённой позиции (0 = чистое
%                стирание, 1 = «мягкое стирание»: единственная гипотеза)
%     th.ta    - 1 x q нормированная энергия тона
%     th.tthr  - порог по тону: кратность значения a в поражённом тоне
%                ограничивается сверху величиной th.tfl
%     th.tfl   - верхняя граница кратности в поражённом тоне (по умолчанию 1)
%
%   info.cost - стоимость интерполяции sum m(m+1)/2 (= число условий)
%   info.gate - доля позиций, закрытых гейтом
%
%   При отсутствии признаков (th.e пусто, th.tthr = Inf) правило в точности
%   совпадает с классическим, что обеспечивает воспроизводимость §5.5-5.8.

[n, q] = size(Pi);
mmax  = rs_getf(th, 'mmax', 4);
alpha = rs_getf(th, 'alpha', 0);
gamma = rs_getf(th, 'gamma', 3);
beta  = rs_getf(th, 'beta', 0);

lg = log(Pi + 1e-300);
rho = lg - max(lg, [], 2);                 % <= 0

s = alpha*rho + gamma*Pi + beta;
M = min(mmax, max(0, floor(s)));

% ---------------- гейт по энергии символа ----------------
e     = rs_getf(th, 'e', []);
ethr  = rs_getf(th, 'ethr', Inf);
kg    = rs_getf(th, 'kg', 6);
mfl   = rs_getf(th, 'mfl', 1);
nGate = 0;
if ~isempty(e) && isfinite(ethr)
    G = 1./(1 + exp(kg*(e(:) - ethr)));
    for i = 1:n
        if G(i) < 0.5
            [~, am] = max(Pi(i,:));
            M(i,:) = 0;
            if mfl > 0, M(i,am) = min(mfl, mmax); end
            nGate = nGate + 1;
        end
    end
end

% ---------------- гейт по энергии тона ----------------
ta   = rs_getf(th, 'ta', []);
tthr = rs_getf(th, 'tthr', Inf);
tfl  = rs_getf(th, 'tfl', 1);
nTon = 0;
if ~isempty(ta) && isfinite(tthr)
    bad = find(ta(:)' > tthr);
    for a = bad
        M(:,a) = min(M(:,a), tfl);
    end
    nTon = numel(bad);
end

info.cost  = sum(M(:).*(M(:)+1)/2);
info.ncond = info.cost;
info.gate  = nGate/n;
info.nton  = nTon;
end
