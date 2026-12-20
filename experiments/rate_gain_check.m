%% rate_gain_check.m
% ЧИСЛЕННАЯ ПРОВЕРКА ТЕЗИСА: "мягкое декодирование РС эффективно только
% при малых скоростях кода (R < 1/3)".
%
% Считается ПОТЕНЦИАЛ мягкого декодирования: разрыв по Eb/N0 между
%   HD   - жёсткое декодирование в радиусе t = floor((n-k)/2);
%   ETA  - эффективный радиус tau = t + eta*((n-k)-t), eta = 0.5;
%   LIST - предел списочного декодирования (исправление до n-k ошибок),
%          т.е. нижняя граница FER для любого алгебраического декодера,
%          использующего только матрицу надёжностей.
%
% HD -> LIST есть ВЕРХНЯЯ оценка достижимого выигрыша мягкого
% алгебраического декодирования (KV/ASD при неограниченном бюджете).
% Реальный ASD лежит между HD и LIST.
%
% Семейства (M = q, L = 1, кроме GF(256)/M=16, где L = 2):
%   GF(16)  RS(15,k)   M=16
%   GF(32)  RS(31,k)   M=32
%   GF(64)  RS(63,k)   M=64
%   GF(256) RS(255,k)  M=16, L=2  (классические коды, M реалистично)
%
% Графики НЕ строятся: только числовой вывод.
% Запуск: rate_gain_check

function rate_gain_check()

FERref = 1e-3;

fams = { ...
    struct('q',16,  'M',16, 'tag','GF(16) ', 'name','GF(16),  M=16, L=1'), ...
    struct('q',32,  'M',32, 'tag','GF(32) ', 'name','GF(32),  M=32, L=1'), ...
    struct('q',64,  'M',64, 'tag','GF(64) ', 'name','GF(64),  M=64, L=1'), ...
    struct('q',256, 'M',16, 'tag','GF(256)', 'name','GF(256), M=16, L=2') };

Rgrid = [0.20 0.25 0.30 0.33 0.40 0.50 0.60 0.70 0.80 0.85 0.90];

fprintf('\n=== ПОТЕНЦИАЛ МЯГКОГО ДЕКОДИРОВАНИЯ vs СКОРОСТЬ КОДА (FER = %.0e) ===\n', FERref);
fprintf('Выигрыш = снижение требуемого Eb/N0, дБ.\n');
fprintf('gain_max = HD -> LIST (верхняя оценка), gain_eta = HD -> eta=0.5.\n\n');

allGain = [];
for f = 1:numel(fams)
    F   = fams{f};
    n   = F.q - 1;
    L   = round(log2(F.q)/log2(F.M));
    S   = ser_table(F.M);           % предвычисленная таблица Ps(Es/N0)
    fprintf('--- %s ---\n', F.name);
    fprintf('%4s %5s %4s %6s %9s %9s %9s %9s %9s\n', ...
        'k','R','t','n-k','EbN0_HD','EbN0_eta','EbN0_LST','gain_max','gain_eta');
    kprev = -1;
    for R = Rgrid
        k = max(1, min(n-1, round(R*n)));
        if k == kprev, continue; end   % не дублировать строки
        kprev = k;
        Rk = k/n;  t = floor((n-k)/2);
        sHD  = snr_at_fer(S, F, n, L, t,              FERref, Rk);
        sEta = snr_at_fer(S, F, n, L, t+0.5*((n-k)-t), FERref, Rk);
        sLST = snr_at_fer(S, F, n, L, n-k,            FERref, Rk);
        gMax = sHD - sLST;  gEta = sHD - sEta;
        fprintf('%4d %5.2f %4d %6d %9.2f %9.2f %9.2f %9.2f %9.2f\n', ...
            k, Rk, t, n-k, sHD, sEta, sLST, gMax, gEta);
        allGain(end+1,:) = [n Rk gMax gEta]; %#ok<AGROW>
    end
    fprintf('\n');
end

% ------------------- сводка: где выигрыш падает ниже порога --------------
fprintf('=== СВОДКА: наибольшая R, при которой потенциал >= порога (dB) ===\n');
for thr = [3.0 2.0 1.0 0.5]
    fprintf('порог %.1f дБ: ', thr);
    for f = 1:numel(fams)
        F = fams{f}; n = F.q-1;
        idx = abs(allGain(:,1)-n) < 1e-9;
        Rf = allGain(idx,2); gf = allGain(idx,3);
        ok = Rf(gf >= thr);
        if isempty(ok)
            fprintf('| %s: нет ', F.tag);
        else
            fprintf('| %s: R<=%.2f ', F.tag, max(ok));
        end
    end
    fprintf('\n');
end

fprintf(['\nLIST - нижняя граница; реальный ASD лежит между HD и LIST,\n' ...
         'поэтому фактический выигрыш ASD МЕНЬШЕ gain_max.\n' ...
         'Эмпирическая калибровка: литературные 0.5 дБ для RS(255,239)\n' ...
         'и 0.8 дБ для RS(255,223) соответствуют ~60-85%% от gain_max.\n']);

% --------------------------- контроль чисел ------------------------------
fprintf('\n=== Контроль ===\n');
for M = [16 32 64 256]
    g = [0 2 4 6 8 12];
    ps = arrayfun(@(d) mfsk_ser(M, 10^(d/10)), g);
    fprintf('M=%3d: Ps = %s\n', M, mat2str(ps,3));
    assert(all(diff(ps) <= 0), sprintf('Ps должна убывать (M=%d)', M));
end
% сверка интегрирования с точной суммой (для малых M)
for M = [2 4 16]
    g = [0.5 2 5 10];
    e = zeros(size(g));
    for i=1:numel(g)
        k=(1:M-1)'; lc=gammaln(M)-gammaln(k+1)-gammaln(M-k);
        e(i)=sum(((-1).^(k+1)).*exp(lc)./(k+1).*exp(-k./(k+1)*g(i)));
    end
    q = arrayfun(@(x) mfsk_ser(M, x), g);
    fprintf('M=%2d: max|интеграл-сумма| = %.2e (g=%s)\n', M, max(abs(e-q)), mat2str(g));
end
fprintf('NaN/Inf в таблице: %d из %d\n', sum(~isfinite(allGain(:))), numel(allGain));
end

% ======================= вспомогательные функции ========================

function S = ser_table(M)
% Таблица log10 Ps(Es/N0) на сетке -2..24 дБ с шагом 0.05 дБ.
gdb = -4:0.05:28;
S.gdb = gdb;
S.lp  = log10(arrayfun(@(d) mfsk_ser(M, 10^(d/10)), gdb));
S.M   = M;
end

function Ps = mfsk_ser(M, g)
% Вероятность ошибки символа некогерентного ОРТОГОНАЛЬНОГО M-FSK в АБГШ.
% Точное выражение через интеграл по нецентральному хи-квадрату (устойчиво
% при больших M, в отличие от знакопеременной суммы с C(M-1,k)):
%   Ps = 1 - ∫_0^inf f_chi2(y; 2, g) (1-e^{-y})^{M-1} dy.
if g <= 1e-12, Ps = (M-1)/M; return; end
f = @(y) exp(-(sqrt(y)-sqrt(g)).^2) .* besseli(0, 2*sqrt(g*y), 1) .* ...
         (1-exp(-y)).^(M-1);
hi = g + 12*sqrt(g+1) + 60;
Pc = integral(f, 0, g, 'AbsTol',1e-15,'RelTol',1e-11) + ...
     integral(f, g, hi, 'AbsTol',1e-15,'RelTol',1e-11);
Ps = min(max(1-Pc, 0), (M-1)/M);
end

function FER = rs_fer(n, tau, Ps)
t = max(min(floor(tau+1e-9), n), -1);
if t >= n
    FER = zeros(size(Ps));
else
    FER = 1 - binocdf(t, n, Ps);
end
FER = min(max(FER, 1e-300), 1);
end

function snr = snr_at_fer(S, F, n, L, tau, FERref, R)
% Eb/N0 (дБ), при котором FER = FERref; бисекция с интерполяцией Ps.
    function v = f(e)
        gdb   = e + 10*log10(log2(F.M)*R);
        lp    = interp1(S.gdb, S.lp, min(max(gdb, S.gdb(1)), S.gdb(end)), 'linear');
        Ps    = 10^lp;
        Ps_rs = 1 - (1-Ps).^L;
        v = log10(rs_fer(n, tau, Ps_rs));
    end
    lo = -15; hi = 40;
    if f(lo) < log10(FERref) || f(hi) > log10(FERref)
        snr = NaN; return;
    end
    for it = 1:60
        mid = (lo+hi)/2;
        if f(mid) > log10(FERref), lo = mid; else, hi = mid; end
    end
    snr = (lo+hi)/2;
end
