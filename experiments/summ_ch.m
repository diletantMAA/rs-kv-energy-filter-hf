%% summ_ch.m -- сводка результатов п.4-6: таблицы, выигрыши, график
clear; clc;
fid = fopen('summ_ch.md', 'w', 'n', 'UTF-8');

pr = @(varargin) cellfun(@(x) fprintf(fid, x), varargin);

%% ---------- 1) АБГШ, статистика высокого объёма --------------
fprintf(fid, '# Сводка результатов моделирования\n\n');
if exist('results_hi.mat', 'file')
    S = load('results_hi.mat'); r = S.res;
    fprintf(fid, '## C1: АБГШ, RS(31,15), M=32 (статистика высокого объёма)\n\n');
    fprintf(fid, '| Eb/N0, дБ | BDD | Chase p=3 | KV l=3 | KV l=4 | кадров |\n');
    fprintf(fid, '|---|---:|---:|---:|---:|---:|\n');
    for i = 1:numel(r.EbN0)
        fprintf(fid, '| %.2f | %.4f | %.4f | %.4f | %.4f | %d |\n', r.EbN0(i), ...
            r.bdd.fer(i), r.chase3.fer(i), r.lam3.fer(i), r.lam4.fer(i), r.bdd.frames(i));
    end
    fprintf(fid, '\nРазличия (дБ) при фиксированном FER:\n\n');
    lv = [0.30 0.20 0.10 0.05 0.02];
    fprintf(fid, '| FER | Chase-BDD | l=3 - BDD | l=4 - BDD | l=4 - Chase |\n|---|---:|---:|---:|---:|\n');
    for L = lv
        g1 = gain(r.EbN0, r.bdd.fer, r.chase3.fer, L);
        g2 = gain(r.EbN0, r.bdd.fer, r.lam3.fer, L);
        g3 = gain(r.EbN0, r.bdd.fer, r.lam4.fer, L);
        g4 = gain(r.EbN0, r.chase3.fer, r.lam4.fer, L);
        fprintf(fid, '| %.2f | %s | %s | %s | %s |\n', L, n2s(g1), n2s(g2), n2s(g3), n2s(g4));
    end
    fprintf(fid, '\nВремя на кадр, мс: ');
    for d = {'bdd','chase3','lam3','lam4'}
        fprintf(fid, '%s=%.0f  ', d{1}, mean(r.(d{1}).ms));
    end
    fprintf(fid, '\n\n');
end

%% ---------- 2) Каналы C2-C4 ----------
chs = {'C2','C2b','C3','C4','C4b'};
ttl = {'C2: импульсная помеха p=0.20, T=10, без памяти';
       'C2b: импульсная помеха p=0.20, T=10, пачки L=4';
       'C3: узкополосная помеха, JSR=-9 дБ, случайное положение';
       'C4: Уоттерсон poor (fd=1 Гц, tau=2 мс)';
       'C4b: Уоттерсон moderate (fd=0.5 Гц, tau=1 мс)'};
fprintf(fid, '## Сценарии C2-C4\n\n');
for c = 1:numel(chs)
    f = sprintf('results_ch_%s.mat', chs{c});
    if ~exist(f, 'file'), continue; end
    S = load(f); r = S.res;
    fprintf(fid, '### %s\n\n', ttl{c});
    fprintf(fid, '| Eb/N0, дБ | BDD | Chase p=3 | KV l=3 | KV l=4 | кадров |\n');
    fprintf(fid, '|---|---:|---:|---:|---:|---:|\n');
    for i = 1:numel(r.EbN0)
        fprintf(fid, '| %.1f | %.4f | %.4f | %.4f | %.4f | %d |\n', r.EbN0(i), ...
            r.bdd.fer(i), r.chase3.fer(i), r.lam3.fer(i), r.lam4.fer(i), r.bdd.frames(i));
    end
    lv = [0.50 0.30 0.20 0.10];
    fprintf(fid, '\nВыигрыш, дБ: ');
    for L = lv
        g2 = gain(r.EbN0, r.bdd.fer, r.lam3.fer, L);
        g3 = gain(r.EbN0, r.bdd.fer, r.lam4.fer, L);
        fprintf(fid, 'FER=%.2f: l3=%s l4=%s;  ', L, n2s(g2), n2s(g3));
    end
    fprintf(fid, '\n\n');
end

%% ---------- 3) Обученные параметры и проверка ----------
mods = {'awgn','C2','C4'};
fprintf(fid, '## Обученные параметры (сетка) и проверка\n\n');
for m = 1:numel(mods)
    f = sprintf('trained_%s.mat', mods{m});
    if ~exist(f, 'file'), continue; end
    S = load(f); o = S.out;
    fprintf(fid, '### %s (рабочая точка %.2f дБ)\n\n', mods{m}, o.bestE);
    fprintf(fid, 'Слой 1: gamma=%.1f beta=%.1f; слой 2: gamma=%.1f beta=%.1f\n\n', ...
            o.L1.gamma, o.L1.beta, o.L2.gamma, o.L2.beta);
    if ~isempty(o.res1)
        fprintf(fid, 'Сетка слоя 1:\n\n| gamma | beta | FER | стоимость | мс |\n|---|---:|---:|---:|---:|\n');
        for i = 1:size(o.res1,1)
            fprintf(fid, '| %.0f | %.0f | %.4f | %.0f | %.0f |\n', o.res1(i,:));
        end
        fprintf(fid, '\n');
    end
    f2 = sprintf('results_val_%s.mat', mods{m});
    if exist(f2, 'file')
        V = load(f2); r = V.res;
        fprintf(fid, 'Проверка на независимых кадрах:\n\n');
        fprintf(fid, '| Eb/N0 | BDD | Chase | KV l=3 | KV l=4 | обученная |\n|---|---:|---:|---:|---:|---:|\n');
        for i = 1:numel(r.EbN0)
            fprintf(fid, '| %.2f | %.4f | %.4f | %.4f | %.4f | %.4f |\n', r.EbN0(i), ...
                r.bdd.fer(i), r.chase3.fer(i), r.lam3.fer(i), r.lam4.fer(i), r.learn.fer(i));
        end
        fprintf(fid, '\n');
    end
end
fclose(fid);
fprintf('записано summ_ch.md\n');

%% ---------- 4) график сравнения каналов ----------
h = figure('Visible','off','Position',[100 100 760 560]);
hold on; grid on;
mk = {'o','s','^','d','v'};
for c = 1:numel(chs)
    f = sprintf('results_ch_%s.mat', chs{c});
    if ~exist(f, 'file'), continue; end
    S = load(f); r = S.res;
    semilogy(r.EbN0, max(r.bdd.fer,1e-4), ['-' mk{c}], 'LineWidth',1.4, ...
             'DisplayName', sprintf('%s: BDD', chs{c}));
    semilogy(r.EbN0, max(r.lam4.fer,1e-4), ['--' mk{c}], 'LineWidth',1.4, ...
             'DisplayName', sprintf('%s: KV l=4', chs{c}));
end
if exist('results_hi.mat','file')
    S = load('results_hi.mat'); r = S.res;
    semilogy(r.EbN0, max(r.bdd.fer,1e-4), '-k', 'LineWidth',2, 'DisplayName','C1: BDD');
    semilogy(r.EbN0, max(r.lam4.fer,1e-4), '--k', 'LineWidth',2, 'DisplayName','C1: KV l=4');
end
set(gca,'YScale','log'); xlabel('E_b/N_0, дБ'); ylabel('FER');
ylim([1e-4 1]); legend('Location','southwest','FontSize',7);
title('RS(31,15), GF(32), M=32 FSK: сценарии C1-C4b');
print(h,'-dpng','-r150','channels_cmp.png'); close(h);
fprintf('записано channels_cmp.png\n');

%% ---------- вспомогательные ----------
function g = gain(x, fref, ftest, L)
x = x(:)'; fref = max(fref(:)',1e-6); ftest = max(ftest(:)',1e-6);
ok = fref < 1 & ftest < 1;
x = x(ok); fref = fref(ok); ftest = ftest(ok);
if numel(x) < 2, g = NaN; return; end
[xr, o1] = sort(fref); x1 = x(o1);
[xr, ia] = unique(xr); x1 = x1(ia);
[xt, o2] = sort(ftest); x2 = x(o2);
[xt, ib] = unique(xt); x2 = x2(ib);
if numel(xr) < 2 || numel(xt) < 2, g = NaN; return; end
lr = interp1(log10(xr), x1, log10(L), 'linear', NaN);
lt = interp1(log10(xt), x2, log10(L), 'linear', NaN);
g = lr - lt;
end

function s = n2s(v)
if isnan(v), s = '—'; else, s = sprintf('%.2f', v); end
end
