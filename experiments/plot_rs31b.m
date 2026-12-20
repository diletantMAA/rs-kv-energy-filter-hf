%% plot_rs31b.m -- FER RS(31,15), M=32: объединённые данные двух прогонов
% Малый объём (results_rs31.mat): 3,00...4,00 дБ, 150-400 кадров на точку.
% Большой объём (results_hi.mat): 4,25...5,00 дБ, 1700-2500 кадров на точку.
% Точка 4,00 дБ берётся из малого прогона, чтобы совпадать с текстом
% контрольного сравнения с биномиальной моделью.
% Строит results_rs31b.png (без вывода на экран), RS10 не затирается.
L = rslib(); G = L.gf_init(32,37);
n = 31; k = 15; M0 = 32; R = k/n;

S1 = load('results_rs31.mat'); r1 = S1.res;
S2 = load('results_hi.mat');   r2 = S2.res;

Eb1 = r1.EbN0(:).'; Eb2 = r2.EbN0(:).';
keep1 = Eb1 <= 4 + 1e-9;          % 3.00 ... 4.00
keep2 = Eb2 >= 4.25 - 1e-9;       % 4.25 ... 5.00

Eb = [Eb1(keep1), Eb2(keep2)];
Y  = [r1.bdd.fer(keep1), r2.bdd.fer(keep2)];
C  = [r1.ch.fer(keep1),  r2.chase3.fer(keep2)];
P3 = [r1.p3.fer(keep1),  r2.lam3.fer(keep2)];
P4 = [r1.p4.fer(keep1),  r2.lam4.fer(keep2)];
P6 = r1.p6.fer;                   % только малый объём
T2 = r1.t2.fer;                   % каскад 3->4 = слой lambda=3

% теоретические ориентиры на той же сетке
EbF = 2.5:0.05:5.0;
g   = 10.^((EbF + 10*log10(log2(M0)*R))/10);
SERf = arrayfun(@(x) L.ser(M0, x), g);
FER_HD   = 1 - binocdf(8,  n, SERf);
FER_eta  = 1 - binocdf(12, n, SERf);
FER_list = 1 - binocdf(16, n, SERf);

f = figure('Visible','off','Position',[80 80 820 600],'Color','w');
hold on; grid on; box on;
h(1) = semilogy(EbF, max(FER_HD,1e-9),   'k-',  'LineWidth',1.4);
h(2) = semilogy(EbF, max(FER_eta,1e-9),  'k--', 'LineWidth',1.2);
h(3) = semilogy(EbF, max(FER_list,1e-9), 'k:',  'LineWidth',1.4);

series = {Y, C, P3, P4, P6};
styles = {'ko','bs','r^','gd','m<'};
lbl    = {'BDD (t=8)','Chase-II, p=3','KV \lambda=3','KV \lambda=4','KV \lambda=6'};
for i = 1:numel(series)
    y = series{i}(:).';
    if numel(y) == numel(Eb)
        xe = Eb; else
        xe = Eb1(:).';   % для lambda=6 и каскада -- своя сетка
    end
    y(y==0) = NaN;
    h(3+i) = semilogy(xe, y, styles{i}, 'LineWidth',1.2,'MarkerSize',6);
end
% каскад 3->4 накладывается на lambda=3 (совпадающие значения)
h(9) = semilogy(Eb1, T2, 'c>', 'LineWidth',1.0,'MarkerSize',5);

set(gca,'YScale','log','YLim',[1e-3 1],'XLim',[2.9 5.1]);
xlabel('E_b/N_0, дБ'); ylabel('FER');
title(sprintf('RS(%d,%d) над GF(%d), некогерентный M=%d FSK, канал АБГШ', n,k,32,M0));
legend(h, [{'теория: HD','теория: \tau=12','теория: LIST(\tau=16)'} lbl {'каскад 3->4'}], ...
       'Location','southwest');
exportgraphics(f, 'results_rs31b.png', 'Resolution', 200);
close(f);
fprintf('сохранено: results_rs31b.png\n');

% контроль: сколько точек и диапазон
fprintf('точек малого объёма: %d, большого: %d, всего: %d\n', sum(keep1), sum(keep2), numel(Eb));
fprintf('Eb: %s\n', mat2str(Eb,4));
fprintf('min FER = %.4f (при %.2f дБ, KV lambda=4)\n', min(P4), Eb(find(P4==min(P4),1)));
w = whos('-file','results_hi.mat');
fprintf('ok\n');
